//! Benchmark exec helper: runs one program as a child, waits, and appends one usage line per run.
//!
//!     zexec -r FILE [-c CPUS] [-m DIR]... [-u FILE]... [-D DIR]... -- PROGRAM [ARG...]
//!
//! The line is `maxrss_kib user_us system_us minor_faults status wall_us`, tab-separated: the
//! child's own `wait4` usage, then the monotonic time from fork to wait. zexec is static with no
//! libc, so the child starts with a few KiB of inherited pages instead of the runner's, and its peak
//! RSS is its own. zexec then ends the way the child ended: the same exit status or signal.
//!
//! "@RUN@" in paths and arguments becomes zexec's process id, so every run writes new paths.
//! `-c` pins zexec, and so the child, to a comma-separated list of CPUs. Each `-m` DIR is created
//! before the child starts; each `-u` FILE is removed after it ends and its line is written; each
//! `-D` DIR is removed after that and must then be empty or absent, so a directory holding a file
//! no `-u` named makes zexec name it and exit 126. PROGRAM must contain a "/": there is no PATH
//! search. A setup failure prints one line to stderr and exits 127.

const std = @import("std");

const linux = std.os.linux;

const TOKEN = "@RUN@";
const MAX_ARGS = 4096;

var argv_out: [MAX_ARGS:null]?[*:0]const u8 = undefined;
var pool: [1 << 18]u8 = undefined;
var pool_used: usize = 0;
var pid_buf: [20]u8 = undefined;
var pid: []const u8 = undefined;
var unlink_paths: [32][*:0]const u8 = undefined;
var unlink_count: usize = 0;
var mkdir_paths: [4][*:0]const u8 = undefined;
var mkdir_count: usize = 0;
var rmdir_paths: [8][*:0]const u8 = undefined;
var rmdir_count: usize = 0;

pub fn main(init: std.process.Init.Minimal) noreturn {
    const argv = init.args.vector;
    pid = std.fmt.bufPrint(&pid_buf, "{d}", .{linux.getpid()}) catch unreachable;

    var report_path: ?[*:0]const u8 = null;
    var i: usize = 1;
    while (true) : (i += 2) {
        if (i >= argv.len) die("usage:", "zexec -r FILE [-c CPUS] [-m DIR] [-u FILE] [-D DIR] -- PROGRAM [ARG...]", null);
        const arg = std.mem.span(argv[i]);
        if (std.mem.eql(u8, arg, "--")) break;
        if (i + 1 >= argv.len) die("missing value for", arg, null);
        if (std.mem.eql(u8, arg, "-r")) {
            report_path = expand(argv[i + 1]);
        } else if (std.mem.eql(u8, arg, "-u")) {
            if (unlink_count == unlink_paths.len) die("too many", "-u files", null);
            unlink_paths[unlink_count] = expand(argv[i + 1]);
            unlink_count += 1;
        } else if (std.mem.eql(u8, arg, "-c")) {
            pin(std.mem.span(argv[i + 1]));
        } else if (std.mem.eql(u8, arg, "-m")) {
            if (mkdir_count == mkdir_paths.len) die("too many", "-m directories", null);
            mkdir_paths[mkdir_count] = expand(argv[i + 1]);
            mkdir_count += 1;
        } else if (std.mem.eql(u8, arg, "-D")) {
            if (rmdir_count == rmdir_paths.len) die("too many", "-D directories", null);
            rmdir_paths[rmdir_count] = expand(argv[i + 1]);
            rmdir_count += 1;
        } else die("unknown option", arg, null);
    }
    const report = report_path orelse die("missing", "-r FILE", null);
    i += 1;
    if (i >= argv.len) die("missing", "PROGRAM", null);
    if (argv.len - i > MAX_ARGS) die("too many arguments for", "PROGRAM", null);
    const program = std.mem.span(argv[i]);
    if (std.mem.indexOfScalar(u8, program, '/') == null) die("PROGRAM needs a path with '/':", program, null);

    var n: usize = 0;
    while (i < argv.len) : ({
        i += 1;
        n += 1;
    }) argv_out[n] = expand(argv[i]);
    argv_out[n] = null;

    const envp: [*:null]const ?[*:0]const u8 = @ptrCast(init.environ.block.slice.ptr);
    for (mkdir_paths[0..mkdir_count]) |path| {
        const rc = linux.mkdir(path, 0o755);
        if (linux.errno(rc) != .SUCCESS) die("mkdir", std.mem.span(path), linux.errno(rc));
    }

    const fd = linux.open(report, .{ .ACCMODE = .WRONLY, .CREAT = true, .APPEND = true, .CLOEXEC = true }, 0o644);
    if (linux.errno(fd) != .SUCCESS) die("open", std.mem.span(report), linux.errno(fd));
    var start: linux.timespec = undefined;
    _ = linux.clock_gettime(.MONOTONIC, &start);
    const forked = linux.fork();
    if (linux.errno(forked) != .SUCCESS) die("fork", program, linux.errno(forked));
    if (forked == 0) {
        _ = linux.prctl(@intFromEnum(linux.PR.SET_PDEATHSIG), @intFromEnum(linux.SIG.KILL), 0, 0, 0);
        const rc = linux.execve(argv_out[0].?, &argv_out, envp);
        die("exec", program, linux.errno(rc));
    }

    var status: u32 = 0;
    var usage: linux.rusage = undefined;
    while (true) {
        const waited = linux.wait4(@intCast(forked), &status, 0, &usage);
        if (linux.errno(waited) == .SUCCESS) break;
        if (linux.errno(waited) != .INTR) die("wait", program, linux.errno(waited));
    }
    var end: linux.timespec = undefined;
    _ = linux.clock_gettime(.MONOTONIC, &end);
    const wall_ns = (@as(i64, end.sec) - @as(i64, start.sec)) * 1_000_000_000 + (@as(i64, end.nsec) - @as(i64, start.nsec));
    var line: [160]u8 = undefined;
    const text = std.fmt.bufPrint(&line, "{d}\t{d}\t{d}\t{d}\t{d}\t{d}\n", .{
        usage.maxrss,
        micros(usage.utime),
        micros(usage.stime),
        usage.minflt,
        status,
        @divTrunc(wall_ns, 1000),
    }) catch unreachable;
    if (linux.write(@intCast(fd), text.ptr, text.len) != text.len) die("write", std.mem.span(report), null);
    for (unlink_paths[0..unlink_count]) |path| _ = linux.unlinkat(linux.AT.FDCWD, path, 0);
    var kept: ?[*:0]const u8 = null;
    for (rmdir_paths[0..rmdir_count]) |path| {
        const rc = linux.unlinkat(linux.AT.FDCWD, path, linux.AT.REMOVEDIR);
        const err = linux.errno(rc);
        if (err != .SUCCESS and err != .NOENT and kept == null) kept = path;
    }
    if (kept) |path| {
        var buf: [1024]u8 = undefined;
        const shown = std.mem.span(path);
        const msg = std.fmt.bufPrint(&buf, "zexec: rmdir {s}: not empty\n", .{shown[0..@min(shown.len, 800)]}) catch "zexec: rmdir failed\n";
        _ = linux.write(2, msg.ptr, msg.len);
        linux.exit_group(126);
    }

    if (linux.W.IFSIGNALED(status)) {
        const sig = linux.W.TERMSIG(status);
        _ = linux.kill(linux.getpid(), sig);
        linux.exit_group(128 + @as(i32, @intCast(@intFromEnum(sig))));
    }
    linux.exit_group(linux.W.EXITSTATUS(status));
}

fn pin(list: []const u8) void {
    var set: linux.cpu_set_t = @splat(0);
    const bits = @bitSizeOf(usize);
    var it = std.mem.splitScalar(u8, list, ',');
    while (it.next()) |field| {
        const cpu = std.fmt.parseInt(usize, field, 10) catch die("bad CPU list", list, null);
        if (cpu >= linux.CPU_SETSIZE * 8) die("CPU out of range in", list, null);
        set[cpu / bits] |= @as(usize, 1) << @intCast(cpu % bits);
    }
    linux.sched_setaffinity(0, &set) catch die("sched_setaffinity", list, null);
}

fn micros(t: linux.timeval) i64 {
    return @as(i64, t.sec) * 1_000_000 + t.usec;
}

fn expand(arg: [*:0]const u8) [*:0]const u8 {
    const text = std.mem.span(arg);
    if (std.mem.indexOf(u8, text, TOKEN) == null) return arg;
    const len = std.mem.replacementSize(u8, text, TOKEN, pid);
    if (pool.len - pool_used < len + 1) die("arguments too long:", text, null);
    const out = pool[pool_used..][0 .. len + 1];
    _ = std.mem.replace(u8, text, TOKEN, pid, out[0..len]);
    out[len] = 0;
    pool_used += len + 1;
    return out[0..len :0].ptr;
}

fn die(step: []const u8, detail: []const u8, err: ?linux.E) noreturn {
    var buf: [1024]u8 = undefined;
    const shown = detail[0..@min(detail.len, 800)];
    const msg = if (err) |e|
        std.fmt.bufPrint(&buf, "zexec: {s} {s}: {s}\n", .{ step, shown, @tagName(e) }) catch "zexec: error\n"
    else
        std.fmt.bufPrint(&buf, "zexec: {s} {s}\n", .{ step, shown }) catch "zexec: error\n";
    _ = linux.write(2, msg.ptr, msg.len);
    linux.exit_group(127);
}
