//! Drives the fuzz targets of the code that reads outside bytes. Each target runs on its corpus
//! under `std.testing.fuzz`, then on a fixed number of seeded mutations of that corpus, so every
//! `zig build test` searches past the corpus. `zig build test -Dfuzz-rounds=N` sets the number.
//! `letters` turns the next part of a target's input into residues A to Z.

const std = @import("std");

const options = @import("fuzz_options");

pub const MAX_PART = 4096;

const MAX_PARTS = 4;

pub const Target = fn (void, *std.testing.Smith) anyerror!void;

pub fn run(comptime target: Target, comptime corpus: []const []const []const u8) !void {
    comptime {
        if (corpus.len == 0) @compileError("a fuzz target needs at least one corpus entry");
        for (corpus) |parts| {
            if (parts.len > MAX_PARTS) @compileError("a fuzz corpus entry has more than 4 parts");
        }
    }
    const encoded = comptime blk: {
        var entries: [corpus.len][]const u8 = undefined;
        for (corpus, &entries) |parts, *entry| entry.* = encode(parts);
        break :blk entries;
    };
    try std.testing.fuzz({}, target, .{ .corpus = &encoded });

    var prng = std.Random.DefaultPrng.init(0xf022);
    const random = prng.random();
    var parts: [MAX_PARTS][MAX_PART]u8 = undefined;
    var lens: [MAX_PARTS]usize = undefined;
    var input: [MAX_PARTS * (4 + MAX_PART)]u8 = undefined;
    for (0..options.rounds) |round| {
        const entry = corpus[random.uintLessThan(usize, corpus.len)];
        var len: usize = 0;
        for (entry, 0..) |part, index| {
            lens[index] = mutate(random, part, &parts[index]);
            std.mem.writeInt(u32, input[len..][0..4], @intCast(lens[index]), .little);
            @memcpy(input[len + 4 ..][0..lens[index]], parts[index][0..lens[index]]);
            len += 4 + lens[index];
        }
        var smith: std.testing.Smith = .{ .in = input[0..len] };
        target({}, &smith) catch |err| {
            std.debug.print("round {d} failed with {d} parts:\n", .{ round, entry.len });
            for (0..entry.len) |index| std.debug.print("part {d}: \"{f}\"\n", .{ index, std.zig.fmtString(parts[index][0..lens[index]]) });
            return err;
        };
    }
}

pub fn letters(smith: *std.testing.Smith, out: []u8) []const u8 {
    const sequence = out[0..smith.slice(out)];
    for (sequence) |*byte| byte.* = 'A' + byte.* % 26;
    return sequence;
}

fn encode(comptime parts: []const []const u8) []const u8 {
    var bytes: []const u8 = "";
    for (parts) |part| bytes = bytes ++ std.mem.toBytes(std.mem.nativeToLittle(u32, part.len)) ++ part;
    return bytes;
}

const LETTERS = "ACDEFGHIKLMNPQRSTVWYBJOUXZacdkmnrst";

const TOKENS = "\n\r\t >[]{}\":,@^-+.0123456789eEAKRPCMNQGXBJZUOakr\x00\x01\x7f\xff";

fn mutate(random: std.Random, part: []const u8, out: *[MAX_PART]u8) usize {
    var len: usize = @min(part.len, out.len);
    @memcpy(out[0..len], part[0..len]);
    var changes: usize = 1;
    while (changes < 8 and random.uintLessThan(u8, 3) == 0) changes += 1;
    for (0..changes) |_| {
        switch (random.uintLessThan(u8, 8)) {
            5, 6, 7 => if (len > 0) {
                const at = random.uintLessThan(usize, len);
                if (std.ascii.isAlphabetic(out[at])) out[at] = LETTERS[random.uintLessThan(usize, LETTERS.len)];
            },
            0 => if (len > 0) {
                out[random.uintLessThan(usize, len)] = random.int(u8);
            },
            1 => if (len > 0) {
                out[random.uintLessThan(usize, len)] = TOKENS[random.uintLessThan(usize, TOKENS.len)];
            },
            2 => if (len < out.len) {
                const at = random.uintAtMost(usize, len);
                std.mem.copyBackwards(u8, out[at + 1 .. len + 1], out[at..len]);
                out[at] = TOKENS[random.uintLessThan(usize, TOKENS.len)];
                len += 1;
            },
            3 => if (len > 0) {
                const at = random.uintLessThan(usize, len);
                const end = at + 1 + random.uintLessThan(usize, @min(len - at, 16));
                std.mem.copyForwards(u8, out[at .. len - (end - at)], out[end..len]);
                len -= end - at;
            },
            else => if (len > 0) {
                const from = random.uintLessThan(usize, len);
                const count = 1 + random.uintLessThan(usize, @min(len - from, 32));
                const to = random.uintLessThan(usize, len);
                const moved = @min(count, len - to);
                var chunk: [32]u8 = undefined;
                @memcpy(chunk[0..moved], out[from..][0..moved]);
                @memcpy(out[to..][0..moved], chunk[0..moved]);
            },
        }
    }
    return len;
}
