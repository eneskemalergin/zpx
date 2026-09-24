//! Runs full-specific digestion on a FASTA input.

const std = @import("std");

const cli = @import("cli");
const fasta = @import("fasta");
const occurrence = @import("occurrence");
const output = @import("output");
const rules = @import("rules");
const cleavage = @import("cleavage");

pub const Format = enum {
    tsv,
    fasta,
    count,
};

pub const Options = struct {
    input: []const u8,
    profile: rules.Profile,
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    format: Format = .tsv,
};

/// Counts from one complete input scan.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    sites: usize = 0,
    peptides: usize = 0,
};

/// Failure details from `run`. Paths and option values borrow the argument slices.
pub const Diagnostic = struct {
    source: ?[]const u8 = null,
    value: ?[]const u8 = null,
    line: u64 = 0,
    column: u64 = 0,
    byte: ?u8 = null,
    cause: ?anyerror = null,
    rule: rules.RuleFileDiagnostic = .{},
};

const HELP_TEXT =
    "Usage: zpx digest INPUT --digest NAME [--missed N] [--length MIN:MAX] [--format tsv|fasta|count]\n" ++
    "       zpx digest --list-profiles\n" ++
    "       zpx digest --explain NAME\n" ++
    "       zpx digest --explain --rule-file PATH\n" ++
    "       zpx digest --explain --cut-after RESIDUES|--cut-before RESIDUES [--restrict RESIDUES]\n" ++
    "\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "Defaults: --missed 0 --length 1: --format tsv\n" ++
    "--missed N includes peptides with 0 through N internal cleavage sites.\n" ++
    "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.\n" ++
    "Peptides start and end at cleavage sites or protein ends. No empty peptides are emitted.\n" ++
    "Lowercase ASCII is uppercased. A-Z are literal residues, not wildcards.\n" ++
    "TSV preserves duplicate occurrences in input, start, then end order.\n" ++
    "FASTA emits one record per accepted occurrence using the input identifier token as its header.\n" ++
    "FASTA preserves duplicate occurrences in input, start, then end order.\n" ++
    "Record numbers and coordinates are zero-based; spans use [start, end) in normalized proteins.\n" ++
    "Count output reports records, residues, internal sites, and accepted occurrences.\n" ++
    "Output from a failed command may be partial and must be discarded.\n" ++
    "\n" ++
    "Profile names are case-sensitive canonical identities. Use --list-profiles for the catalog or --explain NAME for one rule.\n" ++
    "Custom rules use --cut-after RESIDUES or --cut-before RESIDUES, with optional --restrict RESIDUES.\n" ++
    "Complex custom rules use --rule-file PATH with the bounded zpx.rule.v1 JSON format.\n" ++
    "For --cut-after, --restrict excludes the next residue; for --cut-before, it excludes the cut residue.\n" ++
    "Custom rules are bounded residue sets or fixed-width contexts; arbitrary regular expressions are not accepted.\n";

// --- Command and record processing ---

pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*Diagnostic,
) !Counts {
    if (diagnostic) |detail| detail.* = .{};
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();

    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            try writer.writeAll(HELP_TEXT);
            return .{};
        }
        if (std.mem.eql(u8, first, "--list-profiles")) {
            _ = args.next();
            try args.requireEnd();
            try rules.writeCatalog(writer);
            return .{};
        }
        if (std.mem.eql(u8, first, "--explain")) {
            _ = args.next();
            const next = args.peek() orelse return error.MissingOptionValue;
            const profile = if (std.mem.startsWith(u8, next, "--")) blk: {
                const options = try parseOptions(allocator, io, args, &owned_rule, true, diagnostic);
                break :blk options.profile;
            } else blk: {
                const name = try args.requireValue();
                try args.requireEnd();
                break :blk rules.resolve(name) catch |err| {
                    if (diagnostic) |detail| detail.value = name;
                    return err;
                };
            };
            try rules.writeExplanation(writer, profile);
            return .{};
        }
    }

    const options = try parseOptions(allocator, io, args, &owned_rule, false, diagnostic);
    var reader = fasta.Reader.open(allocator, io, options.input) catch |err| {
        if (diagnostic) |detail| {
            detail.source = options.input;
            detail.cause = err;
        }
        return if (err == error.OutOfMemory) error.OutOfMemory else error.InputOpenFailed;
    };
    defer reader.deinit();
    return runReader(allocator, &reader, options, writer) catch |err| {
        if (reader.failure != null) {
            if (diagnostic) |detail| {
                detail.source = options.input;
                detail.line = reader.line_number;
                detail.column = reader.failure_column;
                detail.byte = reader.failure_byte;
                if (reader.owned_file_reader) |file_reader| detail.cause = file_reader.err;
            }
        }
        return err;
    };
}

/// Processes records from a caller-owned FASTA reader.
/// On failure, `writer` may contain partial output, which the caller must discard.
pub fn runReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    options: Options,
    writer: *std.Io.Writer,
) !Counts {
    if (options.min_len == 0 or options.min_len > options.max_len) return error.InvalidLength;

    var sites: std.ArrayList(usize) = .empty;
    defer sites.deinit(allocator);

    var counts: Counts = .{};
    var tsv = output.Tsv.init(writer);
    var wrote_header = false;

    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);

        if (record.sequence.len == 0) continue;

        const site_capacity = if (options.profile.rule == .no_cleavage) 0 else record.sequence.len;
        try sites.resize(allocator, site_capacity);
        const site_count = cleavage.findSites(options.profile.rule, record.sequence, sites.items);
        try addCounter(&counts.sites, site_count);

        if (options.format == .count) {
            const accepted = try cleavage.countAcceptedWindows(
                sites.items[0..site_count],
                record.sequence.len,
                options.missed,
                options.min_len,
                options.max_len,
            );
            try addCounter(&counts.peptides, accepted);
            continue;
        }

        var windows = try cleavage.WindowCursor.init(
            sites.items[0..site_count],
            record.sequence.len,
            options.missed,
            options.min_len,
            options.max_len,
        );
        while (windows.next()) |window| {
            const record_span = occurrence.RecordSpan{
                .record = record,
                .span = .{ .start = window.start, .end = window.end },
            };
            switch (options.format) {
                .tsv => {
                    if (!wrote_header) {
                        try writeHeader(&tsv);
                        wrote_header = true;
                    }
                    try writeOccurrence(&tsv, record_span, window.missed);
                },
                .fasta => try writeFasta(writer, record_span),
                .count => unreachable,
            }
            try addCounter(&counts.peptides, 1);
        }
    }

    if (options.format == .count) try writeCount(writer, counts);
    return counts;
}

// --- Option parsing ---

const MAX_RULE_FILE_BYTES: usize = 1 << 20;

fn parseOptions(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    inspection: bool,
    diagnostic: ?*Diagnostic,
) !Options {
    var input: ?[]const u8 = null;
    var profile_name: ?[]const u8 = null;
    var rule_file: ?[]const u8 = null;
    var missed: usize = 0;
    var min_len: usize = 1;
    var max_len: usize = std.math.maxInt(usize);
    var format: Format = .tsv;
    var cut_after: ?[]const u8 = null;
    var cut_before: ?[]const u8 = null;
    var restrict: ?[]const u8 = null;
    var missed_seen = false;
    var length_seen = false;
    var format_seen = false;
    var cut_after_seen = false;
    var cut_before_seen = false;
    var restrict_seen = false;
    var rule_file_seen = false;

    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--digest")) {
            if (profile_name != null) return error.RepeatedOption;
            profile_name = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--rule-file")) {
            if (rule_file_seen) return error.RepeatedOption;
            rule_file_seen = true;
            rule_file = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--missed")) {
            if (missed_seen) return error.RepeatedOption;
            missed_seen = true;
            missed = try parseUnsigned(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--length")) {
            if (length_seen) return error.RepeatedOption;
            length_seen = true;
            const bounds = try parseLength(try args.requireValue());
            min_len = bounds.min;
            max_len = bounds.max;
        } else if (std.mem.eql(u8, arg, "--format")) {
            if (format_seen) return error.RepeatedOption;
            format_seen = true;
            const name = try args.requireValue();
            if (std.mem.eql(u8, name, "tsv")) {
                format = .tsv;
            } else if (std.mem.eql(u8, name, "fasta")) {
                format = .fasta;
            } else if (std.mem.eql(u8, name, "count")) {
                format = .count;
            } else {
                return error.InvalidFormat;
            }
        } else if (std.mem.eql(u8, arg, "--cut-after")) {
            if (cut_after_seen) return error.RepeatedOption;
            cut_after_seen = true;
            cut_after = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--cut-before")) {
            if (cut_before_seen) return error.RepeatedOption;
            cut_before_seen = true;
            cut_before = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--restrict")) {
            if (restrict_seen) return error.RepeatedOption;
            restrict_seen = true;
            restrict = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }

    if (inspection and (input != null or missed_seen or length_seen or format_seen)) {
        return error.UnexpectedArgument;
    }
    const input_value = if (inspection) "" else input orelse return error.MissingInput;
    const has_custom = cut_after != null or cut_before != null or restrict != null;
    const profile = if (rule_file != null) blk: {
        if (profile_name != null or has_custom) return error.ConflictingProfileRule;
        errdefer if (diagnostic) |detail| {
            detail.source = rule_file.?;
        };
        const bytes = try readRuleFile(allocator, io, rule_file.?, diagnostic);
        defer allocator.free(bytes);
        owned_rule.* = rules.compileRuleFile(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
            if (diagnostic) |detail| {
                detail.line = detail.rule.line;
                detail.column = detail.rule.column;
                detail.cause = detail.rule.cause;
            }
            return err;
        };
        break :blk owned_rule.*.?.profile();
    } else if (has_custom) blk: {
        if (profile_name != null) return error.ConflictingProfileRule;
        break :blk try rules.compileCustom(
            cut_after orelse "",
            cut_before orelse "",
            restrict orelse "",
        );
    } else blk: {
        const profile_value = profile_name orelse return error.MissingDigest;
        break :blk rules.resolve(profile_value) catch |err| {
            if (diagnostic) |detail| detail.value = profile_value;
            return err;
        };
    };
    return .{
        .input = input_value,
        .profile = profile,
        .missed = missed,
        .min_len = min_len,
        .max_len = max_len,
        .format = format,
    };
}

fn readRuleFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    diagnostic: ?*Diagnostic,
) (error{ RuleFileOpenFailed, RuleFileReadFailed, RuleFileTooLarge } || std.mem.Allocator.Error)![]u8 {
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
        if (diagnostic) |detail| detail.cause = err;
        return error.RuleFileOpenFailed;
    };
    defer file.close(io);

    var read_buffer: [8192]u8 = undefined;
    var file_reader = std.Io.File.readerStreaming(file, io, &read_buffer);
    // Allow an EOF check after exactly the maximum document size.
    const bytes = file_reader.interface.allocRemaining(allocator, .limited(MAX_RULE_FILE_BYTES + 1)) catch |err| return switch (err) {
        error.OutOfMemory => error.OutOfMemory,
        error.StreamTooLong => error.RuleFileTooLarge,
        else => blk: {
            if (diagnostic) |detail| detail.cause = file_reader.err;
            break :blk error.RuleFileReadFailed;
        },
    };
    errdefer allocator.free(bytes);
    if (bytes.len > MAX_RULE_FILE_BYTES) return error.RuleFileTooLarge;
    return bytes;
}

const LengthBounds = struct {
    min: usize,
    max: usize,
};

fn parseLength(text: []const u8) error{InvalidLength}!LengthBounds {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidLength;
    if (colon == 0) return error.InvalidLength;
    const min = parseUnsigned(text[0..colon]) catch return error.InvalidLength;
    const max = if (colon + 1 == text.len)
        std.math.maxInt(usize)
    else
        parseUnsigned(text[colon + 1 ..]) catch return error.InvalidLength;
    if (min == 0 or min > max) return error.InvalidLength;
    return .{ .min = min, .max = max };
}

fn parseUnsigned(text: []const u8) error{InvalidValue}!usize {
    if (text.len == 0) return error.InvalidValue;
    var value: usize = 0;
    for (text) |byte| {
        if (byte < '0' or byte > '9') return error.InvalidValue;
        const digit: usize = byte - '0';
        if (value > (std.math.maxInt(usize) - digit) / 10) return error.InvalidValue;
        value = value * 10 + digit;
    }
    return value;
}

// --- Digest output ---

fn writeHeader(tsv: *output.Tsv) !void {
    try tsv.field("record");
    try tsv.delimiter();
    try tsv.field("identifier");
    try tsv.delimiter();
    try tsv.field("start");
    try tsv.delimiter();
    try tsv.field("end");
    try tsv.delimiter();
    try tsv.field("missed");
    try tsv.delimiter();
    try tsv.field("peptide");
    try tsv.endRow();
}

fn writeOccurrence(tsv: *output.Tsv, record_span: occurrence.RecordSpan, missed: usize) !void {
    const peptide = try record_span.span.slice(record_span.record.sequence);
    try tsv.number(record_span.record.ordinal);
    try tsv.delimiter();
    try tsv.field(record_span.record.identifier);
    try tsv.delimiter();
    try tsv.number(record_span.span.start);
    try tsv.delimiter();
    try tsv.number(record_span.span.end);
    try tsv.delimiter();
    try tsv.number(missed);
    try tsv.delimiter();
    try tsv.field(peptide);
    try tsv.endRow();
}

fn writeFasta(writer: *std.Io.Writer, record_span: occurrence.RecordSpan) !void {
    const peptide = try record_span.span.slice(record_span.record.sequence);
    try writer.writeByte('>');
    try writer.writeAll(record_span.record.identifier);
    try writer.writeByte('\n');
    try writer.writeAll(peptide);
    try writer.writeByte('\n');
}

fn writeCount(writer: *std.Io.Writer, counts: Counts) !void {
    var buffer: [128]u8 = undefined;
    const line = try std.fmt.bufPrint(&buffer, "records={d}\tresidues={d}\tsites={d}\tpeptides={d}\n", .{
        counts.records,
        counts.residues,
        counts.sites,
        counts.peptides,
    });
    try writer.writeAll(line);
}

fn addCounter(target: *usize, amount: usize) error{CounterOverflow}!void {
    target.* = std.math.add(usize, target.*, amount) catch return error.CounterOverflow;
}
