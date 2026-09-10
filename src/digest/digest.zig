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

const HELP_TEXT =
    "Usage: zpx digest INPUT --digest DIALECT:NAME [--missed N] [--length MIN:MAX] [--format tsv|count]\n" ++
    "\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "Defaults: --missed 0 --length 1: --format tsv\n" ++
    "--missed N includes peptides with 0 through N internal cleavage sites.\n" ++
    "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.\n" ++
    "Peptides start and end at cleavage sites or protein ends. No empty peptides are emitted.\n" ++
    "Lowercase ASCII is uppercased. A-Z are literal residues, not wildcards.\n" ++
    "TSV preserves duplicate occurrences in input, start, then end order.\n" ++
    "Record numbers and coordinates are zero-based; spans use [start, end) in normalized proteins.\n" ++
    "Count output reports records, residues, internal sites, and accepted occurrences.\n" ++
    "\n" ++
    "Profiles are case-sensitive. All cuts are after the listed residues:\n" ++
    "  expasy:trypsin    K,R; not before P, except in WKP and MRP.\n" ++
    "  expasy:trypsin_p  K,R; no restriction. Project rule, not an Expasy catalog entry.\n" ++
    "  expasy:lysc       K; no restriction.\n" ++
    "  openms:Trypsin    K,R,X; not before P.\n" ++
    "  openms:Trypsin/P  K,R,X; no restriction.\n" ++
    "  openms:Lys-C      K,X; not before P.\n" ++
    "  openms:Lys-C/P    K,X; no restriction.\n";

// --- Command and record processing ---

pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
) !Counts {
    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            try writer.writeAll(HELP_TEXT);
            return .{};
        }
    }

    const options = try parseOptions(args);
    var reader = try fasta.Reader.open(allocator, io, options.input);
    defer reader.deinit();
    return runReader(allocator, &reader, options, writer);
}

/// Processes records from a caller-owned FASTA reader.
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

        try sites.resize(allocator, record.sequence.len);
        const site_count = cleavage.findSites(options.profile, record.sequence, sites.items);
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
            if (!wrote_header) {
                try writeHeader(&tsv);
                wrote_header = true;
            }
            const record_span = occurrence.RecordSpan{
                .record = record,
                .span = .{ .start = window.start, .end = window.end },
            };
            try writeOccurrence(&tsv, record_span, window.missed);
            try addCounter(&counts.peptides, 1);
        }
    }

    if (options.format == .count) try writeCount(writer, counts);
    return counts;
}

// --- Option parsing ---

fn parseOptions(args: *cli.Args) !Options {
    var input: ?[]const u8 = null;
    var profile_name: ?[]const u8 = null;
    var missed: usize = 0;
    var min_len: usize = 1;
    var max_len: usize = std.math.maxInt(usize);
    var format: Format = .tsv;
    var missed_seen = false;
    var length_seen = false;
    var format_seen = false;

    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--digest")) {
            if (profile_name != null) return error.RepeatedOption;
            profile_name = try args.requireValue();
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
            } else if (std.mem.eql(u8, name, "count")) {
                format = .count;
            } else {
                return error.InvalidFormat;
            }
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }

    const input_value = input orelse return error.MissingInput;
    const profile_value = profile_name orelse return error.MissingDigest;
    return .{
        .input = input_value,
        .profile = try rules.resolve(profile_value),
        .missed = missed,
        .min_len = min_len,
        .max_len = max_len,
        .format = format,
    };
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
