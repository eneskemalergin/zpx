//! Runs digestion over records from a FASTA reader: full, semi-specific, or non-specific spans.

const std = @import("std");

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
    specificity: cleavage.Specificity = .full,
    /// Ignored when `specificity` is `.none`.
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    initiator_met: bool = false,
    format: Format = .tsv,
};

/// Counts from one complete input scan.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    sites: usize = 0,
    peptides: usize = 0,
};

// --- Record processing ---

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
    var emitter = Emitter{ .format = options.format, .writer = writer, .tsv = output.Tsv.init(writer), .counts = &counts };

    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);

        if (record.sequence.len == 0) continue;

        const site_capacity = if (options.profile.rule == .no_cleavage) 0 else record.sequence.len;
        try sites.resize(allocator, site_capacity);
        const site_count = cleavage.findSites(options.profile.rule, record.sequence, sites.items);
        try addCounter(&counts.sites, site_count);

        const record_sites = sites.items[0..site_count];
        const span_options = cleavage.SpanOptions{
            .specificity = options.specificity,
            .missed = options.missed,
            .min_len = options.min_len,
            .max_len = options.max_len,
            .initiator_start = cleavage.initiatorStart(options.initiator_met, record.sequence),
        };
        // Full spans without the initiator start keep the window kernels tuned for that case.
        const full_windows = span_options.specificity == .full and !span_options.initiator_start;

        if (options.format == .count) {
            const accepted = if (full_windows)
                try cleavage.countAcceptedWindows(record_sites, record.sequence.len, options.missed, options.min_len, options.max_len)
            else
                try cleavage.countSpans(record_sites, record.sequence.len, span_options);
            try addCounter(&counts.peptides, accepted);
            continue;
        }

        if (full_windows) {
            var windows = try cleavage.WindowCursor.init(record_sites, record.sequence.len, options.missed, options.min_len, options.max_len);
            while (windows.next()) |window| try emit(&emitter, record, window);
        } else {
            var spans = try cleavage.SpanCursor.init(record_sites, record.sequence.len, span_options);
            while (spans.next()) |span| try emit(&emitter, record, span);
        }
    }

    if (options.format == .count) try writeCount(writer, counts);
    return counts;
}

// --- Digest output ---

const Emitter = struct {
    format: Format,
    writer: *std.Io.Writer,
    tsv: output.Tsv,
    counts: *Counts,
    wrote_header: bool = false,
};

fn emit(emitter: *Emitter, record: fasta.ProteinRecord, window: cleavage.Window) !void {
    const record_span = occurrence.RecordSpan{
        .record = record,
        .span = .{ .start = window.start, .end = window.end },
    };
    switch (emitter.format) {
        .tsv => {
            if (!emitter.wrote_header) {
                try writeHeader(&emitter.tsv);
                emitter.wrote_header = true;
            }
            try writeOccurrence(&emitter.tsv, record_span, window.missed);
        },
        .fasta => try writeFasta(emitter.writer, record_span),
        .count => unreachable,
    }
    try addCounter(&emitter.counts.peptides, 1);
}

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
