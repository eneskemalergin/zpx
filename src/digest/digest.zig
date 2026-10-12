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

    // Per protein: 0, its sites, then its length. The sites need at most `length - 1` slots.
    var boundaries_buffer: std.ArrayList(usize) = .empty;
    defer boundaries_buffer.deinit(allocator);
    // A rule without sites needs only the two ends, so it allocates nothing.
    var end_boundaries: [2]usize = undefined;

    var counts: Counts = .{};
    var emitter = Emitter{ .format = options.format, .writer = writer, .counts = &counts };

    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);

        if (record.sequence.len == 0) continue;

        const boundaries: []usize = if (options.profile.rule == .no_cleavage) &end_boundaries else buffer: {
            try boundaries_buffer.resize(allocator, std.math.add(usize, record.sequence.len, 1) catch return error.InputTooLarge);
            break :buffer boundaries_buffer.items;
        };
        const site_count = cleavage.findSites(options.profile.rule, record.sequence, boundaries[1..]);
        try addCounter(&counts.sites, site_count);
        boundaries[0] = 0;
        boundaries[site_count + 1] = record.sequence.len;

        const record_boundaries = boundaries[0 .. site_count + 2];
        const record_sites = record_boundaries[1 .. site_count + 1];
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
                try cleavage.countBoundaryWindows(record_boundaries, options.missed, options.min_len, options.max_len)
            else
                try cleavage.countSpans(record_sites, record.sequence.len, span_options);
            try addCounter(&counts.peptides, accepted);
            continue;
        }

        try emitter.beginRecord(record);
        if (full_windows) {
            var windows = try cleavage.WindowCursor.init(record_sites, record.sequence.len, options.missed, options.min_len, options.max_len);
            try emitter.writeRecord(record, &windows);
        } else {
            var spans = try cleavage.SpanCursor.init(record_sites, record.sequence.len, span_options);
            try emitter.writeRecord(record, &spans);
        }
    }

    if (options.format == .count) try writeCount(writer, counts);
    return counts;
}

// --- Digest output ---

const tsv_header = "record\tidentifier\tstart\tend\tmissed\tpeptide\n";

const Emitter = struct {
    format: Format,
    writer: *std.Io.Writer,
    counts: *Counts,
    /// The current record's ordinal and a tab, formatted once for all of its TSV rows.
    ordinal_field: [output.max_decimal_digits + 1]u8 = undefined,
    ordinal_len: usize = 0,
    wrote_header: bool = false,

    /// Checks and formats what every row of `record` shares, once per record.
    fn beginRecord(self: *Emitter, record: fasta.ProteinRecord) !void {
        if (self.format != .tsv) return;
        try output.checkField(record.identifier);
        const len = output.decimalLength(record.ordinal);
        output.writeDecimal(self.ordinal_field[0..len], record.ordinal);
        self.ordinal_field[len] = '\t';
        self.ordinal_len = len + 1;
    }

    /// Writes every span `cursor` yields for the record passed to the last `beginRecord`.
    fn writeRecord(self: *Emitter, record: fasta.ProteinRecord, cursor: anytype) !void {
        switch (self.format) {
            inline .tsv, .fasta => |format| try self.writeRows(format, record, cursor),
            .count => unreachable,
        }
    }

    /// One loop per format, with the row writer inlined: the format is decided once per record.
    /// Sequences hold only letters (the reader guarantees it), so peptides need no field check.
    fn writeRows(self: *Emitter, comptime format: Format, record: fasta.ProteinRecord, cursor: anytype) !void {
        var rows: usize = 0;
        // The cursor's step is inlined into each row loop: a call per row costs more than the step.
        const Cursor = @TypeOf(cursor.*);
        while (@call(.always_inline, Cursor.next, .{cursor})) |window| {
            const span = occurrence.Span{ .start = window.start, .end = window.end };
            const peptide = try span.slice(record.sequence);
            switch (format) {
                .tsv => {
                    if (!self.wrote_header) {
                        @branchHint(.unlikely);
                        try self.writer.writeAll(tsv_header);
                        self.wrote_header = true;
                    }
                    const head = .{ self.ordinal_field[0..self.ordinal_len], record.identifier, "\t" };
                    try output.writeRow(self.writer, 3, head, 3, .{ window.start, window.end, window.missed }, peptide);
                },
                .fasta => try output.writeRow(self.writer, 3, .{ ">", record.identifier, "\n" }, 0, .{}, peptide),
                .count => comptime unreachable,
            }
            rows += 1;
        }
        try addCounter(&self.counts.peptides, rows);
    }
};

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
