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

/// The rule and every digestion option: what decides a protein's spans, apart from the protein.
pub const SpanSet = struct {
    profile: rules.Profile,
    specificity: cleavage.Specificity = .full,
    /// Ignored when `specificity` is `.none`.
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    initiator_met: bool = false,
};

/// The spans of one protein at a time, as coordinates into its sequence: no text, and no
/// allocation per protein once the site buffer has grown to the longest protein.
/// One `Spans` serves a whole input; it is not shared between threads.
pub const Spans = struct {
    allocator: std.mem.Allocator,
    set: SpanSet,
    /// Per protein: 0, its sites, then its length.
    boundaries_buffer: std.ArrayList(usize) = .empty,
    /// A rule without sites needs only the two ends, so it allocates nothing.
    end_boundaries: [2]usize = undefined,
    boundaries: []const usize = &.{},
    options: cleavage.SpanOptions = undefined,

    pub fn init(allocator: std.mem.Allocator, set: SpanSet) error{InvalidLength}!Spans {
        if (set.min_len == 0 or set.min_len > set.max_len) return error.InvalidLength;
        return .{ .allocator = allocator, .set = set };
    }

    pub fn deinit(self: *Spans) void {
        self.boundaries_buffer.deinit(self.allocator);
    }

    /// Finds the sites of `sequence`, a normalized protein. The other calls read this protein
    /// until the next `prepare`, and borrow `sequence` as long.
    pub fn prepare(self: *Spans, sequence: []const u8) !void {
        const boundaries: []usize = if (self.set.profile.rule == .no_cleavage) &self.end_boundaries else buffer: {
            // Room for the two ends and up to `len - 1` sites; an empty protein still has both ends.
            const slots = @max(std.math.add(usize, sequence.len, 1) catch return error.InputTooLarge, 2);
            try self.boundaries_buffer.resize(self.allocator, slots);
            break :buffer self.boundaries_buffer.items;
        };
        const site_count = if (sequence.len == 0) 0 else cleavage.findSites(self.set.profile.rule, sequence, boundaries[1..]);
        boundaries[0] = 0;
        boundaries[site_count + 1] = sequence.len;
        self.boundaries = boundaries[0 .. site_count + 2];
        self.options = .{
            .specificity = self.set.specificity,
            .missed = self.set.missed,
            .min_len = self.set.min_len,
            .max_len = self.set.max_len,
            .initiator_start = cleavage.initiatorStart(self.set.initiator_met, sequence),
        };
    }

    /// The protein's internal sites, increasing.
    pub fn sites(self: *const Spans) []const usize {
        return self.boundaries[1 .. self.boundaries.len - 1];
    }

    pub fn sequenceLen(self: *const Spans) usize {
        return self.boundaries[self.boundaries.len - 1];
    }

    /// Full spans without the initiator start come from the window kernels; every other set from the span cursor.
    pub fn fullWindows(self: *const Spans) bool {
        return self.options.specificity == .full and !self.options.initiator_start;
    }

    /// The number of spans, without building them.
    pub fn count(self: *const Spans) !usize {
        if (self.sequenceLen() == 0) return 0;
        if (self.fullWindows()) return cleavage.countBoundaryWindows(self.boundaries, self.set.missed, self.set.min_len, self.set.max_len);
        return cleavage.countSpans(self.sites(), self.sequenceLen(), self.options);
    }

    /// Valid only when `fullWindows()`.
    pub fn windowCursor(self: *const Spans) !cleavage.WindowCursor {
        std.debug.assert(self.fullWindows());
        return cleavage.WindowCursor.init(self.sites(), self.sequenceLen(), self.set.missed, self.set.min_len, self.set.max_len);
    }

    /// Valid for every set; `windowCursor` is faster for full spans without the initiator start.
    pub fn spanCursor(self: *const Spans) !cleavage.SpanCursor {
        return cleavage.SpanCursor.init(self.sites(), self.sequenceLen(), self.options);
    }

    /// The protein's spans in output order: increasing start, then increasing end.
    pub fn cursor(self: *const Spans) !Cursor {
        if (self.sequenceLen() == 0) return .{ .spans = try cleavage.SpanCursor.init(&.{}, 0, self.options) };
        return if (self.fullWindows()) .{ .windows = try self.windowCursor() } else .{ .spans = try self.spanCursor() };
    }
};

/// Either cursor behind one `next`; callers that loop over many spans can switch once instead.
pub const Cursor = union(enum) {
    windows: cleavage.WindowCursor,
    spans: cleavage.SpanCursor,

    pub fn next(self: *Cursor) ?cleavage.Window {
        return switch (self.*) {
            inline else => |*inner| inner.next(),
        };
    }
};

/// Processes records from a caller-owned FASTA reader.
/// On failure, `writer` may contain partial output, which the caller must discard.
pub fn runReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    options: Options,
    writer: *std.Io.Writer,
) !Counts {
    var spans = try Spans.init(allocator, .{
        .profile = options.profile,
        .specificity = options.specificity,
        .missed = options.missed,
        .min_len = options.min_len,
        .max_len = options.max_len,
        .initiator_met = options.initiator_met,
    });
    defer spans.deinit();

    var counts: Counts = .{};
    var emitter = Emitter{ .format = options.format, .writer = writer, .counts = &counts };

    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);

        if (record.sequence.len == 0) continue;

        try spans.prepare(record.sequence);
        try addCounter(&counts.sites, spans.sites().len);

        if (options.format == .count) {
            try addCounter(&counts.peptides, try spans.count());
            continue;
        }

        try emitter.beginRecord(record);
        // Each cursor gets its own row loop, so neither pays for the other's dispatch. The cursors
        // take the record's own length, which lets the compiler drop the per-row slice check.
        const set = spans.set;
        if (spans.fullWindows()) {
            var windows = try cleavage.WindowCursor.init(spans.sites(), record.sequence.len, set.missed, set.min_len, set.max_len);
            try emitter.writeRecord(record, &windows);
        } else {
            var span_cursor = try cleavage.SpanCursor.init(spans.sites(), record.sequence.len, spans.options);
            try emitter.writeRecord(record, &span_cursor);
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
    /// Compiled out of line, so the row loop keeps its own registers whatever the record loop holds.
    noinline fn writeRecord(self: *Emitter, record: fasta.ProteinRecord, cursor: anytype) !void {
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
        const Step = @TypeOf(cursor.*);
        while (@call(.always_inline, Step.next, .{cursor})) |window| {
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
