//! Runs digestion over records from a FASTA reader: full, semi-specific, or non-specific spans.

const std = @import("std");

const fasta = @import("fasta");
const output = @import("output");
const rules = @import("rules");
const cleavage = @import("cleavage");
const mass = @import("mass");
const mods = @import("mods");

pub const Format = enum {
    tsv,
    fasta,
    count,
    /// One row per peptidoform: ProForma 2.1 text and mass.
    forms,
};

pub const Options = struct {
    /// The rule and every digestion setting.
    set: SpanSet,
    /// Modifications. With `forms` or `count` every peptidoform is placed or counted; `tsv` and
    /// `fasta` take only fixed modifications on residues anywhere, through `set.mass.residues`.
    modifications: ?*const mods.Plan = null,
    format: Format = .tsv,
};

/// Counts from one complete input scan.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    sites: usize = 0,
    peptides: usize = 0,
    /// With a mass window: spans of the set left out because they hold a residue without a
    /// mass (B, J, X, or Z). They pass every other condition; having no mass, they are in no window.
    skipped: usize = 0,
    /// Under the `reject` ambiguity policy: records left out because they hold B, J, X, or Z.
    rejected: usize = 0,
    /// With modifications: peptidoforms, spans with a slot a variable modification may take, and
    /// the most peptidoforms of one span.
    forms: usize = 0,
    modifiable: usize = 0,
    most_forms: usize = 0,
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
    /// Keeps only spans whose peptide mass is in the window; null keeps spans of any mass and
    /// spans with ambiguous residues.
    mass: ?MassWindow = null,
    /// Whether a non-specific set finds its sites, which only its missed counts and the site
    /// count read. False skips them: non-specific spans then report no missed cleavages.
    nonspecific_sites: bool = true,
    ambiguity: Ambiguity = .skip,

    /// Whether the set leaves `sequence` out whole: under `reject`, a record holding an
    /// ambiguity code.
    pub fn rejects(self: SpanSet, sequence: []const u8) bool {
        return self.ambiguity == .reject and std.mem.indexOfAny(u8, sequence, ambiguity_codes) != null;
    }
};

/// What a set does with the ambiguity codes B, J, X, and Z, which have no mass: `skip` leaves out
/// each span that needs a mass and holds one; `reject` leaves out every record holding one.
pub const Ambiguity = enum { skip, reject };

pub const ambiguity_codes = "BJXZ";

pub const MassWindow = mass.Window;

/// The spans of one protein at a time, as coordinates into its sequence: no text, and no
/// allocation per protein once the site buffer has grown to the longest protein.
/// One `Spans` serves a whole input; it is not shared between threads.
pub const Spans = struct {
    allocator: std.mem.Allocator,
    set: SpanSet,
    finder: cleavage.SiteFinder,
    /// Per protein: 0, its sites, then its length.
    boundaries_buffer: std.ArrayList(usize) = .empty,
    /// A rule without sites needs only the two ends, so it allocates nothing.
    end_boundaries: [2]usize = undefined,
    boundaries: []const usize = &.{},
    options: cleavage.SpanOptions = undefined,
    /// With a mass window: per protein, the residue mass before each position.
    running_buffer: std.ArrayList(mass.Mass) = .empty,
    /// With a mass window: per protein, the positions of residues without a mass.
    unknown_buffer: std.ArrayList(usize) = .empty,
    /// With a mass window: residue masses by byte, 0 for every byte without one.
    residue_masses: [256]mass.Mass = @splat(0),
    residue_min: mass.Mass = 0,
    residue_max: mass.Mass = 0,
    /// The longest protein whose sum cannot overflow, at the heaviest residue in the table.
    unchecked_len: usize = 0,

    pub fn init(allocator: std.mem.Allocator, set: SpanSet) error{ InvalidLength, InvalidMass }!Spans {
        if (set.min_len == 0 or set.min_len > set.max_len) return error.InvalidLength;
        var self = Spans{ .allocator = allocator, .set = set, .finder = .init(set.profile.rule) };
        if (set.mass) |window| {
            if (window.min > window.max) return error.InvalidMass;
            for (window.residues.masses, 'A'..) |residue_mass, letter| self.residue_masses[letter] = residue_mass;
            const heaviest = @max(std.mem.max(mass.Mass, &window.residues.masses), 1);
            self.unchecked_len = std.math.cast(usize, (std.math.maxInt(mass.Mass) - mass.water) / heaviest) orelse std.math.maxInt(usize);
            // The window bounds the whole peptide; the spans' sums cover only their residues. Every
            // span has a positive sum, so a window below water's mass holds none.
            const unbounded = std.math.maxInt(mass.Mass);
            self.residue_min = window.min -| mass.water;
            self.residue_max = if (window.max == unbounded) unbounded else window.max -| mass.water;
        }
        return self;
    }

    pub fn deinit(self: *Spans) void {
        self.boundaries_buffer.deinit(self.allocator);
        self.running_buffer.deinit(self.allocator);
        self.unknown_buffer.deinit(self.allocator);
    }

    /// Finds the sites of `sequence`, a normalized protein. The other calls read this protein
    /// until the next `prepare`, and borrow `sequence` as long.
    pub fn prepare(self: *Spans, sequence: []const u8) !void {
        const without_sites = self.set.profile.rule == .no_cleavage or (self.set.specificity == .none and !self.set.nonspecific_sites);
        if (without_sites) {
            self.end_boundaries = .{ 0, sequence.len };
            self.boundaries = &self.end_boundaries;
        } else {
            self.boundaries = try self.finder.boundaries(self.allocator, &self.boundaries_buffer, sequence);
        }
        self.options = .{
            .specificity = self.set.specificity,
            .missed = self.set.missed,
            .min_len = self.set.min_len,
            .max_len = self.set.max_len,
            .initiator_start = cleavage.initiatorStart(self.set.initiator_met, sequence),
        };
        if (self.set.mass != null) try self.prepareMasses(sequence);
    }

    /// Sums the residue masses once per protein. A protein's mass plus water must stay below
    /// 2^64 nDa (about 1.8e10 Da, some 80 million residues), so every span's mass is exact.
    fn prepareMasses(self: *Spans, sequence: []const u8) !void {
        try self.running_buffer.resize(self.allocator, sequence.len + 1);
        self.unknown_buffer.clearRetainingCapacity();
        const running = self.running_buffer.items;
        running[0] = 0;
        // Proteins up to `unchecked_len` cannot overflow, so their loop has no check.
        if (sequence.len <= self.unchecked_len) {
            try self.sumMasses(false, sequence, running);
        } else {
            try self.sumMasses(true, sequence, running);
        }
        self.options.mass = .{ .running = running, .unknown = self.unknown_buffer.items, .min = self.residue_min, .max = self.residue_max };
    }

    fn sumMasses(self: *Spans, comptime checked: bool, sequence: []const u8, running: []mass.Mass) !void {
        var sum: mass.Mass = 0;
        for (sequence, running[1..], 0..) |residue, *slot, position| {
            const residue_mass = self.residue_masses[residue];
            if (residue_mass == 0) {
                @branchHint(.unlikely);
                try self.unknown_buffer.append(self.allocator, position);
            }
            if (checked) {
                sum = std.math.add(mass.Mass, sum, residue_mass) catch return error.InputTooLarge;
            } else {
                sum += residue_mass;
            }
            slot.* = sum;
        }
        if (sum > std.math.maxInt(mass.Mass) - mass.water) return error.InputTooLarge;
    }

    /// The neutral mass of a span of this protein, residues plus water. Valid only with a mass window.
    pub fn peptideMass(self: *const Spans, window: cleavage.Window) mass.Mass {
        const running = self.options.mass.?.running;
        return running[window.end] - running[window.start] + mass.water;
    }

    /// The protein's internal sites, increasing.
    pub fn sites(self: *const Spans) []const usize {
        return self.boundaries[1 .. self.boundaries.len - 1];
    }

    fn sequenceLen(self: *const Spans) usize {
        return self.boundaries[self.boundaries.len - 1];
    }

    /// Full spans come from the window kernels, which step from boundary to boundary; semi and
    /// non-specific spans from the span cursors, which step through the starts.
    fn fullWindows(self: *const Spans) bool {
        return self.options.specificity == .full;
    }

    /// The number of spans, without building them.
    pub fn count(self: *const Spans) !usize {
        if (self.sequenceLen() == 0) return 0;
        const set = self.set;
        if (self.options.mass) |bounds| {
            if (self.fullWindows()) return cleavage.countMassWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start, bounds);
            return cleavage.countMassSpans(self.boundaries, self.options);
        }
        if (self.fullWindows()) return cleavage.countBoundaryWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start);
        return cleavage.countSpans(self.sites(), self.sequenceLen(), self.options);
    }

    /// With a mass window, the spans of the set left out because they hold a residue without a
    /// mass; 0 without a window. Costs two counts for a protein with such a residue, none otherwise.
    pub fn skipped(self: *const Spans) !usize {
        const bounds = self.options.mass orelse return 0;
        if (bounds.unknown.len == 0) return 0;
        // Every span of the set, less those that hold only residues with masses.
        var any_mass = bounds;
        any_mass.min = 0;
        any_mass.max = std.math.maxInt(u64);
        var known_options = self.options;
        known_options.mass = any_mass;
        var all_options = self.options;
        all_options.mass = null;
        const set = self.set;
        if (self.fullWindows()) {
            const all = try cleavage.countBoundaryWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start);
            return all - try cleavage.countMassWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start, any_mass);
        }
        const all = try cleavage.countSpans(self.sites(), self.sequenceLen(), all_options);
        return all - try cleavage.countMassSpans(self.boundaries, known_options);
    }

    /// Valid only when `fullWindows()`, without a mass window or the initiator start.
    fn windowCursor(self: *const Spans) !cleavage.WindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass == null and !self.options.initiator_start);
        return cleavage.WindowCursor.init(self.sites(), self.sequenceLen(), self.set.missed, self.set.min_len, self.set.max_len);
    }

    /// Valid only when `fullWindows()`, without a mass window and with the initiator start.
    fn initiatorWindowCursor(self: *const Spans) !cleavage.InitiatorWindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass == null and self.options.initiator_start);
        return cleavage.InitiatorWindowCursor.init(self.sites(), self.sequenceLen(), self.set.missed, self.set.min_len, self.set.max_len);
    }

    /// Valid only when `fullWindows()` and with a mass window.
    pub fn massWindowCursor(self: *const Spans) !cleavage.MassWindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass != null);
        return cleavage.MassWindowCursor.init(self.boundaries, self.set.missed, self.set.min_len, self.set.max_len, self.options.initiator_start, self.options.mass.?);
    }

    /// Valid for every set without a mass window; `windowCursor` is faster for full spans.
    fn spanCursor(self: *const Spans) !cleavage.SpanCursor {
        return cleavage.SpanCursor.init(self.sites(), self.sequenceLen(), self.options);
    }

    /// Valid for every set with a mass window; `massWindowCursor` is faster for full spans.
    fn massSpanCursor(self: *const Spans) !cleavage.MassSpanCursor {
        return cleavage.MassSpanCursor.init(self.boundaries, self.options);
    }

    /// Valid for non-specific sets with a mass window: each end's starts at once, ends increasing.
    pub fn massEndCursor(self: *const Spans) !cleavage.MassEndCursor {
        std.debug.assert(self.set.specificity == .none);
        return cleavage.MassEndCursor.init(self.boundaries, self.options);
    }

    /// Valid for semi-specific sets with a mass window: spans sharing a site, in runs.
    pub fn massSiteCursor(self: *const Spans) !cleavage.MassSiteCursor {
        std.debug.assert(self.set.specificity == .semi);
        return cleavage.MassSiteCursor.init(self.boundaries, self.options);
    }

    /// The protein's spans in output order: increasing start, then increasing end.
    pub fn cursor(self: *const Spans) !Cursor {
        if (self.options.mass != null) {
            return if (self.fullWindows()) .{ .mass_windows = try self.massWindowCursor() } else .{ .mass_spans = try self.massSpanCursor() };
        }
        if (self.sequenceLen() == 0) return .{ .spans = try cleavage.SpanCursor.init(&.{}, 0, self.options) };
        if (!self.fullWindows()) return .{ .spans = try self.spanCursor() };
        return if (self.options.initiator_start) .{ .initiator_windows = try self.initiatorWindowCursor() } else .{ .windows = try self.windowCursor() };
    }
};

/// Either cursor behind one `next`; callers that loop over many spans can switch once instead.
pub const Cursor = union(enum) {
    windows: cleavage.WindowCursor,
    initiator_windows: cleavage.InitiatorWindowCursor,
    spans: cleavage.SpanCursor,
    mass_windows: cleavage.MassWindowCursor,
    mass_spans: cleavage.MassSpanCursor,

    pub fn next(self: *Cursor) ?cleavage.Window {
        return switch (self.*) {
            inline else => |*inner| inner.next(),
        };
    }
};

/// Span output (TSV, FASTA) carries no modifications: it takes fixed ones on residues anywhere,
/// which matter only to a mass window.
pub fn checkFormat(plan: ?*const mods.Plan, has_mass: bool, format: Format) error{ ModificationsNeedForms, FixedModsWithoutMass }!void {
    const given = plan orelse return;
    if (given.isEmpty() or format == .forms or format == .count) return;
    if (!given.onlyResidueFixed()) return error.ModificationsNeedForms;
    if (!has_mass) return error.FixedModsWithoutMass;
}

/// Processes records from a caller-owned FASTA reader. `checkFormat` errors come before any
/// record is read.
/// On failure, `writer` may contain partial output, which the caller must discard.
pub fn runReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    options: Options,
    writer: *std.Io.Writer,
) !Counts {
    try checkFormat(options.modifications, options.set.mass != null, options.format);
    // Fixed modifications on residues anywhere need only the residue table the spans use.
    const modified = if (options.modifications) |plan| !plan.onlyResidueFixed() else false;
    if (options.format == .forms or (options.format == .count and modified)) return runForms(allocator, reader, options, writer);
    var span_set = options.set;
    if (options.modifications) |plan| {
        if (span_set.mass) |*window| window.residues = plan.residues();
    }
    var spans = try Spans.init(allocator, span_set);
    defer spans.deinit();

    var counts: Counts = .{};
    var emitter = Emitter{ .format = options.format, .writer = writer, .counts = &counts };

    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);

        if (record.sequence.len == 0) continue;
        if (options.set.rejects(record.sequence)) {
            try addCounter(&counts.rejected, 1);
            continue;
        }

        try spans.prepare(record.sequence);
        try addCounter(&counts.sites, spans.sites().len);
        try addCounter(&counts.skipped, try spans.skipped());

        if (options.format == .count) {
            try addCounter(&counts.peptides, try spans.count());
            continue;
        }

        try emitter.beginRecord(record);
        // Each cursor gets its own row loop, so none pays for another's dispatch. The cursors
        // take the record's own length, which lets the compiler drop the per-row slice check.
        const set = spans.set;
        if (spans.options.mass != null) {
            if (spans.fullWindows()) {
                var mass_windows = try spans.massWindowCursor();
                try emitter.writeRecord(record, &mass_windows);
            } else {
                var mass_spans = try spans.massSpanCursor();
                try emitter.writeRecord(record, &mass_spans);
            }
        } else if (spans.fullWindows() and spans.options.initiator_start) {
            var windows = try cleavage.InitiatorWindowCursor.init(spans.sites(), record.sequence.len, set.missed, set.min_len, set.max_len);
            try emitter.writeRecord(record, &windows);
        } else if (spans.fullWindows()) {
            var windows = try cleavage.WindowCursor.init(spans.sites(), record.sequence.len, set.missed, set.min_len, set.max_len);
            try emitter.writeRecord(record, &windows);
        } else {
            var span_cursor = try cleavage.SpanCursor.init(spans.sites(), record.sequence.len, spans.options);
            try emitter.writeRecord(record, &span_cursor);
        }
    }

    if (options.format == .count) try writeCount(writer, counts, options.set, false);
    return counts;
}

/// Peptidoforms: each span's modifications placed, each form's mass computed, and the forms in the
/// window written or counted. Spans come from the mass cursors with the window widened by how far
/// modifications can move a mass, so a span none of whose forms can be in the window costs nothing.
fn runForms(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    options: Options,
    writer: *std.Io.Writer,
) !Counts {
    const unmodified = mods.Plan{};
    const plan = options.modifications orelse &unmodified;
    // Without a window, and when no form can weigh zero or less, every form counts, so counting
    // needs neither masses nor forms. Caps need the forms themselves; every other plan counts
    // from prefix sums.
    if (options.format == .count and options.set.mass == null and !plan.capped and plan.formsHaveMass(options.set.min_len)) return countForms(allocator, reader, options.set, plan, writer);
    const unbounded = std.math.maxInt(mass.Mass);
    const window = options.set.mass orelse MassWindow{};
    const bounds = plan.deltaBounds();
    var span_set = options.set;
    span_set.mass = .{
        .min = window.min -| bounds.up,
        .max = if (window.max == unbounded) unbounded else window.max +| bounds.down,
        .residues = plan.residues(),
    };
    var spans = try Spans.init(allocator, span_set);
    defer spans.deinit();
    var placer = mods.Placer.init(allocator, plan);
    defer placer.deinit();
    placer.record_marks = options.format == .forms;
    var counts: Counts = .{};
    var forms = FormWriter{ .writer = writer, .min = window.min, .max = window.max, .write = options.format == .forms };
    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);
        if (record.sequence.len == 0) continue;
        if (options.set.rejects(record.sequence)) {
            try addCounter(&counts.rejected, 1);
            continue;
        }
        try spans.prepare(record.sequence);
        try addCounter(&counts.sites, spans.sites().len);
        try addCounter(&counts.skipped, try spans.skipped());
        try placer.prepare(record.sequence);
        if (forms.write) try forms.beginRecord(record);
        const protein_starts_after_initiator = spans.options.initiator_start;
        var cursor = try spans.cursor();
        while (cursor.next()) |span| {
            try placer.select(.{
                .start = span.start,
                .end = span.end,
                .protein_n = span.start == 0 or (protein_starts_after_initiator and span.start == 1),
                .protein_c = span.end == record.sequence.len,
            });
            const base = spans.peptideMass(span);
            const found = if (forms.write) found: {
                forms.beginSpan(span, base);
                try placer.forEach(&forms);
                break :found forms.rows;
            } else std.math.cast(usize, try placer.countWithin(base, window.min, window.max)) orelse return error.CounterOverflow;
            if (found == 0) continue;
            try addCounter(&counts.peptides, 1);
            try addCounter(&counts.forms, found);
            if (placer.candidates.items.len > 0) try addCounter(&counts.modifiable, 1);
            counts.most_forms = @max(counts.most_forms, found);
        }
    }
    if (options.format == .count) try writeCount(writer, counts, options.set, true);
    return counts;
}

/// Counts every peptidoform without a window: the plain span cursors, and each span's count in
/// constant time from per-protein prefix sums. A span holding a residue without a mass has no
/// forms and is counted as skipped.
fn countForms(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    set: SpanSet,
    plan: *const mods.Plan,
    writer: *std.Io.Writer,
) !Counts {
    var spans = try Spans.init(allocator, set);
    defer spans.deinit();
    var placer = mods.Placer.init(allocator, plan);
    defer placer.deinit();
    var counts: Counts = .{};
    while (try reader.next()) |record| {
        try addCounter(&counts.records, 1);
        try addCounter(&counts.residues, record.sequence.len);
        if (record.sequence.len == 0) continue;
        if (set.rejects(record.sequence)) {
            try addCounter(&counts.rejected, 1);
            continue;
        }
        try spans.prepare(record.sequence);
        try addCounter(&counts.sites, spans.sites().len);
        try placer.prepareCounting(record.sequence);
        var cursor = try spans.cursor();
        // One loop per cursor kind, each with its step inlined.
        const forms = switch (cursor) {
            inline else => |*inner| try countRecordForms(&placer, inner, spans.options.initiator_start, record.sequence.len, &counts),
        };
        try addCounter(&counts.forms, std.math.cast(usize, forms) orelse return error.CounterOverflow);
    }
    try writeCount(writer, counts, set, true);
    return counts;
}

noinline fn countRecordForms(placer: *mods.Placer, cursor: anytype, after_initiator: bool, len: usize, counts: *Counts) error{CounterOverflow}!u64 {
    var forms: u64 = 0;
    const Step = @TypeOf(cursor.*);
    while (@call(.always_inline, Step.next, .{cursor})) |span| {
        if (placer.holdsUnknown(span.start, span.end)) {
            @branchHint(.unlikely);
            counts.skipped += 1;
            continue;
        }
        const found = try placer.countSpan(.{
            .start = span.start,
            .end = span.end,
            .protein_n = span.start == 0 or (after_initiator and span.start == 1),
            .protein_c = span.end == len,
        });
        counts.peptides += 1;
        forms = std.math.add(u64, forms, found.forms) catch return error.CounterOverflow;
        counts.modifiable += @intFromBool(found.modifiable);
        counts.most_forms = @max(counts.most_forms, std.math.cast(usize, found.forms) orelse std.math.maxInt(usize));
    }
    return forms;
}

/// Writes or counts the forms of one span that fall in the window.
const FormWriter = struct {
    writer: *std.Io.Writer,
    min: mass.Mass,
    max: mass.Mass,
    write: bool,
    wrote_header: bool = false,
    ordinal_field: [output.max_decimal_digits + 1]u8 = undefined,
    ordinal_len: usize = 0,
    identifier: []const u8 = "",
    span: cleavage.Window = undefined,
    base: mass.Mass = 0,
    rows: usize = 0,
    /// What every row of the span starts with: record, identifier, start, end, and missed, each
    /// followed by a tab.
    head_buffer: [256]u8 = undefined,
    head_len: usize = 0,

    const header = "record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n";

    fn beginRecord(self: *FormWriter, record: fasta.ProteinRecord) !void {
        try output.checkField(record.identifier);
        const len = output.decimalLength(record.ordinal);
        output.writeDecimal(self.ordinal_field[0..len], record.ordinal);
        self.ordinal_field[len] = '\t';
        self.ordinal_len = len + 1;
        self.identifier = record.identifier;
    }

    fn beginSpan(self: *FormWriter, span: cleavage.Window, base: mass.Mass) void {
        self.span = span;
        self.base = base;
        self.rows = 0;
        self.head_len = 0;
    }

    /// Writes the span's shared fields, formatting them on its first row in the window only.
    inline fn writeHead(self: *FormWriter) !void {
        const numbers = [_]usize{ self.span.start, self.span.end, self.span.missed };
        var needed = self.ordinal_len + self.identifier.len + 1;
        for (numbers) |value| needed += output.decimalLength(value) + 1;
        if (needed > self.head_buffer.len) {
            @branchHint(.unlikely);
            try self.writer.writeAll(self.ordinal_field[0..self.ordinal_len]);
            try self.writer.writeAll(self.identifier);
            try self.writer.writeByte('\t');
            for (numbers) |value| try self.writer.print("{d}\t", .{value});
            return;
        }
        if (self.head_len == 0) {
            var at: usize = 0;
            for ([_][]const u8{ self.ordinal_field[0..self.ordinal_len], self.identifier, "\t" }) |part| {
                @memcpy(self.head_buffer[at..][0..part.len], part);
                at += part.len;
            }
            for (numbers) |value| {
                const digits = output.decimalLength(value);
                output.writeDecimal(self.head_buffer[at..][0..digits], value);
                at += digits;
                self.head_buffer[at] = '\t';
                at += 1;
            }
            self.head_len = at;
        }
        try self.writer.writeAll(self.head_buffer[0..self.head_len]);
    }

    pub inline fn form(self: *FormWriter, placer: *mods.Placer, depth: usize, delta: mods.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        self.rows += 1;
        if (!self.write) return;
        if (!self.wrote_header) {
            @branchHint(.unlikely);
            try self.writer.writeAll(header);
            self.wrote_header = true;
        }
        try self.writeHead();
        try placer.writeForm(depth, self.writer);
        try self.writer.writeByte('\t');
        try mass.formatDaltons(@intCast(total), self.writer);
        try self.writer.writeByte('\n');
    }
};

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
            .count, .forms => unreachable,
        }
    }

    /// One loop per format, with the row writer inlined: the format is decided once per record.
    /// Sequences hold only letters (the reader guarantees it), so peptides need no field check.
    fn writeRows(self: *Emitter, comptime format: Format, record: fasta.ProteinRecord, cursor: anytype) !void {
        var rows: usize = 0;
        // The cursor's step is inlined into each row loop: a call per row costs more than the step.
        const Step = @TypeOf(cursor.*);
        while (@call(.always_inline, Step.next, .{cursor})) |window| {
            const peptide = record.sequence[window.start..window.end];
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
                .count, .forms => comptime unreachable,
            }
            rows += 1;
        }
        try addCounter(&self.counts.peptides, rows);
    }
};

/// The count line: `skipped` with a mass window or forms, `rejected` under `reject`, and the
/// form counts with forms.
fn writeCount(writer: *std.Io.Writer, counts: Counts, set: SpanSet, with_forms: bool) !void {
    var buffer: [160]u8 = undefined;
    const line = try std.fmt.bufPrint(&buffer, "records={d}\tresidues={d}\tsites={d}\tpeptides={d}", .{
        counts.records,
        counts.residues,
        counts.sites,
        counts.peptides,
    });
    try writer.writeAll(line);
    if (set.mass != null or with_forms) try writer.print("\tskipped={d}", .{counts.skipped});
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (with_forms) try writer.print("\tpeptidoforms={d}\tmodifiable={d}\tmost_forms={d}", .{ counts.forms, counts.modifiable, counts.most_forms });
    try writer.writeAll("\n");
}

/// Adds `amount` to a count, failing instead of wrapping.
pub fn addCounter(target: *usize, amount: usize) error{CounterOverflow}!void {
    target.* = std.math.add(usize, target.*, amount) catch return error.CounterOverflow;
}
