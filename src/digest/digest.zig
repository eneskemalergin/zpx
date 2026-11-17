//! Runs digestion over records from a FASTA reader: full, semi-specific, or non-specific spans,
//! optionally in a mass window and with modifications, written as TSV, FASTA, peptidoforms, or
//! counts.

const std = @import("std");

const cleavage = @import("cleavage");
const definition = @import("definition");
const fasta = @import("fasta");
const output = @import("output");
const mass = @import("mass");
const mods = @import("mods");

pub const Format = enum {
    tsv,
    fasta,
    count,
    forms,
};

const Definition = definition.Definition;

pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    sites: usize = 0,
    occurrences: usize = 0,
    skipped: usize = 0,
    rejected: usize = 0,
    peptidoforms: usize = 0,
    modifiable: usize = 0,
    most_forms: usize = 0,
};

pub const Spans = struct {
    allocator: std.mem.Allocator,
    definition: *const Definition,
    window: ?mass.Window,
    sites_found: Sites,
    finder: cleavage.SiteFinder,
    boundaries_buffer: std.ArrayList(usize) = .empty,
    end_boundaries: [2]usize = undefined,
    boundaries: []const usize = &.{},
    options: cleavage.SpanOptions = undefined,
    running_buffer: std.ArrayList(mass.Mass) = .empty,
    unknown_buffer: std.ArrayList(usize) = .empty,
    residue_masses: [256]mass.Mass = @splat(0),
    residue_min: mass.Mass = 0,
    residue_max: mass.Mass = 0,

    pub const Sites = enum { all, bounding };

    pub fn init(allocator: std.mem.Allocator, set: *const Definition, sites_found: Sites) Spans {
        return initWindow(allocator, set, sites_found, set.mass);
    }

    pub fn initWindow(allocator: std.mem.Allocator, set: *const Definition, sites_found: Sites, window: ?mass.Window) Spans {
        var self = Spans{ .allocator = allocator, .definition = set, .window = window, .sites_found = sites_found, .finder = .init(set.rule.rule) };
        if (window) |bounds| {
            for (set.residues().masses, 'A'..) |residue_mass, letter| self.residue_masses[letter] = residue_mass;
            // The window bounds the whole peptide; the spans' sums cover only their residues. Every
            // span has a positive sum, so a window below water's mass holds none.
            const unbounded = std.math.maxInt(mass.Mass);
            self.residue_min = bounds.min -| mass.WATER;
            self.residue_max = if (bounds.max == unbounded) unbounded else bounds.max -| mass.WATER;
        }
        return self;
    }

    pub fn deinit(self: *Spans) void {
        self.boundaries_buffer.deinit(self.allocator);
        self.running_buffer.deinit(self.allocator);
        self.unknown_buffer.deinit(self.allocator);
    }

    pub fn prepare(self: *Spans, sequence: []const u8) !void {
        const set = self.definition;
        const without_sites = set.rule.rule == .no_cleavage or (set.specificity == .none and self.sites_found == .bounding);
        if (without_sites) {
            self.end_boundaries = .{ 0, sequence.len };
            self.boundaries = &self.end_boundaries;
        } else {
            self.boundaries = try self.finder.boundaries(self.allocator, &self.boundaries_buffer, sequence);
        }
        self.options = .{
            .specificity = set.specificity,
            .missed = set.missed,
            .min_len = set.length.min,
            .max_len = set.length.max,
            .initiator_start = cleavage.initiatorStart(set.initiator_met, sequence),
        };
        if (self.window != null) try self.prepareMasses(sequence);
    }

    fn prepareMasses(self: *Spans, sequence: []const u8) !void {
        try self.running_buffer.resize(self.allocator, sequence.len + 1);
        self.unknown_buffer.clearRetainingCapacity();
        const running = self.running_buffer.items;
        running[0] = 0;
        var sum: mass.Mass = 0;
        for (sequence, running[1..], 0..) |residue, *slot, position| {
            const residue_mass = self.residue_masses[residue];
            if (residue_mass == 0) {
                @branchHint(.unlikely);
                try self.unknown_buffer.append(self.allocator, position);
            }
            sum = std.math.add(mass.Mass, sum, residue_mass) catch return error.InputTooLarge;
            slot.* = sum;
        }
        if (sum > std.math.maxInt(mass.Mass) - mass.WATER) return error.InputTooLarge;
        self.options.mass = .{ .running = running, .unknown = self.unknown_buffer.items, .min = self.residue_min, .max = self.residue_max };
    }

    pub fn peptideMass(self: *const Spans, window: cleavage.Window) mass.Mass {
        const running = self.options.mass.?.running;
        return running[window.end] - running[window.start] + mass.WATER;
    }

    pub fn sites(self: *const Spans) []const usize {
        return self.boundaries[1 .. self.boundaries.len - 1];
    }

    fn sequenceLen(self: *const Spans) usize {
        return self.boundaries[self.boundaries.len - 1];
    }

    fn fullWindows(self: *const Spans) bool {
        return self.options.specificity == .full;
    }

    pub fn count(self: *const Spans) !usize {
        if (self.sequenceLen() == 0) return 0;
        const set = self.options;
        if (self.options.mass) |bounds| {
            if (self.fullWindows()) return cleavage.countMassWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start, bounds);
            return cleavage.countMassSpans(self.boundaries, self.options);
        }
        if (self.fullWindows()) return cleavage.countBoundaryWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start);
        return cleavage.countSpans(self.sites(), self.sequenceLen(), self.options);
    }

    pub fn skipped(self: *const Spans) !usize {
        const bounds = self.options.mass orelse return 0;
        if (bounds.unknown.len == 0) return 0;
        var any_mass = bounds;
        any_mass.min = 0;
        any_mass.max = std.math.maxInt(u64);
        var known_options = self.options;
        known_options.mass = any_mass;
        var all_options = self.options;
        all_options.mass = null;
        const set = self.options;
        if (self.fullWindows()) {
            const all = try cleavage.countBoundaryWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start);
            return all - try cleavage.countMassWindows(self.boundaries, set.missed, set.min_len, set.max_len, self.options.initiator_start, any_mass);
        }
        const all = try cleavage.countSpans(self.sites(), self.sequenceLen(), all_options);
        return all - try cleavage.countMassSpans(self.boundaries, known_options);
    }

    fn windowCursor(self: *const Spans) !cleavage.WindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass == null and !self.options.initiator_start);
        return cleavage.WindowCursor.init(self.sites(), self.sequenceLen(), self.options.missed, self.options.min_len, self.options.max_len);
    }

    fn initiatorWindowCursor(self: *const Spans) !cleavage.InitiatorWindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass == null and self.options.initiator_start);
        return cleavage.InitiatorWindowCursor.init(self.sites(), self.sequenceLen(), self.options.missed, self.options.min_len, self.options.max_len);
    }

    pub fn massWindowCursor(self: *const Spans) !cleavage.MassWindowCursor {
        std.debug.assert(self.fullWindows() and self.options.mass != null);
        return cleavage.MassWindowCursor.init(self.boundaries, self.options.missed, self.options.min_len, self.options.max_len, self.options.initiator_start, self.options.mass.?);
    }

    fn spanCursor(self: *const Spans) !cleavage.SpanCursor {
        return cleavage.SpanCursor.init(self.sites(), self.sequenceLen(), self.options);
    }

    fn massSpanCursor(self: *const Spans) !cleavage.MassSpanCursor {
        return cleavage.MassSpanCursor.init(self.boundaries, self.options);
    }

    pub fn massEndCursor(self: *const Spans) !cleavage.MassEndCursor {
        std.debug.assert(self.options.specificity == .none);
        return cleavage.MassEndCursor.init(self.boundaries, self.options);
    }

    pub fn massSiteCursor(self: *const Spans) !cleavage.MassSiteCursor {
        std.debug.assert(self.options.specificity == .semi);
        return cleavage.MassSiteCursor.init(self.boundaries, self.options);
    }

    pub fn cursor(self: *const Spans) !Cursor {
        if (self.options.mass != null) {
            return if (self.fullWindows()) .{ .mass_windows = try self.massWindowCursor() } else .{ .mass_spans = try self.massSpanCursor() };
        }
        if (self.sequenceLen() == 0) return .{ .spans = try cleavage.SpanCursor.init(&.{}, 0, self.options) };
        if (!self.fullWindows()) return .{ .spans = try self.spanCursor() };
        return if (self.options.initiator_start) .{ .initiator_windows = try self.initiatorWindowCursor() } else .{ .windows = try self.windowCursor() };
    }
};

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

pub fn checkFormat(set: *const Definition, format: Format) error{ ModificationsNeedForms, FixedModsWithoutMass }!void {
    const plan = &set.modifications;
    if (plan.isEmpty() or format == .forms or format == .count) return;
    if (!plan.onlyResidueFixed()) return error.ModificationsNeedForms;
    if (set.mass == null) return error.FixedModsWithoutMass;
}

pub fn runReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    set: *const Definition,
    format: Format,
    writer: *std.Io.Writer,
) !Counts {
    try checkFormat(set, format);
    const modified = !set.modifications.onlyResidueFixed();
    if (format == .forms or (format == .count and modified)) return runForms(allocator, reader, set, format, writer);
    var spans = Spans.init(allocator, set, .all);
    defer spans.deinit();

    var counts: Counts = .{};
    var emitter = Emitter{ .format = format, .writer = writer, .counts = &counts, .set = set };

    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try addCounter(&counts.skipped, try spans.skipped());

        if (format == .count) {
            try addCounter(&counts.occurrences, try spans.count());
            continue;
        }

        try emitter.beginRecord(record);
        // Each cursor gets its own row loop, so none pays for another's dispatch.
        var cursor = try spans.cursor();
        switch (cursor) {
            inline else => |*inner| try emitter.writeRecord(record, inner),
        }
    }

    if (format == .count) try writeCount(writer, counts, set, false);
    return counts;
}

fn runForms(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    set: *const Definition,
    format: Format,
    writer: *std.Io.Writer,
) !Counts {
    const plan = &set.modifications;
    if (format == .count and set.mass == null and !plan.capped and plan.formsHaveMass(set.length.min)) return countForms(allocator, reader, set, writer);
    const unbounded = std.math.maxInt(mass.Mass);
    const window = set.mass orelse mass.Window{};
    const bounds = plan.deltaBounds();
    var spans = Spans.initWindow(allocator, set, .all, .{
        .min = window.min -| bounds.up,
        .max = if (window.max == unbounded) unbounded else window.max +| bounds.down,
    });
    defer spans.deinit();
    var placer = mods.Placer.init(allocator, plan);
    defer placer.deinit();
    var counts: Counts = .{};
    var forms = FormWriter{ .writer = writer, .min = window.min, .max = window.max, .write = format == .forms, .set = set };
    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try addCounter(&counts.skipped, try spans.skipped());
        try placer.prepare(record.sequence);
        if (forms.write) try forms.beginRecord(record);
        const protein_starts_after_initiator = spans.options.initiator_start;
        var cursor = try spans.cursor();
        while (cursor.next()) |span| {
            try placer.select(.{
                .start = span.start,
                .end = span.end,
                .protein_n = cleavage.startsProtein(span.start, protein_starts_after_initiator),
                .protein_c = span.end == record.sequence.len,
            });
            const base = spans.peptideMass(span);
            const found = if (forms.write) found: {
                forms.beginSpan(span, base);
                try placer.forEach(&forms);
                break :found forms.rows;
            } else std.math.cast(usize, try placer.countWithin(base, window.min, window.max)) orelse return error.CounterOverflow;
            if (found == 0) continue;
            try addCounter(&counts.occurrences, 1);
            try addCounter(&counts.peptidoforms, found);
            if (placer.candidates.items.len > 0) try addCounter(&counts.modifiable, 1);
            counts.most_forms = @max(counts.most_forms, found);
        }
    }
    if (format == .count) try writeCount(writer, counts, set, true);
    return counts;
}

fn countForms(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    set: *const Definition,
    writer: *std.Io.Writer,
) !Counts {
    var spans = Spans.init(allocator, set, .all);
    defer spans.deinit();
    var counter = mods.Counter.init(allocator, &set.modifications);
    defer counter.deinit();
    var counts: Counts = .{};
    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try counter.prepare(record.sequence);
        var cursor = try spans.cursor();
        const forms = switch (cursor) {
            inline else => |*inner| try countRecordForms(&counter, inner, spans.options.initiator_start, record.sequence.len, &counts),
        };
        try addCounter(&counts.peptidoforms, std.math.cast(usize, forms) orelse return error.CounterOverflow);
    }
    try writeCount(writer, counts, set, true);
    return counts;
}

fn prepareRecord(counts: *Counts, spans: *Spans, record: fasta.Record) !bool {
    try addCounter(&counts.records, 1);
    try addCounter(&counts.residues, record.sequence.len);
    if (record.sequence.len == 0) return false;
    if (spans.definition.rejects(record.sequence)) {
        try addCounter(&counts.rejected, 1);
        return false;
    }
    try spans.prepare(record.sequence);
    try addCounter(&counts.sites, spans.sites().len);
    return true;
}

noinline fn countRecordForms(counter: *mods.Counter, cursor: anytype, after_initiator: bool, len: usize, counts: *Counts) error{CounterOverflow}!u64 {
    var forms: u64 = 0;
    const Step = @TypeOf(cursor.*);
    while (@call(.always_inline, Step.next, .{cursor})) |span| {
        if (counter.holdsUnknown(span.start, span.end)) {
            @branchHint(.unlikely);
            counts.skipped += 1;
            continue;
        }
        const found = try counter.countSpan(.{
            .start = span.start,
            .end = span.end,
            .protein_n = cleavage.startsProtein(span.start, after_initiator),
            .protein_c = span.end == len,
        });
        counts.occurrences += 1;
        forms = std.math.add(u64, forms, found.forms) catch return error.CounterOverflow;
        counts.modifiable += @intFromBool(found.modifiable);
        counts.most_forms = @max(counts.most_forms, std.math.cast(usize, found.forms) orelse std.math.maxInt(usize));
    }
    return forms;
}

const FormWriter = struct {
    writer: *std.Io.Writer,
    min: mass.Mass,
    max: mass.Mass,
    write: bool,
    set: *const Definition,
    wrote_header: bool = false,
    ordinal: output.NumberField = .{},
    identifier: []const u8 = "",
    span: cleavage.Window = undefined,
    base: mass.Mass = 0,
    rows: usize = 0,
    head_buffer: [256]u8 = undefined,
    head_len: usize = 0,

    const header = "record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n";

    fn beginRecord(self: *FormWriter, record: fasta.Record) !void {
        try output.checkField(record.identifier);
        self.ordinal.set(record.number);
        self.identifier = record.identifier;
    }

    fn beginSpan(self: *FormWriter, span: cleavage.Window, base: mass.Mass) void {
        self.span = span;
        self.base = base;
        self.rows = 0;
        self.head_len = 0;
    }

    inline fn writeHead(self: *FormWriter) !void {
        const numbers = [_]usize{ self.span.start, self.span.end, self.span.missed };
        var needed = self.ordinal.len + self.identifier.len + 1;
        for (numbers) |value| needed += output.decimalLength(value) + 1;
        if (needed > self.head_buffer.len) {
            @branchHint(.unlikely);
            try self.writer.writeAll(self.ordinal.slice());
            try self.writer.writeAll(self.identifier);
            try self.writer.writeByte('\t');
            for (numbers) |value| try self.writer.print("{d}\t", .{value});
            return;
        }
        if (self.head_len == 0) {
            var at: usize = 0;
            for ([_][]const u8{ self.ordinal.slice(), self.identifier, "\t" }) |part| {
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

    pub inline fn form(self: *FormWriter, placer: *mods.Placer, depth: usize, delta: mass.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        self.rows += 1;
        if (!self.write) return;
        if (!self.wrote_header) {
            @branchHint(.unlikely);
            try writeTableHead(self.writer, self.set, header);
            self.wrote_header = true;
        }
        try self.writeHead();
        try placer.writeForm(depth, self.writer);
        try self.writer.writeByte('\t');
        try mass.formatDaltons(@intCast(total), self.writer);
        try self.writer.writeByte('\n');
    }
};

pub fn addCounter(target: *usize, amount: usize) error{CounterOverflow}!void {
    target.* = std.math.add(usize, target.*, amount) catch return error.CounterOverflow;
}

const TSV_HEADER = "record\tidentifier\tstart\tend\tmissed\tpeptide\n";

noinline fn writeTableHead(writer: *std.Io.Writer, set: *const Definition, header: []const u8) std.Io.Writer.Error!void {
    try definition.writeLine(set, writer);
    try writer.writeAll(header);
}

const Emitter = struct {
    format: Format,
    writer: *std.Io.Writer,
    counts: *Counts,
    set: *const Definition,
    ordinal: output.NumberField = .{},
    wrote_header: bool = false,

    fn beginRecord(self: *Emitter, record: fasta.Record) !void {
        if (self.format != .tsv) return;
        try output.checkField(record.identifier);
        self.ordinal.set(record.number);
    }

    noinline fn writeRecord(self: *Emitter, record: fasta.Record, cursor: anytype) !void {
        switch (self.format) {
            inline .tsv, .fasta => |format| try self.writeRows(format, record, cursor),
            .count, .forms => unreachable,
        }
    }

    fn writeRows(self: *Emitter, comptime format: Format, record: fasta.Record, cursor: anytype) !void {
        var rows: usize = 0;
        // The cursor's step is inlined into each row loop: a call per row costs more than the step.
        const Step = @TypeOf(cursor.*);
        while (@call(.always_inline, Step.next, .{cursor})) |window| {
            const peptide = record.sequence[window.start..window.end];
            switch (format) {
                .tsv => {
                    if (!self.wrote_header) {
                        @branchHint(.unlikely);
                        try writeTableHead(self.writer, self.set, TSV_HEADER);
                        self.wrote_header = true;
                    }
                    const head = .{ self.ordinal.slice(), record.identifier, "\t" };
                    try output.writeRow(self.writer, 3, head, 3, .{ window.start, window.end, window.missed }, peptide);
                },
                .fasta => try output.writeRow(self.writer, 3, .{ ">", record.identifier, "\n" }, 0, .{}, peptide),
                .count, .forms => comptime unreachable,
            }
            rows += 1;
        }
        try addCounter(&self.counts.occurrences, rows);
    }
};

fn writeCount(writer: *std.Io.Writer, counts: Counts, set: *const Definition, with_forms: bool) !void {
    var buffer: [160]u8 = undefined;
    const line = try std.fmt.bufPrint(&buffer, "records={d}\tresidues={d}\tsites={d}\toccurrences={d}", .{
        counts.records,
        counts.residues,
        counts.sites,
        counts.occurrences,
    });
    try writer.writeAll(line);
    if (set.mass != null or with_forms) try writer.print("\tskipped={d}", .{counts.skipped});
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (with_forms) try writer.print("\tpeptidoforms={d}\tmodifiable={d}\tmost_forms={d}", .{ counts.peptidoforms, counts.modifiable, counts.most_forms });
    try writer.writeAll("\n");
}
