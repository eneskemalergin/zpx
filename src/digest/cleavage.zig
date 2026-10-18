//! Finds cleavage sites, and enumerates and counts a protein's spans under a digest's limits.

const std = @import("std");

const residue = @import("residue");
const rules = @import("rules");

const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);
const K_SET = residue.Set.init("K");
const KR_SET = residue.Set.init("KR");

pub const Error = error{
    InvalidLength,
    InvalidMass,
    InputTooLarge,
    CounterOverflow,
};

/// Hot per-protein kernels are compiled out of line and start on a cache-line boundary,
/// so their code and its placement do not change when the code around their callers does.
const kernel_alignment = 64;

/// Writes sorted internal cleavage sites for normalized uppercase `sequence`.
///
/// The caller supplies `out.len >= sequence.len`; capacity is not checked here.
/// A no-cleavage rule needs no output capacity.
/// Every site is a bond strictly inside the protein: `0 < site < sequence.len`.
/// Prepares the rule on every call; a caller scanning many proteins keeps a `SiteFinder`.
pub fn findSites(rule: rules.Rule, sequence: []const u8, out: []usize) usize {
    const finder = SiteFinder.init(rule);
    return finder.find(sequence, out);
}

/// A rule prepared once for finding the sites of many proteins: how to scan is chosen here, and
/// a context rule's chunked evaluation or anchor residues are built here, not per protein.
pub const SiteFinder = struct {
    rule: rules.Rule,
    plan: Plan,

    /// How `find` scans. Residue rules: one SIMD comparison for cutting after K or after K and R,
    /// chunked comparisons with a few letters per set, or the per-bond scan. Context rules:
    /// chunked evaluation, a search from anchor residues, the one-residue-and-pairs form many
    /// trypsin variants take, or the per-bond evaluation.
    pub const Plan = union(enum) {
        none,
        after_k,
        after_kr,
        residue_sets: struct { cut: ResidueList, restrict: ResidueList },
        residue,
        context_vector: VectorContext,
        context_anchored: ContextAnchor,
        context_pairs,
        context,
    };

    pub fn init(rule: rules.Rule) SiteFinder {
        return .{ .rule = rule, .plan = switch (rule) {
            .no_cleavage => .none,
            .residue => |residue_rule| residuePlan(residue_rule),
            .context => |context_rule| contextPlan(context_rule),
        } };
    }

    fn residuePlan(rule: rules.ResidueRule) Plan {
        if (rule.direction == .after and rule.restrict.isEmpty()) {
            if (rule.cut.eql(K_SET)) return .after_k;
            if (rule.cut.eql(KR_SET)) return .after_kr;
        }
        const cut = ResidueList.of(rule.cut) orelse return .residue;
        const restrict = ResidueList.of(rule.restrict) orelse return .residue;
        return .{ .residue_sets = .{ .cut = cut, .restrict = restrict } };
    }

    fn contextPlan(rule: rules.ContextRule) Plan {
        const vector = VectorContext.of(rule);
        const anchor = ContextAnchor.of(rule);
        if (vector != null and (anchor == null or vector.?.cost() < anchor.?.cost(rule))) return .{ .context_vector = vector.? };
        if (anchor) |found| return .{ .context_anchored = found };
        return if (singleAndPairs(rule)) .context_pairs else .context;
    }

    /// Writes the sites of `sequence` as `findSites` does.
    pub fn find(self: *const SiteFinder, sequence: []const u8, out: []usize) usize {
        if (self.plan == .none) return 0;
        return @call(.never_inline, findPlanned, .{ self, sequence, out });
    }

    fn findPlanned(self: *const SiteFinder, sequence: []const u8, out: []usize) align(kernel_alignment) usize {
        return switch (self.plan) {
            .none => 0,
            .after_k => findSitesAfterLetters("K", sequence, out),
            .after_kr => findSitesAfterLetters("KR", sequence, out),
            .residue_sets => |sets| findSitesSimdSets(self.rule.residue, sets.cut, sets.restrict, sequence, out),
            .residue => findSitesResidueGeneric(self.rule.residue, sequence, out, 0, 0),
            .context_vector => |*vector| findSitesVectorContext(self.rule.context, vector, sequence, out),
            .context_anchored => |anchor| findSitesAnchoredContext(self.rule.context, anchor, sequence, out),
            .context_pairs => findSitesSingleAndPairContext(self.rule.context, sequence, out),
            .context => findSitesGenericContext(self.rule.context, sequence, out, 1, 0),
        };
    }

    /// The boundaries of `sequence`: 0, its sites in increasing order, then its length (both
    /// ends for an empty protein). They live in `buffer`, which grows to the longest protein, until
    /// the next call with it.
    pub fn boundaries(self: *const SiteFinder, allocator: std.mem.Allocator, buffer: *std.ArrayList(usize), sequence: []const u8) error{ OutOfMemory, InputTooLarge }![]const usize {
        // Room for the two ends and up to `len - 1` sites.
        try buffer.resize(allocator, @max(std.math.add(usize, sequence.len, 1) catch return error.InputTooLarge, 2));
        const slots = buffer.items;
        const count = if (sequence.len == 0) 0 else self.find(sequence, slots[1..]);
        slots[0] = 0;
        slots[count + 1] = sequence.len;
        return slots[0 .. count + 2];
    }
};

// --- Peptide windows ---

pub const Window = struct {
    start: usize,
    end: usize,
    missed: usize,
};

/// Refuses length bounds that admit no span: a minimum of 0, or one above the maximum.
pub fn checkLengths(min_len: usize, max_len: usize) error{InvalidLength}!void {
    if (min_len == 0 or min_len > max_len) return error.InvalidLength;
}

/// The widest window, in segments: `missed + 1`, at most `segment_count`; `maxInt` takes them all.
fn maxWidth(missed: usize, segment_count: usize) usize {
    if (missed == std.math.maxInt(usize)) return segment_count;
    return @min(std.math.add(usize, missed, 1) catch segment_count, segment_count);
}

/// Reports whether the initiator start adds spans the boundaries do not already give: bond 1 is
/// not a site, and the protein has a second residue.
fn initiatorAdds(initiator_start: bool, sequence_len: usize, first_site: ?usize) bool {
    return initiator_start and sequence_len >= 2 and first_site != 1;
}

/// Iterates over accepted missed-cleavage windows without allocating.
pub const WindowCursor = WindowCursorOf(false);

/// `WindowCursor` with the initiator start: segment 0's windows are given again from bond 1,
/// after those from 0, with the same ends and missed counts and one residue shorter. A separate
/// type keeps that step out of the loops that run without it.
pub const InitiatorWindowCursor = WindowCursorOf(true);

fn WindowCursorOf(comptime with_initiator: bool) type {
    return struct {
        const Self = @This();

        sites: []const usize,
        sequence_len: usize,
        segment_count: usize,
        max_width: usize,
        min_len: usize,
        max_len: usize,
        segment: usize = 0,
        width: usize = 1,
        first_end: usize = 1,
        /// The start of segment 0's windows: 0, then 1 on the initiator start's pass.
        first_start: if (with_initiator) usize else void = if (with_initiator) 0 else {},
        /// Whether the initiator start adds windows: bond 1 is not already a site.
        initiator: if (with_initiator) bool else void = if (with_initiator) false else {},

        /// Borrows `sites` for the cursor's lifetime.
        ///
        /// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
        /// Site order and bounds are not validated.
        pub fn init(
            sites: []const usize,
            sequence_len: usize,
            missed: usize,
            min_len: usize,
            max_len: usize,
        ) Error!Self {
            try checkLengths(min_len, max_len);
            const segment_count = std.math.add(usize, sites.len, 1) catch
                return error.InputTooLarge;
            const max_width = maxWidth(missed, segment_count);
            var self = Self{
                .sites = sites,
                .sequence_len = sequence_len,
                .segment_count = segment_count,
                .max_width = max_width,
                .min_len = min_len,
                .max_len = max_len,
                .segment = if (sequence_len < min_len) segment_count else 0,
            };
            if (with_initiator) self.initiator = initiatorAdds(true, sequence_len, if (sites.len > 0) sites[0] else null);
            return self;
        }

        /// Returns the next accepted window, or `null` when the segments are exhausted.
        pub fn next(self: *Self) ?Window {
            while (self.segment < self.segment_count) {
                const width_limit = @min(self.max_width, self.segment_count - self.segment);
                if (self.width > width_limit) {
                    self.nextSegment();
                    continue;
                }

                const segment = self.segment;
                const first_start = if (with_initiator) self.first_start else 0;
                const start = if (segment == 0) first_start else self.sites[segment - 1];
                if (self.width == 1) {
                    if (self.sequence_len - start < self.min_len) {
                        self.segment = self.segment_count;
                        return null;
                    }
                    self.first_end = @max(self.first_end, segment + 1);
                    const end_limit = segment + width_limit;
                    while (self.first_end < end_limit and
                        segmentEnd(self.sites, self.sequence_len, self.first_end) - start < self.min_len)
                    {
                        self.first_end += 1;
                    }
                    self.width = self.first_end - segment;
                }
                const width = self.width;
                const end = segmentEnd(self.sites, self.sequence_len, segment + width);
                const length = end - start;
                if (width == width_limit or length >= self.max_len) {
                    self.nextSegment();
                } else {
                    self.width += 1;
                }
                if (length < self.min_len or length > self.max_len) continue;

                return .{ .start = start, .end = end, .missed = width - 1 };
            }
            return null;
        }

        inline fn nextSegment(self: *Self) void {
            if (with_initiator and self.initiator and self.first_start == 0) {
                self.first_start = 1;
            } else {
                self.segment += 1;
            }
            self.width = 1;
        }
    };
}

/// Counts accepted windows in linear time over the cleavage sites.
///
/// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
/// Site order and bounds are not validated.
pub noinline fn countAcceptedWindows(
    sites: []const usize,
    sequence_len: usize,
    missed: usize,
    min_len: usize,
    max_len: usize,
) align(kernel_alignment) Error!usize {
    try checkLengths(min_len, max_len);
    if (sequence_len < min_len) return 0;
    const segment_count = std.math.add(usize, sites.len, 1) catch
        return error.InputTooLarge;
    const max_width = maxWidth(missed, segment_count);

    var count: usize = 0;
    var segment: usize = 0;
    var first_end: usize = 1;
    var last_end: usize = 1;
    while (segment < segment_count) : (segment += 1) {
        const start = if (segment == 0) 0 else sites[segment - 1];
        if (sequence_len - start < min_len) break;
        const end_limit = segment + @min(max_width, segment_count - segment);

        // Both length thresholds move forward as the start advances.
        first_end = @max(first_end, segment + 1);
        while (first_end <= end_limit and
            segmentEnd(sites, sequence_len, first_end) - start < min_len)
        {
            first_end += 1;
        }
        if (first_end > end_limit or segmentEnd(sites, sequence_len, first_end) - start > max_len) continue;

        last_end = @max(last_end, first_end);
        while (last_end < end_limit and
            segmentEnd(sites, sequence_len, last_end + 1) - start <= max_len)
        {
            last_end += 1;
        }
        count = std.math.add(usize, count, last_end - first_end + 1) catch return error.CounterOverflow;
    }
    return count;
}

/// The widest windows `countBoundaryWindows` counts width by width; larger missed limits use `countAcceptedWindows`.
const max_counted_widths = 8;

/// Counts accepted windows from a protein's boundaries: 0, then its sites in increasing order,
/// then its length. Gives the same count as `WindowCursor` over the sites alone.
pub fn countBoundaryWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool) Error!usize {
    try checkLengths(min_len, max_len);
    std.debug.assert(boundaries.len >= 2);
    const segments = boundaries.len - 1;
    var count = if (missed >= max_counted_widths)
        try countAcceptedWindows(boundaries[1..segments], boundaries[segments], missed, min_len, max_len)
    else
        countWindowsByWidth(boundaries, missed + 1, min_len, max_len);
    if (initiatorAdds(initiator_start, boundaries[segments], boundaries[1])) {
        // From bond 1, the ends of segment 0's windows, each one residue shorter.
        for (boundaries[1 .. 1 + @min(missed +| 1, segments)]) |end| {
            count += @intFromBool(end - 1 -% min_len <= max_len - min_len);
        }
    }
    return count;
}

/// One pass per window width: a window of `width` segments starting at boundary `s`
/// spans `boundaries[s + width] - boundaries[s]` residues. No branches in the inner loop.
noinline fn countWindowsByWidth(boundaries: []const usize, widths: usize, min_len: usize, max_len: usize) align(kernel_alignment) usize {
    const segments = boundaries.len - 1;
    // `len - min_len <= spread` holds exactly when `min_len <= len <= max_len`, by unsigned wraparound.
    const spread = max_len - min_len;
    var count: usize = 0;
    var width: usize = 1;
    while (width <= @min(widths, segments)) : (width += 1) {
        const starts = boundaries[0 .. segments + 1 - width];
        for (starts, boundaries[width..][0..starts.len]) |start, end| {
            count += @intFromBool(end - start -% min_len <= spread);
        }
    }
    return count;
}

fn segmentEnd(sites: []const usize, sequence_len: usize, segment: usize) usize {
    return if (segment > sites.len) sequence_len else sites[segment - 1];
}

// --- Spans by specificity ---

/// How a span's ends must relate to the cleavage boundaries.
pub const Specificity = enum {
    /// Both ends at boundaries.
    full,
    /// At least one end at a boundary.
    semi,
    /// No condition on the ends; the missed-cleavage limit does not apply.
    none,
};

/// Selects the spans of one protein. Length bounds are inclusive.
pub const SpanOptions = struct {
    specificity: Specificity,
    missed: usize,
    min_len: usize,
    max_len: usize,
    /// Adds bond 1 as a start boundary only: it is not a site, ends no span, and is never a missed cleavage.
    initiator_start: bool = false,
    /// Keeps only spans whose residue masses sum into a range; null keeps every mass.
    /// `SpanCursor` and `countSpans` take options without it; the mass cursors and counts take them with.
    mass: ?MassBounds = null,
};

/// Reports whether the initiator-methionine variant adds a start boundary to `sequence`.
pub fn initiatorStart(enabled: bool, sequence: []const u8) bool {
    return enabled and sequence.len >= 2 and sequence[0] == 'M';
}

/// Whether a span starting at `start` starts the protein: at its first residue, or after the
/// initiator methionine when `initiator_start` holds.
pub fn startsProtein(start: usize, initiator_start: bool) bool {
    return start == 0 or (initiator_start and start == 1);
}

/// Iterates the spans of one protein by increasing start, then increasing end, without allocating.
/// Takes options without mass bounds.
pub const SpanCursor = struct {
    sites: []const usize,
    sequence_len: usize,
    options: SpanOptions,
    start: usize = 0,
    sites_at_or_before_start: usize = 0,
    end: usize = 0,
    end_limit: usize = 0,
    // Index of the next candidate end site; one past `sites.len` once the protein end is used.
    next_site: usize = 0,
    // Index of the first site at or after the current start's first allowed end.
    first_site: usize = 0,
    every_end: bool = false,
    active: bool = false,

    /// Borrows `sites` for the cursor's lifetime.
    ///
    /// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
    /// Site order and bounds are not validated.
    pub fn init(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!SpanCursor {
        try checkLengths(options.min_len, options.max_len);
        if (options.mass != null) return error.InvalidMass;
        return .{ .sites = sites, .sequence_len = sequence_len, .options = options };
    }

    /// Returns the next span, or `null` when the protein has no more.
    pub fn next(self: *SpanCursor) ?Window {
        while (true) {
            if (!self.active and !self.beginStart()) return null;
            if (self.every_end) {
                if (self.end > self.end_limit) {
                    self.nextStart();
                    continue;
                }
                const end = self.end;
                self.end += 1;
                while (self.next_site < self.sites.len and self.sites[self.next_site] < end) self.next_site += 1;
                return .{ .start = self.start, .end = end, .missed = self.next_site - self.sites_at_or_before_start };
            }
            if (self.next_site > self.sites.len) {
                self.nextStart();
                continue;
            }
            const end = if (self.next_site < self.sites.len) self.sites[self.next_site] else self.sequence_len;
            if (end > self.end_limit) {
                self.nextStart();
                continue;
            }
            const missed = self.next_site - self.sites_at_or_before_start;
            self.next_site += 1;
            return .{ .start = self.start, .end = end, .missed = missed };
        }
    }

    fn nextStart(self: *SpanCursor) void {
        self.active = false;
        self.start += 1;
    }

    fn beginStart(self: *SpanCursor) bool {
        while (self.start < self.sequence_len and self.sequence_len - self.start >= self.options.min_len) : (self.start += 1) {
            while (self.sites_at_or_before_start < self.sites.len and
                self.sites[self.sites_at_or_before_start] <= self.start)
            {
                self.sites_at_or_before_start += 1;
            }
            const range = spanEnds(self.sites, self.sequence_len, self.options, self.start, self.sites_at_or_before_start) orelse continue;
            self.end = range.first;
            self.end_limit = range.last;
            self.every_end = range.every_end;
            // `range.first` only grows with the start, so the search resumes where the last one ended.
            self.first_site = @max(self.first_site, self.sites_at_or_before_start);
            while (self.first_site < self.sites.len and self.sites[self.first_site] < range.first) self.first_site += 1;
            self.next_site = self.first_site;
            self.active = true;
            return true;
        }
        return false;
    }
};

/// Counts the spans `SpanCursor` would return, without building them. Takes options without
/// mass bounds; `countMassSpans` takes them with.
///
/// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
pub fn countSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!usize {
    try checkLengths(options.min_len, options.max_len);
    if (options.mass != null) return error.InvalidMass;
    if (options.specificity == .none) return countEverySpan(sequence_len, options.min_len, options.max_len);
    return countBoundedSpans(sites, sequence_len, options);
}

/// Full and semi spans, one start at a time. It checks the length bounds itself as well, which
/// keeps its compiled loop the same however `countSpans` dispatches to it.
noinline fn countBoundedSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) align(kernel_alignment) Error!usize {
    try checkLengths(options.min_len, options.max_len);
    var count: usize = 0;
    var at_or_before: usize = 0;
    // Both end bounds only grow with the start, so the sites inside them are tracked by two
    // forward-moving indexes: the first site at or after `range.first`, and the first past `range.last`.
    var first_site: usize = 0;
    var past_last: usize = 0;
    var start: usize = 0;
    while (start < sequence_len and sequence_len - start >= options.min_len) : (start += 1) {
        while (at_or_before < sites.len and sites[at_or_before] <= start) at_or_before += 1;
        const range = spanEnds(sites, sequence_len, options, start, at_or_before) orelse continue;
        const ends = if (range.every_end)
            range.last - range.first + 1
        else blk: {
            while (first_site < sites.len and sites[first_site] < range.first) first_site += 1;
            past_last = @max(past_last, first_site);
            while (past_last < sites.len and sites[past_last] <= range.last) past_last += 1;
            const protein_end: usize = if (range.last == sequence_len) 1 else 0;
            break :blk past_last - first_site + protein_end;
        };
        count = std.math.add(usize, count, ends) catch return error.CounterOverflow;
    }
    return count;
}

/// Non-specific spans: every span of length `min_len` to `max_len`, with `sequence_len - len + 1` spans of each length.
fn countEverySpan(sequence_len: usize, min_len: usize, max_len: usize) Error!usize {
    const longest = @min(max_len, sequence_len);
    if (min_len > longest) return 0;
    const lengths: u128 = longest - min_len + 1;
    // Lengths min_len..longest give sequence_len + 1 - len spans each: an arithmetic series.
    const first: u128 = sequence_len + 1 - min_len;
    const last: u128 = sequence_len + 1 - longest;
    return std.math.cast(usize, lengths * (first + last) / 2) orelse error.CounterOverflow;
}

const EndRange = struct {
    first: usize,
    last: usize,
    every_end: bool,
};

// Inclusive end bounds for spans starting at `start`, or null when none qualify.
// `every_end` means any position may end the span; otherwise only sites and the protein end may.
fn spanEnds(
    sites: []const usize,
    sequence_len: usize,
    options: SpanOptions,
    start: usize,
    sites_at_or_before_start: usize,
) ?EndRange {
    const at_site = sites_at_or_before_start > 0 and sites[sites_at_or_before_start - 1] == start;
    const bounded = start == 0 or at_site or (options.initiator_start and start == 1);
    const every_end = switch (options.specificity) {
        .none => true,
        .semi => bounded,
        .full => if (bounded) false else return null,
    };
    var last = sequence_len;
    if (options.specificity != .none) {
        // The (missed + 1)-th site after `start` is the farthest end with at most `missed` internal sites.
        const limit_index = std.math.add(usize, sites_at_or_before_start, options.missed) catch sites.len;
        if (limit_index < sites.len) last = sites[limit_index];
    }
    last = @min(last, start +| options.max_len);
    const first = start +| options.min_len;
    if (first > last) return null;
    return .{ .first = first, .last = last, .every_end = every_end };
}

// --- Spans within mass bounds ---

/// An inclusive range of residue masses, the sum over a span's residues, in any fixed unit.
pub const MassBounds = struct {
    /// Prefix sums of the protein's residue masses, `sequence_len + 1` entries and no overflow:
    /// a span from `start` to `end` has mass `running[end] - running[start]`.
    running: []const u64,
    /// Positions of the residues without a mass, increasing. No span contains one; they add 0
    /// to `running`.
    unknown: []const usize,
    min: u64,
    max: u64,
};

fn checkMassOptions(boundaries: []const usize, options: SpanOptions) Error!MassBounds {
    try checkLengths(options.min_len, options.max_len);
    std.debug.assert(boundaries.len >= 2);
    const bounds = options.mass orelse return error.InvalidMass;
    if (bounds.min > bounds.max or bounds.running.len != boundaries[boundaries.len - 1] +| 1) return error.InvalidMass;
    return bounds;
}

// The first index in `[from, end)` where `context.holds` is false, or `end`. `holds` is true up
// to some index and false from there on. Probes double in distance from `from`, so a short move
// costs one or two probes and a long one a logarithm.
inline fn gallop(from: usize, end: usize, context: anytype) usize {
    // Most bounds move by none or one: those cost one or two probes before any doubling.
    if (from >= end or !context.holds(from)) return from;
    if (from + 1 >= end or !context.holds(from + 1)) return from + 1;
    var low = from + 2;
    var step: usize = 1;
    while (low < end) {
        const probe = low + @min(step, end - low) - 1;
        if (!context.holds(probe)) {
            var high = probe;
            while (low < high) {
                const middle = low + (high - low) / 2;
                if (context.holds(middle)) low = middle + 1 else high = middle;
            }
            return low;
        }
        low = probe + 1;
        step <<|= 1;
    }
    return end;
}

// Positions whose prefix sum is below a value.
const RunningBelow = struct {
    running: []const u64,
    value: u64,
    inline fn holds(self: RunningBelow, index: usize) bool {
        return self.running[index] < self.value;
    }
};

// Positions whose prefix sum is at most a value.
const RunningAtMost = struct {
    running: []const u64,
    value: u64,
    inline fn holds(self: RunningAtMost, index: usize) bool {
        return self.running[index] <= self.value;
    }
};

// End boundaries too close to `start`, by length or by mass.
const BoundaryShort = struct {
    boundaries: []const usize,
    running: []const u64,
    start: usize,
    min_len: usize,
    reach: u64,
    inline fn holds(self: BoundaryShort, index: usize) bool {
        const end = self.boundaries[index];
        return end - self.start < self.min_len or self.running[end] < self.reach;
    }
};

// End boundaries within the length, the mass, and the residues with masses.
const BoundaryWithin = struct {
    boundaries: []const usize,
    running: []const u64,
    start: usize,
    max_len: usize,
    limit: u64,
    known_end: usize,
    inline fn holds(self: BoundaryWithin, index: usize) bool {
        const end = self.boundaries[index];
        return end - self.start <= self.max_len and self.running[end] <= self.limit and end <= self.known_end;
    }
};

/// The spans of one protein within mass bounds, one start at a time, skipping starts without any.
///
/// For a fixed start, mass grows with the end, so the allowed ends form one range: of positions
/// for a start that may end anywhere, of boundary indexes for one that ends at boundaries. Each
/// bound only grows with the start and resumes where it stopped. A start without spans jumps to
/// the first later start that may have one: the first end reaching the minimum mass also bounds
/// every later start's ends from below, so a start for which that end is too long, too heavy, or
/// holds a residue without a mass can have no spans, nor can any start before the one where it fits.
const MassScan = struct {
    /// 0, the sites in increasing order, then the protein's length.
    boundaries: []const usize,
    bounds: MassBounds,
    min_len: usize,
    max_len: usize,
    missed: usize,
    specificity: Specificity,
    /// Bond 1 starts spans as a boundary does.
    initiator: bool,
    start: usize = 0,
    /// `boundaries[segment] <= start < boundaries[segment + 1]`.
    segment: usize = 0,
    /// The first residue without a mass at or after the start.
    unknown_index: usize = 0,
    // Lower bounds on the current start's first and last allowed end, over positions and over
    // boundary indexes.
    first: usize = 0,
    last: usize = 0,
    first_boundary: usize = 0,
    last_boundary: usize = 0,

    const Range = struct {
        /// Positions, or boundary indexes when `at_boundaries`.
        first: usize,
        last: usize,
        at_boundaries: bool,
        /// The start's segment: the sites at or before the start.
        segment: usize,
    };

    fn init(boundaries: []const usize, options: SpanOptions, bounds: MassBounds) MassScan {
        const segments = boundaries.len - 1;
        return .{
            .boundaries = boundaries,
            .bounds = bounds,
            .min_len = options.min_len,
            .max_len = options.max_len,
            .missed = options.missed,
            .specificity = options.specificity,
            .initiator = initiatorAdds(options.initiator_start, boundaries[segments], boundaries[1]),
        };
    }

    // The ends of the current start or, when it has none, of the next start that has any.
    // Non-specific spans need the start's segment only for their missed counts, which a count
    // never reads; `with_segment` false leaves it unset for them.
    inline fn nextFor(self: *MassScan, comptime specificity: Specificity, comptime with_segment: bool) ?Range {
        const boundaries = self.boundaries;
        const running = self.bounds.running;
        const unknown = self.bounds.unknown;
        const segments = boundaries.len - 1;
        const sequence_len = boundaries[segments];
        while (self.start < sequence_len and sequence_len - self.start >= self.min_len) {
            const start = self.start;
            if (specificity != .none or with_segment) {
                while (boundaries[self.segment + 1] <= start) self.segment += 1;
            }
            while (self.unknown_index < unknown.len and unknown[self.unknown_index] < start) self.unknown_index += 1;
            const known_end = if (self.unknown_index < unknown.len) unknown[self.unknown_index] else sequence_len;
            if (known_end - start < self.min_len) {
                // Every start up to the residue without a mass is too close to it.
                self.start = known_end + 1;
                continue;
            }
            const segment = self.segment;
            const at_boundary = boundaries[segment] == start or (self.initiator and start == 1);
            // The next start at a boundary. A start between boundaries ends only at boundaries; no
            // jump from it passes the next start that may end anywhere.
            const next_boundary = boundaries[segment + 1];
            const any_end = switch (specificity) {
                .none => true,
                .semi => at_boundary,
                .full => false,
            };
            if (specificity == .full and !at_boundary) {
                self.start = next_boundary;
                continue;
            }
            const base = running[start];
            const reach = base +| self.bounds.min;
            const limit = base +| self.bounds.max;
            if (any_end) {
                var high = @min(start +| self.max_len, known_end);
                // The (missed + 1)-th site after the start is the farthest end it may have.
                if (specificity == .semi) high = @min(high, boundaries[@min(segment +| self.missed +| 1, segments)]);
                const low = start + self.min_len;
                if (low > high) {
                    self.start += 1;
                    continue;
                }
                if (running[low] >= reach and running[high] <= limit) {
                    // The whole length range is within the masses: two loads, no search.
                    self.first = low;
                    self.last = high;
                    return .{ .first = low, .last = high, .at_boundaries = false, .segment = segment };
                }
                self.first = gallop(@max(self.first, low), high + 1, RunningBelow{ .running = running, .value = reach });
                if (self.first > high) {
                    // The minimum is out of reach; when only the residue without a mass stops it,
                    // it stays out of reach for every start before that residue.
                    self.start = if (high == known_end) known_end + 1 else start + 1;
                    continue;
                }
                const first = self.first;
                if (running[first] > limit) {
                    // Too heavy: no start before the first whose span to `first` is light enough has spans.
                    self.start = @max(start + 1, gallop(start + 1, first, RunningBelow{ .running = running, .value = running[first] -| self.bounds.max }));
                    continue;
                }
                self.last = gallop(@max(self.last, first), high + 1, RunningAtMost{ .running = running, .value = limit }) - 1;
                return .{ .first = first, .last = self.last, .at_boundaries = false, .segment = segment };
            }
            const high = @min(segment +| self.missed +| 1, segments);
            const nearest = boundaries[segment + 1];
            const farthest = boundaries[high];
            if (nearest - start >= self.min_len and running[nearest] >= reach and
                farthest - start <= self.max_len and running[farthest] <= limit and farthest <= known_end)
            {
                // Every end boundary within the missed-cleavage limit fits.
                self.first_boundary = segment + 1;
                self.last_boundary = high;
                return .{ .first = segment + 1, .last = high, .at_boundaries = true, .segment = segment };
            }
            self.first_boundary = gallop(@max(self.first_boundary, segment + 1), high + 1, BoundaryShort{
                .boundaries = boundaries,
                .running = running,
                .start = start,
                .min_len = self.min_len,
                .reach = reach,
            });
            if (self.first_boundary > high) {
                // No end within the missed-cleavage limit reaches the minimum, for this start or a later one before the next boundary.
                self.start = next_boundary;
                continue;
            }
            const first = self.first_boundary;
            const end = boundaries[first];
            if (end - start > self.max_len or running[end] > limit or end > known_end) {
                var target = start + 1;
                if (end - start > self.max_len) target = @max(target, end - self.max_len);
                if (end > known_end) target = @max(target, known_end + 1);
                if (running[end] > limit) target = @max(target, gallop(start + 1, end, RunningBelow{ .running = running, .value = running[end] -| self.bounds.max }));
                self.start = @min(target, next_boundary);
                continue;
            }
            self.last_boundary = gallop(@max(self.last_boundary, first), high + 1, BoundaryWithin{
                .boundaries = boundaries,
                .running = running,
                .start = start,
                .max_len = self.max_len,
                .limit = limit,
                .known_end = known_end,
            }) - 1;
            return .{ .first = first, .last = self.last_boundary, .at_boundaries = true, .segment = segment };
        }
        return null;
    }
};

/// Iterates the spans within mass bounds of one protein, for every specificity, by increasing
/// start, then increasing end, without allocating. For full spans `MassWindowCursor` gives the
/// same spans with less work per start.
pub const MassSpanCursor = struct {
    scan: MassScan,
    range: MassScan.Range = undefined,
    end: usize = 1,
    // Position ends: the first boundary index at or after the end, which counts the sites before it.
    next_boundary: usize = 0,
    active: bool = false,

    /// Borrows `boundaries` (0, the sites in increasing order, then the length) and the mass
    /// bounds for the cursor's lifetime.
    pub fn init(boundaries: []const usize, options: SpanOptions) Error!MassSpanCursor {
        const bounds = try checkMassOptions(boundaries, options);
        return .{ .scan = MassScan.init(boundaries, options, bounds) };
    }

    /// Returns the next span, or `null` when the protein has no more.
    pub fn next(self: *MassSpanCursor) ?Window {
        if (!self.active or self.end > self.range.last) {
            if (self.active) self.scan.start += 1;
            self.range = switch (self.scan.specificity) {
                inline else => |specificity| self.scan.nextFor(specificity, true),
            } orelse {
                self.active = false;
                return null;
            };
            self.active = true;
            self.end = self.range.first;
            self.next_boundary = self.range.segment + 1;
        }
        const index = self.end;
        self.end += 1;
        const start = self.scan.start;
        if (self.range.at_boundaries) {
            return .{ .start = start, .end = self.scan.boundaries[index], .missed = index - self.range.segment - 1 };
        }
        while (self.scan.boundaries[self.next_boundary] < index) self.next_boundary += 1;
        return .{ .start = start, .end = index, .missed = self.next_boundary - self.range.segment - 1 };
    }
};

/// One end's starts within mass bounds: positions `first` to `last`.
pub const MassStarts = struct {
    end: usize,
    first: usize,
    last: usize,
};

/// The non-specific spans of `MassSpanCursor`, end by end instead of start by start: for each
/// end, the starts whose span has a length within the limits, no residue without a mass, and a
/// mass within the bounds. Masses only grow with the end, so the two edges of each end's starts
/// only move forward: no search, and constant work per end.
pub const MassEndCursor = struct {
    running: []const u64,
    unknown: []const usize,
    min_len: usize,
    max_len: usize,
    min: u64,
    max: u64,
    sequence_len: usize,
    end: usize,
    /// The first start whose span to `end` is at most `max`, and the first whose span is below
    /// `min`.
    light: usize = 0,
    short: usize = 0,
    /// The first unknown residue not yet passed, and the first start after the last passed.
    unknown_index: usize = 0,
    after_unknown: usize = 0,

    /// Borrows `boundaries` (0, the sites, then the length) and the mass bounds for the cursor's
    /// lifetime. Only the length and the masses matter: non-specific spans have no cleavage
    /// condition.
    pub fn init(boundaries: []const usize, options: SpanOptions) Error!MassEndCursor {
        const bounds = try checkMassOptions(boundaries, options);
        return .{
            .running = bounds.running,
            .unknown = bounds.unknown,
            .min_len = options.min_len,
            .max_len = options.max_len,
            .min = bounds.min,
            .max = bounds.max,
            .sequence_len = boundaries[boundaries.len - 1],
            .end = options.min_len,
        };
    }

    pub fn next(self: *MassEndCursor) ?MassStarts {
        const running = self.running;
        while (self.end <= self.sequence_len) {
            const end = self.end;
            self.end += 1;
            // A span ending here holds residue `end - 1`; one without a mass blocks every start
            // at or before it.
            while (self.unknown_index < self.unknown.len and self.unknown[self.unknown_index] < end) : (self.unknown_index += 1) {
                self.after_unknown = self.unknown[self.unknown_index] + 1;
            }
            const top = running[end];
            while (self.light < end and running[self.light] < top -| self.max) self.light += 1;
            if (top < self.min) continue;
            while (self.short < end and running[self.short] <= top - self.min) self.short += 1;
            const first = @max(self.light, end -| self.max_len, self.after_unknown);
            if (self.short == 0) continue;
            const last = @min(self.short - 1, end - self.min_len);
            if (first > last) continue;
            return .{ .end = end, .first = first, .last = last };
        }
        return null;
    }
};

/// Semi-specific spans that share one end at a site or protein end: the spans from `anchor` to
/// ends `first` to `last` when `by_start`, else those from starts `first` to `last` to `anchor`.
pub const MassSpanRun = struct {
    anchor: usize,
    by_start: bool,
    first: usize,
    last: usize,
};

/// The semi-specific spans of `MassSpanCursor`, from the sites instead of from every start: the
/// spans starting at a protein start or site, each start's ends as one range, then the spans
/// ending at a site or protein end from a start between sites, each end's starts in ranges
/// between sites. Work follows the sites and the spans, not the residues.
pub const MassSiteCursor = struct {
    boundaries: []const usize,
    running: []const u64,
    unknown: []const usize,
    min_len: usize,
    max_len: usize,
    missed: usize,
    min: u64,
    max: u64,
    initiator: bool,
    /// Starts phase: the next start boundary, and whether bond 1 comes before it.
    start_index: usize = 0,
    initiator_next: bool = false,
    /// The first unknown residue at or after the current start.
    start_unknown: usize = 0,
    /// Ends phase: the next end boundary; the current end, its starts, and the segment the next
    /// range of them lies in.
    end_index: usize = 1,
    end: usize = 0,
    starts_low: usize = 0,
    starts_high: usize = 0,
    segment: usize = 0,
    in_end: bool = false,
    /// The first unknown residue at or after the current end.
    end_unknown: usize = 0,

    /// Borrows `boundaries` (0, the sites in increasing order, then the length) and the mass
    /// bounds for the cursor's lifetime.
    pub fn init(boundaries: []const usize, options: SpanOptions) Error!MassSiteCursor {
        const bounds = try checkMassOptions(boundaries, options);
        const segments = boundaries.len - 1;
        return .{
            .boundaries = boundaries,
            .running = bounds.running,
            .unknown = bounds.unknown,
            .min_len = options.min_len,
            .max_len = options.max_len,
            .missed = options.missed,
            .min = bounds.min,
            .max = bounds.max,
            .initiator = initiatorAdds(options.initiator_start, boundaries[segments], boundaries[1]),
        };
    }

    pub fn next(self: *MassSiteCursor) ?MassSpanRun {
        const boundaries = self.boundaries;
        const segments = boundaries.len - 1;
        const running = self.running;
        // Spans from a protein start or site (bond 1 too with the initiator): ends anywhere.
        while (self.start_index < segments) {
            const segment = self.start_index;
            const start = if (self.initiator_next) 1 else boundaries[segment];
            if (segment == 0 and self.initiator and !self.initiator_next) {
                self.initiator_next = true;
            } else {
                self.initiator_next = false;
                self.start_index += 1;
            }
            while (self.start_unknown < self.unknown.len and self.unknown[self.start_unknown] < start) self.start_unknown += 1;
            const known_end = if (self.start_unknown < self.unknown.len) self.unknown[self.start_unknown] else boundaries[segments];
            const low = start + self.min_len;
            // Ends past the (missed + 1)-th site after the start would hold too many.
            const high = @min(start +| self.max_len, known_end, boundaries[@min(segment +| self.missed +| 1, segments)]);
            if (low > high) continue;
            const base = running[start];
            // The longest span too light, or the shortest too heavy: none in the bounds.
            if (running[high] < base +| self.min or running[low] > base +| self.max) continue;
            const first = lowerBound(running, low, high + 1, base +| self.min);
            const last = upperBound(running, first, high + 1, base +| self.max);
            if (first == last) continue;
            return .{ .anchor = start, .by_start = true, .first = first, .last = last - 1 };
        }
        // Spans to a site or protein end from a start between sites: ranges between the sites,
        // whose own spans came above.
        while (true) {
            if (!self.in_end) {
                if (self.end_index > segments) return null;
                const index = self.end_index;
                self.end_index += 1;
                const end = boundaries[index];
                if (end < self.min_len) continue;
                while (self.end_unknown < self.unknown.len and self.unknown[self.end_unknown] < end) self.end_unknown += 1;
                // Starts after the last residue without a mass before the end.
                const after_unknown = if (self.end_unknown > 0) self.unknown[self.end_unknown - 1] + 1 else 0;
                // Starts before the site `missed + 1` sites back would hold too many.
                const reach_segment = index -| (self.missed +| 1);
                const low = @max(end -| self.max_len, after_unknown, boundaries[reach_segment]);
                const high = end - self.min_len;
                const top = running[end];
                if (low > high or top < self.min) continue;
                // The shortest span too heavy, or the longest too light: none in the bounds.
                if (running[high] < top -| self.max or running[low] > top - self.min) continue;
                const first = lowerBound(running, low, high + 1, top -| self.max);
                const last = upperBound(running, first, high + 1, top - self.min);
                if (first == last) continue;
                self.end = end;
                self.starts_low = first;
                self.starts_high = last - 1;
                self.segment = reach_segment;
                while (boundaries[self.segment + 1] <= first) self.segment += 1;
                self.in_end = true;
            }
            // The next range of starts strictly between sites, bond 1 left out with the initiator.
            while (self.segment < segments and boundaries[self.segment] <= self.starts_high) {
                const segment = self.segment;
                self.segment += 1;
                const between = if (segment == 0 and self.initiator) 2 else boundaries[segment] + 1;
                const first = @max(self.starts_low, between);
                const last = @min(self.starts_high, boundaries[segment + 1] - 1);
                if (first > last) continue;
                return .{ .anchor = self.end, .by_start = false, .first = first, .last = last };
            }
            self.in_end = false;
        }
    }
};

// The first index in `[from, end)` whose prefix sum is at least `value`, or `end`.
fn lowerBound(running: []const u64, from: usize, end: usize, value: u64) usize {
    var low = from;
    var high = end;
    while (low < high) {
        const middle = low + (high - low) / 2;
        if (running[middle] < value) low = middle + 1 else high = middle;
    }
    return low;
}

// The first index in `[from, end)` whose prefix sum is above `value`, or `end`.
fn upperBound(running: []const u64, from: usize, end: usize, value: u64) usize {
    var low = from;
    var high = end;
    while (low < high) {
        const middle = low + (high - low) / 2;
        if (running[middle] <= value) low = middle + 1 else high = middle;
    }
    return low;
}

/// Counts the spans `MassSpanCursor` would return, without building them.
pub fn countMassSpans(boundaries: []const usize, options: SpanOptions) Error!usize {
    const bounds = try checkMassOptions(boundaries, options);
    return switch (options.specificity) {
        inline else => |specificity| countMassScan(specificity, MassScan.init(boundaries, options, bounds)),
    };
}

// The scan is a local, so its state stays in registers.
noinline fn countMassScan(comptime specificity: Specificity, initial: MassScan) align(kernel_alignment) Error!usize {
    var scan = initial;
    var count: usize = 0;
    while (scan.nextFor(specificity, false)) |range| : (scan.start += 1) {
        count = std.math.add(usize, count, range.last - range.first + 1) catch return error.CounterOverflow;
    }
    return count;
}

// Per-protein state for full spans within mass bounds: indexes into the boundaries (0, the sites,
// then the length) that only grow with the start.
const MassWindowEnds = struct {
    // The first end boundary that meets both minimums.
    first: usize = 0,
    // The last end boundary within both maximums, the missed-cleavage limit, and the residues with masses.
    last: usize = 0,
    unknown_index: usize = 0,

    // The end boundaries of the spans from `start`, which lies in boundary `segment`'s segment and
    // is that boundary or the initiator start; null when there are none.
    fn ends(self: *MassWindowEnds, boundaries: []const usize, widths: usize, min_len: usize, max_len: usize, bounds: MassBounds, segment: usize, start: usize) ?[2]usize {
        const running = bounds.running;
        const base = running[start];
        const limit = segment + @min(widths, boundaries.len - 1 - segment);
        while (self.unknown_index < bounds.unknown.len and bounds.unknown[self.unknown_index] < start) self.unknown_index += 1;
        const known_end = if (self.unknown_index < bounds.unknown.len) bounds.unknown[self.unknown_index] else boundaries[boundaries.len - 1];
        self.first = @max(self.first, segment + 1);
        while (self.first <= limit and
            (boundaries[self.first] - start < min_len or running[boundaries[self.first]] - base < bounds.min)) self.first += 1;
        self.last = @max(self.last, segment);
        while (self.last < limit) {
            const end = boundaries[self.last + 1];
            if (end - start > max_len or running[end] - base > bounds.max or end > known_end) break;
            self.last += 1;
        }
        if (self.first > self.last) return null;
        return .{ self.first, self.last };
    }
};

/// Full spans within mass bounds, from a protein's boundaries: 0, its sites in increasing order,
/// then its length. Gives the windows of `WindowCursor` whose mass is in bounds and whose residues
/// all have masses, in the same order, the initiator start included.
pub const MassWindowCursor = struct {
    boundaries: []const usize,
    widths: usize,
    min_len: usize,
    max_len: usize,
    bounds: MassBounds,
    initiator: bool,
    ends: MassWindowEnds = .{},
    // The segment whose start comes next, and that start: its boundary, or bond 1 for segment 0's second pass.
    segment: usize = 0,
    start: usize = 0,
    // The current start and its end boundaries.
    current_segment: usize = 0,
    current_start: usize = 0,
    end: usize = 1,
    last: usize = 0,

    /// Borrows `boundaries` for the cursor's lifetime. It holds at least the two ends.
    pub fn init(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool, bounds: MassBounds) Error!MassWindowCursor {
        _ = try checkMassOptions(boundaries, .{ .specificity = .full, .missed = missed, .min_len = min_len, .max_len = max_len, .mass = bounds });
        const segments = boundaries.len - 1;
        return .{
            .boundaries = boundaries,
            .widths = @min(missed +| 1, segments),
            .min_len = min_len,
            .max_len = max_len,
            .bounds = bounds,
            .initiator = initiatorAdds(initiator_start, boundaries[segments], boundaries[1]),
        };
    }

    pub fn next(self: *MassWindowCursor) ?Window {
        while (self.end > self.last) {
            if (self.segment + 1 >= self.boundaries.len) return null;
            const segment = self.segment;
            const start = self.start;
            if (self.initiator and segment == 0 and start == 0) {
                self.start = 1;
            } else {
                self.segment += 1;
                self.start = self.boundaries[self.segment];
            }
            const range = self.ends.ends(self.boundaries, self.widths, self.min_len, self.max_len, self.bounds, segment, start) orelse continue;
            self.current_segment = segment;
            self.current_start = start;
            self.end = range[0];
            self.last = range[1];
        }
        const end = self.end;
        self.end += 1;
        return .{ .start = self.current_start, .end = self.boundaries[end], .missed = end - self.current_segment - 1 };
    }
};

/// Counts the spans `MassWindowCursor` would return.
pub noinline fn countMassWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool, bounds: MassBounds) align(kernel_alignment) Error!usize {
    _ = try checkMassOptions(boundaries, .{ .specificity = .full, .missed = missed, .min_len = min_len, .max_len = max_len, .mass = bounds });
    const segments = boundaries.len - 1;
    const widths = @min(missed +| 1, segments);
    var ends: MassWindowEnds = .{};
    var count: usize = 0;
    for (0..segments) |segment| {
        if (ends.ends(boundaries, widths, min_len, max_len, bounds, segment, boundaries[segment])) |range| {
            count = std.math.add(usize, count, range[1] - range[0] + 1) catch return error.CounterOverflow;
        }
        if (segment == 0 and initiatorAdds(initiator_start, boundaries[segments], boundaries[1])) {
            const range = ends.ends(boundaries, widths, min_len, max_len, bounds, 0, 1) orelse continue;
            count = std.math.add(usize, count, range[1] - range[0] + 1) catch return error.CounterOverflow;
        }
    }
    return count;
}

// --- Site scans ---

/// The sites of a rule that cuts after any of `letters` with no restriction: one comparison per
/// letter for 32 residues at a time.
fn findSitesAfterLetters(comptime letters: []const u8, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    while (sequence.len - pos >= SIMD_CHUNK) {
        const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
        var hits: @Vector(SIMD_CHUNK, bool) = @splat(false);
        inline for (letters) |letter| hits = hits | (chunk == @as(SimdBytes, @splat(letter)));
        var mask = laneMask(hits);
        while (mask != 0) {
            const offset: usize = @intCast(@ctz(mask));
            const site = pos + offset + 1;
            if (site < sequence.len) {
                out[count] = site;
                count += 1;
            }
            mask &= mask - 1;
        }
        pos += SIMD_CHUNK;
    }
    while (pos < sequence.len) : (pos += 1) {
        var hit = false;
        inline for (letters) |letter| hit = hit or sequence[pos] == letter;
        if (!hit) continue;
        const site = pos + 1;
        if (site < sequence.len) {
            out[count] = site;
            count += 1;
        }
    }
    return count;
}

/// Whether a context rule has the form `findSitesSingleAndPairContext` evaluates: a first
/// alternative of one residue before the bond, then alternatives of two residues before it and
/// one after, without rejections of their own.
fn singleAndPairs(rule: rules.ContextRule) bool {
    if (rule.alternatives.len != 3) return false;
    const first = rule.alternatives[0];
    if (first.match.before.len != 1 or first.match.after.len != 0 or first.match.anchor != .none) return false;
    for (rule.alternatives[1..]) |alternative| {
        if (alternative.match.before.len != 2 or alternative.match.after.len != 1) return false;
        if (alternative.match.anchor != .none or alternative.reject.len != 0) return false;
    }
    return true;
}

fn findSitesSingleAndPairContext(rule: rules.ContextRule, sequence: []const u8, out: []usize) usize {
    if (sequence.len < 2) return 0;

    const first = rule.alternatives[0];
    var count: usize = 0;
    var index: usize = 0;
    while (index + 1 < sequence.len) : (index += 1) {
        const bond = index + 1;
        var accepted = first.match.before[0].contains(sequence[index]);
        if (accepted) {
            for (first.reject) |pattern| {
                if (patternMatches(pattern, sequence, bond)) {
                    accepted = false;
                    break;
                }
            }
        }
        if (!accepted and index > 0) {
            for (rule.alternatives[1..]) |alternative| {
                const match = alternative.match;
                if (match.before[0].contains(sequence[index]) and
                    match.before[1].contains(sequence[index - 1]) and
                    match.after[0].contains(sequence[index + 1]))
                {
                    accepted = true;
                    break;
                }
            }
        }
        if (!accepted) continue;
        for (rule.reject) |pattern| {
            if (patternMatches(pattern, sequence, bond)) {
                accepted = false;
                break;
            }
        }
        if (!accepted) continue;
        out[count] = bond;
        count += 1;
    }
    return count;
}

/// A context rule evaluated for 32 bonds at once. Each distinct (offset, letter) the rule's
/// patterns name is compared once per chunk; sets are unions of those comparisons, patterns are
/// intersections of sets, and the rule combines patterns as `contextAccepts` does. A set is its
/// letters when it has at most `ResidueList.capacity` of them, or else the complement of such a
/// list among the letters: proteins hold only the letters A to Z, so the complement decides
/// membership exactly. Rules beyond the limits below, or with a pattern anchored at the protein
/// start, keep the per-bond paths.
const VectorContext = struct {
    const max_width = 4;
    /// Offsets from the chunk start: `-(max_width - 1)` for the farthest residue before the bond
    /// up to `max_width` for the farthest after it.
    const max_shifts = 2 * max_width;
    const max_compares = 32;
    const max_sets = 16;
    const max_patterns = 16;
    const max_alternatives = 4;
    const max_rejects = 4;

    const Compare = struct { shift: u8, letter: u8 };
    const SetPlan = struct { compares: u32, negate: bool };
    const PatternPlan = struct { sets: u16 };
    const AlternativePlan = struct { match: u8, rejects: u16 };

    shift_count: usize = 0,
    shifts: [max_shifts]isize = undefined,
    compare_count: usize = 0,
    compares: [max_compares]Compare = undefined,
    set_count: usize = 0,
    sets: [max_sets]SetPlan = undefined,
    pattern_count: usize = 0,
    patterns: [max_patterns]PatternPlan = undefined,
    alternative_count: usize = 0,
    alternatives: [max_alternatives]AlternativePlan = undefined,
    /// Global rejects, as a mask over `patterns`.
    rejects: u16 = 0,
    /// The most residues any pattern reads before and after its bond.
    reach_before: usize = 0,
    reach_after: usize = 0,

    fn of(rule: rules.ContextRule) ?VectorContext {
        if (rule.alternatives.len > max_alternatives or rule.reject.len > max_rejects) return null;
        var plan: VectorContext = .{ .alternative_count = rule.alternatives.len };
        for (rule.alternatives, 0..) |alternative, index| {
            if (alternative.reject.len > max_rejects) return null;
            var rejects: u16 = 0;
            for (alternative.reject) |pattern| rejects |= @as(u16, 1) << (plan.addPattern(pattern) orelse return null);
            plan.alternatives[index] = .{ .match = plan.addPattern(alternative.match) orelse return null, .rejects = rejects };
        }
        for (rule.reject) |pattern| plan.rejects |= @as(u16, 1) << (plan.addPattern(pattern) orelse return null);
        return plan;
    }

    fn addPattern(self: *VectorContext, pattern: rules.Pattern) ?u4 {
        if (pattern.anchor != .none) return null;
        if (pattern.before.len > max_width or pattern.after.len > max_width) return null;
        var sets: u16 = 0;
        for (pattern.before, 0..) |set, offset| sets |= @as(u16, 1) << (self.addSet(set, -@as(isize, @intCast(offset))) orelse return null);
        for (pattern.after, 0..) |set, offset| sets |= @as(u16, 1) << (self.addSet(set, @as(isize, @intCast(offset)) + 1) orelse return null);
        self.reach_before = @max(self.reach_before, pattern.before.len);
        self.reach_after = @max(self.reach_after, pattern.after.len);
        for (self.patterns[0..self.pattern_count], 0..) |existing, index| {
            if (existing.sets == sets) return @intCast(index);
        }
        if (self.pattern_count == max_patterns) return null;
        self.patterns[self.pattern_count] = .{ .sets = sets };
        self.pattern_count += 1;
        return @intCast(self.pattern_count - 1);
    }

    fn addSet(self: *VectorContext, set: residue.Set, shift: isize) ?u4 {
        var negate = false;
        const list = ResidueList.of(set) orelse blk: {
            // Only sets within the letters can be decided by their complement among them.
            if (!set.without(residue.all).isEmpty()) return null;
            negate = true;
            break :blk ResidueList.of(residue.all.without(set)) orelse return null;
        };
        var compares: u32 = 0;
        for (list.bytes[0..list.len]) |letter| compares |= @as(u32, 1) << (self.addCompare(shift, letter) orelse return null);
        for (self.sets[0..self.set_count], 0..) |existing, index| {
            if (existing.compares == compares and existing.negate == negate) return @intCast(index);
        }
        if (self.set_count == max_sets) return null;
        self.sets[self.set_count] = .{ .compares = compares, .negate = negate };
        self.set_count += 1;
        return @intCast(self.set_count - 1);
    }

    fn addCompare(self: *VectorContext, shift: isize, letter: u8) ?u5 {
        const shift_index = for (self.shifts[0..self.shift_count], 0..) |existing, index| {
            if (existing == shift) break index;
        } else blk: {
            self.shifts[self.shift_count] = shift;
            self.shift_count += 1;
            break :blk self.shift_count - 1;
        };
        for (self.compares[0..self.compare_count], 0..) |existing, index| {
            if (existing.shift == shift_index and existing.letter == letter) return @intCast(index);
        }
        if (self.compare_count == max_compares) return null;
        self.compares[self.compare_count] = .{ .shift = @intCast(shift_index), .letter = letter };
        self.compare_count += 1;
        return @intCast(self.compare_count - 1);
    }

    /// Estimated cycles per 32 bonds; see `ContextAnchor.cost`.
    fn cost(self: *const VectorContext) f64 {
        var terms: usize = 0;
        for (self.sets[0..self.set_count]) |set| terms += @popCount(set.compares);
        for (self.patterns[0..self.pattern_count]) |pattern| terms += @popCount(pattern.sets);
        return 7 + 0.6 * @as(f64, @floatFromInt(self.compare_count)) + 3.4 * @as(f64, @floatFromInt(terms));
    }

    /// Lane `i` is set when bond `pos + i + 1` is a site. Reads residues
    /// `pos + 1 - reach_before` to `pos + 32 + reach_after`.
    inline fn sites(self: *const VectorContext, sequence: []const u8, pos: usize) u32 {
        var chunks: [max_shifts]SimdBytes = undefined;
        for (self.shifts[0..self.shift_count], 0..) |shift, index| {
            chunks[index] = sequence[@as(usize, @intCast(@as(isize, @intCast(pos)) + shift))..][0..SIMD_CHUNK].*;
        }
        var equal: [max_compares]u32 = undefined;
        for (self.compares[0..self.compare_count], 0..) |compare, index| {
            equal[index] = laneMask(chunks[compare.shift] == @as(SimdBytes, @splat(compare.letter)));
        }
        var set_masks: [max_sets]u32 = undefined;
        for (self.sets[0..self.set_count], 0..) |set, index| {
            var mask: u32 = 0;
            var rest = set.compares;
            while (rest != 0) : (rest &= rest - 1) mask |= equal[@ctz(rest)];
            set_masks[index] = if (set.negate) ~mask else mask;
        }
        var pattern_masks: [max_patterns]u32 = undefined;
        for (self.patterns[0..self.pattern_count], 0..) |pattern, index| {
            var mask: u32 = ~@as(u32, 0);
            var rest = pattern.sets;
            while (rest != 0) : (rest &= rest - 1) mask &= set_masks[@ctz(rest)];
            pattern_masks[index] = mask;
        }
        var accepted: u32 = 0;
        for (self.alternatives[0..self.alternative_count]) |alternative| {
            var mask = pattern_masks[alternative.match];
            var rest = alternative.rejects;
            while (rest != 0) : (rest &= rest - 1) mask &= ~pattern_masks[@ctz(rest)];
            accepted |= mask;
        }
        var rest = self.rejects;
        while (rest != 0) : (rest &= rest - 1) accepted &= ~pattern_masks[@ctz(rest)];
        return accepted;
    }
};

/// Bonds near the ends, where a pattern would read outside the protein, go bond by bond; the
/// rest go 32 at a time.
fn findSitesVectorContext(rule: rules.ContextRule, vector: *const VectorContext, sequence: []const u8, out: []usize) usize {
    // A chunk at `pos` covers bonds `pos + 1` to `pos + 32`; it may start once every pattern's
    // residues before the first bond exist, and must end where every bond is internal and every
    // pattern's residues after the last bond exist.
    const first = @max(vector.reach_before, 1) - 1;
    const tail = @max(vector.reach_after, 1);
    var count = findSitesGenericContextBetween(rule, sequence, out, 1, @min(first + 1, sequence.len), 0);
    var pos = first;
    while (pos + SIMD_CHUNK + tail <= sequence.len) : (pos += SIMD_CHUNK) {
        var mask = vector.sites(sequence, pos);
        while (mask != 0) : (mask &= mask - 1) {
            out[count] = pos + @ctz(mask) + 1;
            count += 1;
        }
    }
    return findSitesGenericContext(rule, sequence, out, pos + 1, count);
}

/// Residue frequencies by letter, A to Z, in UniProtKB/Swiss-Prot proteins: the expected share of
/// positions holding each residue, for estimating how many bonds an anchor residue selects.
/// Ambiguity codes and the rare U and O count as absent.
const residue_frequency = blk: {
    var table: [26]f64 = @splat(0);
    for ([_]struct { u8, f64 }{
        .{ 'A', 0.0825 }, .{ 'R', 0.0553 }, .{ 'N', 0.0406 }, .{ 'D', 0.0546 }, .{ 'C', 0.0138 },
        .{ 'Q', 0.0393 }, .{ 'E', 0.0672 }, .{ 'G', 0.0707 }, .{ 'H', 0.0227 }, .{ 'I', 0.0591 },
        .{ 'L', 0.0965 }, .{ 'K', 0.0580 }, .{ 'M', 0.0241 }, .{ 'F', 0.0386 }, .{ 'P', 0.0474 },
        .{ 'S', 0.0665 }, .{ 'T', 0.0536 }, .{ 'W', 0.0110 }, .{ 'Y', 0.0292 }, .{ 'V', 0.0686 },
    }) |entry| table[entry[0] - 'A'] = entry[1];
    break :blk table;
};

/// Residues that every site must show next to its bond: each alternative of a context rule
/// requires its nearest residue before the bond to be in one set, or its nearest residue after
/// the bond to be in another. The union of the smaller of each alternative's two sets, kept per
/// side, holds every site: a bond with neither neighbor in its side's union cannot be one.
const ContextAnchor = struct {
    /// Residues just before the bond.
    before: ResidueList,
    /// Residues just after the bond.
    after: ResidueList,

    fn of(rule: rules.ContextRule) ?ContextAnchor {
        var before = residue.Set{};
        var after = residue.Set{};
        for (rule.alternatives) |alternative| {
            const match = &alternative.match;
            if (match.before.len == 0 and match.after.len == 0) return null;
            const use_before = match.after.len == 0 or
                (match.before.len != 0 and members(&match.before[0]) <= members(&match.after[0]));
            if (use_before) addSet(&before, &match.before[0]) else addSet(&after, &match.after[0]);
        }
        return .{
            .before = ResidueList.of(before) orelse return null,
            .after = ResidueList.of(after) orelse return null,
        };
    }

    /// Lane `i` is set when bond `pos + i + 1` has a neighbor in its side's union.
    /// Reads residues `pos` to `pos + 32`.
    inline fn candidates(self: *const ContextAnchor, sequence: []const u8, pos: usize) u32 {
        var mask: u32 = 0;
        if (self.before.len != 0) mask |= self.before.matches(sequence[pos..][0..SIMD_CHUNK].*);
        if (self.after.len != 0) mask |= self.after.matches(sequence[pos + 1 ..][0..SIMD_CHUNK].*);
        return mask;
    }

    /// Estimated cycles per 32 bonds: the expected candidates in a typical protein, each checked
    /// against every pattern position. With `VectorContext.cost`, fitted on the context rules of
    /// the catalog over the human proteome.
    fn cost(self: *const ContextAnchor, rule: rules.ContextRule) f64 {
        var positions: usize = 0;
        for (rule.alternatives) |alternative| {
            positions += alternative.match.before.len + alternative.match.after.len;
            for (alternative.reject) |pattern| positions += pattern.before.len + pattern.after.len;
        }
        for (rule.reject) |pattern| positions += pattern.before.len + pattern.after.len;
        const expected = 32 * (frequencyOf(&self.before) + frequencyOf(&self.after));
        return expected * (12 + 2.2 * @as(f64, @floatFromInt(positions)));
    }

    fn frequencyOf(list: *const ResidueList) f64 {
        var total: f64 = 0;
        for (list.bytes[0..list.len]) |byte| {
            if (byte >= 'A' and byte <= 'Z') total += residue_frequency[byte - 'A'];
        }
        return total;
    }

    fn members(set: *const residue.Set) u32 {
        var total: u32 = 0;
        for (set.words) |word| total += @popCount(word);
        return total;
    }

    fn addSet(into: *residue.Set, from: *const residue.Set) void {
        for (&into.words, from.words) |*word, other| word.* |= other;
    }
};

/// Finds candidate bonds a chunk at a time from the anchor residues, then checks the full
/// context only at candidates; the tail is checked bond by bond.
fn findSitesAnchoredContext(rule: rules.ContextRule, anchor: ContextAnchor, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    // A chunk at `pos` covers bonds `pos + 1` to `pos + 32` and reads one residue past them,
    // so full chunks stop one byte short of the end.
    while (sequence.len - pos > SIMD_CHUNK) : (pos += SIMD_CHUNK) {
        var mask = anchor.candidates(sequence, pos);
        while (mask != 0) : (mask &= mask - 1) {
            const bond = pos + @ctz(mask) + 1;
            if (!contextAccepts(rule, sequence, bond)) continue;
            out[count] = bond;
            count += 1;
        }
    }
    return findSitesGenericContext(rule, sequence, out, pos + 1, count);
}

/// Checks every bond from `from`, with `already` sites in `out`.
fn findSitesGenericContext(rule: rules.ContextRule, sequence: []const u8, out: []usize, from: usize, already: usize) usize {
    return findSitesGenericContextBetween(rule, sequence, out, from, sequence.len, already);
}

/// Checks bonds `from` up to `end`, with `already` sites in `out`.
fn findSitesGenericContextBetween(rule: rules.ContextRule, sequence: []const u8, out: []usize, from: usize, end: usize, already: usize) usize {
    var count = already;
    var bond = @max(from, 1);
    while (bond < end) : (bond += 1) {
        if (!contextAccepts(rule, sequence, bond)) continue;
        out[count] = bond;
        count += 1;
    }
    return count;
}

inline fn contextAccepts(rule: rules.ContextRule, sequence: []const u8, bond: usize) bool {
    var accepted = false;
    for (rule.alternatives) |alternative| {
        if (!patternMatches(alternative.match, sequence, bond)) continue;
        var rejected = false;
        for (alternative.reject) |pattern| {
            if (patternMatches(pattern, sequence, bond)) {
                rejected = true;
                break;
            }
        }
        if (!rejected) {
            accepted = true;
            break;
        }
    }
    if (!accepted) return false;
    for (rule.reject) |pattern| {
        if (patternMatches(pattern, sequence, bond)) return false;
    }
    return true;
}

fn patternMatches(pattern: rules.Pattern, sequence: []const u8, bond: usize) bool {
    if (bond < pattern.before.len or sequence.len - bond < pattern.after.len) return false;
    if (pattern.anchor == .start and bond != pattern.before.len) return false;
    for (pattern.before, 0..) |*set, offset| {
        if (!set.contains(sequence[bond - 1 - offset])) return false;
    }
    for (pattern.after, 0..) |*set, offset| {
        if (!set.contains(sequence[bond + offset])) return false;
    }
    return true;
}

/// Scans from `from`, with `count` sites already in `out`.
fn findSitesResidueGeneric(rule: rules.ResidueRule, sequence: []const u8, out: []usize, from: usize, count: usize) usize {
    if (LetterMask.of(rule.cut)) |cut| {
        if (LetterMask.of(rule.restrict)) |restrict| {
            return scanResidueSets(rule.direction, cut, restrict, sequence, out, from, count);
        }
    }
    return scanResidueSets(rule.direction, rule.cut, rule.restrict, sequence, out, from, count);
}

/// The members of a set of at most `capacity` bytes, for comparing a whole chunk at once.
const ResidueList = struct {
    const capacity = 10;

    bytes: [capacity]u8 = undefined,
    len: usize = 0,

    fn of(set: residue.Set) ?ResidueList {
        var list: ResidueList = .{};
        for (set.words, 0..) |word, index| {
            var rest = word;
            while (rest != 0) : (rest &= rest - 1) {
                if (list.len == capacity) return null;
                list.bytes[list.len] = @intCast(index * 64 + @ctz(rest));
                list.len += 1;
            }
        }
        return list;
    }

    /// Lane `i` is set when `chunk[i]` is a member.
    inline fn matches(self: *const ResidueList, chunk: SimdBytes) u32 {
        var found: @Vector(SIMD_CHUNK, bool) = @splat(false);
        for (self.bytes[0..self.len]) |byte| found = found | (chunk == @as(SimdBytes, @splat(byte)));
        return laneMask(found);
    }
};

inline fn laneMask(lanes: @Vector(SIMD_CHUNK, bool)) u32 {
    const bits: @Vector(SIMD_CHUNK, u1) = @select(
        u1,
        lanes,
        @as(@Vector(SIMD_CHUNK, u1), @splat(1)),
        @as(@Vector(SIMD_CHUNK, u1), @splat(0)),
    );
    return @bitCast(bits);
}

/// Compares each chunk with every cut and restriction residue, then finishes the tail with the scalar scan.
fn findSitesSimdSets(rule: rules.ResidueRule, cut: ResidueList, restrict: ResidueList, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    switch (rule.direction) {
        .after => {
            // A chunk at `pos` finds sites `pos + 1` to `pos + 32` and reads the residue after each,
            // so full chunks stop one byte short of the end.
            while (sequence.len - pos > SIMD_CHUNK) : (pos += SIMD_CHUNK) {
                var mask = cut.matches(sequence[pos..][0..SIMD_CHUNK].*);
                if (mask == 0) continue;
                if (restrict.len != 0) mask &= ~restrict.matches(sequence[pos + 1 ..][0..SIMD_CHUNK].*);
                while (mask != 0) : (mask &= mask - 1) {
                    out[count] = pos + @ctz(mask) + 1;
                    count += 1;
                }
            }
        },
        .before => {
            // Bond 0 is the protein start, never a site.
            pos = 1;
            while (sequence.len >= pos and sequence.len - pos >= SIMD_CHUNK) : (pos += SIMD_CHUNK) {
                const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
                var mask = cut.matches(chunk) & ~restrict.matches(chunk);
                while (mask != 0) : (mask &= mask - 1) {
                    out[count] = pos + @ctz(mask);
                    count += 1;
                }
            }
        },
    }
    return findSitesResidueGeneric(rule, sequence, out, pos, count);
}

/// Set membership for a set whose members all lie in bytes 64 to 127, which hold 'A' to 'Z'.
/// The set is one register-held word, so a scan never reloads it; `contains` is exact for every byte.
const LetterMask = struct {
    bits: u64,

    fn of(set: residue.Set) ?LetterMask {
        if (set.words[0] | set.words[2] | set.words[3] != 0) return null;
        return .{ .bits = set.words[1] };
    }

    inline fn contains(self: LetterMask, byte: u8) bool {
        return byte >> 6 == 1 and (self.bits >> @intCast(byte & 63)) & 1 != 0;
    }
};

fn scanResidueSets(direction: rules.Direction, cut: anytype, restrict: @TypeOf(cut), sequence: []const u8, out: []usize, from: usize, already: usize) usize {
    var count = already;
    switch (direction) {
        .after => {
            var index = from;
            while (index < sequence.len) : (index += 1) {
                if (!cut.contains(sequence[index])) continue;
                const site = index + 1;
                if (site >= sequence.len or restrict.contains(sequence[site])) continue;
                out[count] = site;
                count += 1;
            }
        },
        .before => {
            var index = @max(from, 1);
            while (index < sequence.len) : (index += 1) {
                if (!cut.contains(sequence[index]) or restrict.contains(sequence[index])) continue;
                out[count] = index;
                count += 1;
            }
        },
    }
    return count;
}

// --- Tests ---

test "[unit] - [site finder]: plans a fixed scan for K and KR, and evaluates trypsin's pairs form" {
    try std.testing.expect((SiteFinder.init((try rules.resolve("lys-c")).rule)).plan == .after_k);
    try std.testing.expect((SiteFinder.init((try rules.resolve("trypsin-no-proline")).rule)).plan == .after_kr);
    try std.testing.expect((SiteFinder.init((try rules.resolve("no-cleavage")).rule)).plan == .none);
    try std.testing.expect(singleAndPairs((try rules.resolve("trypsin")).rule.context));
    try std.testing.expect(!singleAndPairs((try rules.resolve("formic-acid")).rule.context));
}

test "[unit] - [context kernel]: applies local rejection before alternatives" {
    const blocked = [_]rules.Pattern{
        .{
            .before = &.{residue.Set.init("K")},
            .after = &.{residue.Set.init("P")},
        },
    };
    const alternatives = [_]rules.ContextAlternative{
        .{
            .match = .{ .before = &.{residue.Set.init("K")} },
            .reject = blocked[0..],
        },
        .{
            .match = .{
                .before = &.{ residue.Set.init("K"), residue.Set.init("W") },
                .after = &.{residue.Set.init("P")},
            },
        },
    };
    const rule = rules.ContextRule{
        .alternatives = alternatives[0..],
    };
    var sites: [16]usize = undefined;
    const count = findSitesGenericContext(rule, "AKPAWKP", &sites, 1, 0);
    try std.testing.expectEqualSlices(usize, &.{6}, sites[0..count]);
}

test "[property] - [context kernel]: shape-specialized evaluation matches generic evaluation" {
    const resolved = try rules.resolve("trypsin-with-exceptions");
    const sequence = "WAKRPAKXRMKRPWKRPAKCDKDACKHACRKARRH" ** 4;
    var specialized_sites: [256]usize = undefined;
    var generic_sites: [256]usize = undefined;
    const specialized_count = findSites(resolved.rule, sequence, &specialized_sites);
    const generic_count = switch (resolved.rule) {
        .context => |rule| findSitesGenericContext(rule, sequence, &generic_sites, 1, 0),
        else => unreachable,
    };
    try std.testing.expectEqual(generic_count, specialized_count);
    try std.testing.expectEqualSlices(
        usize,
        generic_sites[0..generic_count],
        specialized_sites[0..specialized_count],
    );
}

test "[edge] - [context rules]: Cleaver pepsin preserves start-of-sequence alternatives" {
    const anchored = try rules.resolve("pepsin-ph2-start-anchored");
    const pyteomics = try rules.resolve("pepsin-ph2");
    var anchored_sites: [8]usize = undefined;
    var pyteomics_sites: [8]usize = undefined;

    const anchored_count = findSites(anchored.rule, "AALQ", &anchored_sites);
    const pyteomics_count = findSites(pyteomics.rule, "AALQ", &pyteomics_sites);

    try std.testing.expectEqualSlices(usize, &.{2}, anchored_sites[0..anchored_count]);
    try std.testing.expectEqual(@as(usize, 0), pyteomics_count);
}

test "[property] - [residue kernel]: chunked set scans match the scalar scan" {
    var prng = std.Random.DefaultPrng.init(0x51d5);
    const random = prng.random();
    const letters = "ACDEFGHIKLMNPQRSTVWY";
    var sequence: [3 * SIMD_CHUNK + 5]u8 = undefined;
    var expected: [sequence.len]usize = undefined;
    var actual: [sequence.len]usize = undefined;
    for (0..4000) |round| {
        // Small alphabets make dense cuts and restrictions likely.
        const alphabet = letters[0 .. 2 + random.uintLessThan(usize, letters.len - 1)];
        const len = random.uintLessThan(usize, sequence.len + 1);
        for (sequence[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];

        var cut_bytes: [ResidueList.capacity + 1]u8 = undefined;
        var cut_len: usize = undefined;
        if (round % 8 == 0) {
            // More distinct members than a list holds: the scalar path.
            cut_len = ResidueList.capacity + 1;
            const offset = random.uintLessThan(usize, letters.len - cut_len + 1);
            @memcpy(cut_bytes[0..cut_len], letters[offset..][0..cut_len]);
        } else {
            cut_len = 1 + random.uintLessThan(usize, ResidueList.capacity);
            for (cut_bytes[0..cut_len]) |*byte| byte.* = letters[random.uintLessThan(usize, letters.len)];
        }
        var restrict_bytes: [ResidueList.capacity]u8 = undefined;
        const restrict_len = random.uintLessThan(usize, ResidueList.capacity + 1);
        for (restrict_bytes[0..restrict_len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];

        const rule = rules.ResidueRule{
            .direction = if (random.boolean()) .after else .before,
            .cut = residue.Set.init(cut_bytes[0..cut_len]),
            .restrict = residue.Set.init(restrict_bytes[0..restrict_len]),
        };
        const want = scanResidueSets(rule.direction, rule.cut, rule.restrict, sequence[0..len], &expected, 0, 0);
        const got = findSites(.{ .residue = rule }, sequence[0..len], &actual);
        try std.testing.expectEqualSlices(usize, expected[0..want], actual[0..got]);
    }
}

test "[edge] - [spans]: the non-specific count is exact near the limit and reports overflow" {
    const every = SpanOptions{ .specificity = .none, .missed = 0, .min_len = 1, .max_len = std.math.maxInt(usize) };
    // 2^32 residues: 2^32 * (2^32 + 1) / 2 spans, which fits in 64 bits.
    try std.testing.expectEqual(@as(usize, (1 << 63) + (1 << 31)), try countSpans(&.{}, 1 << 32, every));
    try std.testing.expectError(error.CounterOverflow, countSpans(&.{}, std.math.maxInt(usize) - 1, every));
    // A window shorter than the protein: lengths 3 to 5 in 10 residues give 8 + 7 + 6 spans.
    try std.testing.expectEqual(@as(usize, 21), try countSpans(&.{}, 10, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
    try std.testing.expectEqual(@as(usize, 0), try countSpans(&.{}, 2, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
}

test "[property] - [context sites]: the chunked, anchored, and per-bond paths agree on every catalog context rule" {
    var prng = std.Random.DefaultPrng.init(0xc0de);
    const random = prng.random();
    var vector_rules: usize = 0;
    for (rules.catalogIds()) |name| {
        const profile = rules.resolve(name) catch continue;
        if (profile.rule != .context) continue;
        vector_rules += @intFromBool(try expectContextPathsAgree(profile.rule.context, random));
    }
    try std.testing.expectEqual(@as(usize, 31), vector_rules);

    // Rules naming a set and its complement at one offset, which the chunked path must keep apart.
    const p_set = [_]residue.Set{residue.Set.init("P")};
    const not_p = [_]residue.Set{residue.all.without(residue.Set.init("P"))};
    const k_set = [_]residue.Set{residue.Set.init("K")};
    const r_set = [_]residue.Set{residue.Set.init("R")};
    const complements = [_]rules.ContextRule{
        .{ .alternatives = &.{
            .{ .match = .{ .before = &k_set, .after = &not_p } },
            .{ .match = .{ .before = &r_set, .after = &p_set } },
        } },
        .{ .alternatives = &.{.{ .match = .{ .before = &k_set } }}, .reject = &.{ .{ .after = &not_p }, .{ .before = &p_set } } },
    };
    for (complements) |rule| try std.testing.expect(try expectContextPathsAgree(rule, random));
}

/// Checks the chunked, anchored, and one-residue-and-pairs paths, where the rule has them, against the per-bond path on
/// random proteins; returns whether the chunked path applies.
fn expectContextPathsAgree(rule: rules.ContextRule, random: std.Random) !bool {
    var sequence: [300]u8 = undefined;
    var expected: [300]usize = undefined;
    var actual: [300]usize = undefined;
    // Few letters make every context, exception, and run of residues common.
    const alphabets = [_][]const u8{ residue.letters, "DEKPRGW", "KRPWM", "DEVHQIL", "AFILMVYW" };
    const vector = VectorContext.of(rule);
    const anchor = ContextAnchor.of(rule);
    for (0..300) |_| {
        const len = random.uintLessThan(usize, sequence.len + 1);
        const alphabet = alphabets[random.uintLessThan(usize, alphabets.len)];
        for (sequence[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];
        const s = sequence[0..len];
        const count = findSitesGenericContext(rule, s, &expected, 1, 0);
        if (vector) |*plan| {
            const got = findSitesVectorContext(rule, plan, s, &actual);
            try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..got]);
        }
        if (anchor) |found| {
            const got = findSitesAnchoredContext(rule, found, s, &actual);
            try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..got]);
        }
        if (singleAndPairs(rule)) {
            const got = findSitesSingleAndPairContext(rule, s, &actual);
            try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..got]);
        }
    }
    return vector != null;
}
