//! Finds cleavage sites and peptide windows for a digest.

const std = @import("std");

const rules = @import("rules");

const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);
const K_SET = rules.ByteSet.init("K");
const KR_SET = rules.ByteSet.init("KR");

pub const Error = error{
    InvalidLength,
    InvalidMass,
    InputTooLarge,
    CountOverflow,
};

/// Hot per-protein kernels are compiled out of line and start on a cache-line boundary,
/// so their code and its placement do not change when the code around their callers does.
const kernel_alignment = 64;

/// Writes sorted internal cleavage sites for normalized uppercase `sequence`.
///
/// The caller supplies `out.len >= sequence.len`; capacity is not checked here.
/// A no-cleavage rule needs no output capacity.
/// Every site is a bond strictly inside the protein: `0 < site < sequence.len`.
pub fn findSites(compiled: rules.CompiledRule, sequence: []const u8, out: []usize) usize {
    return switch (compiled) {
        .residue => |residue_rule| @call(.never_inline, findSitesResidue, .{ residue_rule, sequence, out }),
        .context => |context_rule| @call(.never_inline, findSitesContext, .{ context_rule, sequence, out }),
        .no_cleavage => 0,
    };
}

// --- Peptide windows ---

pub const Window = struct {
    start: usize,
    end: usize,
    missed: usize,
};

/// Iterates over accepted missed-cleavage windows without allocating.
pub const WindowCursor = struct {
    sites: []const usize,
    sequence_len: usize,
    segment_count: usize,
    max_width: usize,
    min_len: usize,
    max_len: usize,
    segment: usize = 0,
    width: usize = 1,
    first_end: usize = 1,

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
    ) Error!WindowCursor {
        if (min_len == 0 or min_len > max_len) return error.InvalidLength;
        const segment_count = std.math.add(usize, sites.len, 1) catch
            return error.InputTooLarge;
        const max_width = if (missed == std.math.maxInt(usize))
            segment_count
        else
            @min(std.math.add(usize, missed, 1) catch segment_count, segment_count);
        return .{
            .sites = sites,
            .sequence_len = sequence_len,
            .segment_count = segment_count,
            .max_width = max_width,
            .min_len = min_len,
            .max_len = max_len,
            .segment = if (sequence_len < min_len) segment_count else 0,
        };
    }

    /// Returns the next accepted window, or `null` when the segments are exhausted.
    pub fn next(self: *WindowCursor) ?Window {
        while (self.segment < self.segment_count) {
            const width_limit = @min(self.max_width, self.segment_count - self.segment);
            if (self.width > width_limit) {
                self.segment += 1;
                self.width = 1;
                continue;
            }

            const segment = self.segment;
            const start = if (segment == 0) 0 else self.sites[segment - 1];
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
                self.segment += 1;
                self.width = 1;
            } else {
                self.width += 1;
            }
            if (length < self.min_len or length > self.max_len) continue;

            return .{ .start = start, .end = end, .missed = width - 1 };
        }
        return null;
    }
};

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
    if (min_len == 0 or min_len > max_len) return error.InvalidLength;
    if (sequence_len < min_len) return 0;
    const segment_count = std.math.add(usize, sites.len, 1) catch
        return error.InputTooLarge;
    const max_width = if (missed == std.math.maxInt(usize))
        segment_count
    else
        @min(std.math.add(usize, missed, 1) catch segment_count, segment_count);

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
        count = std.math.add(usize, count, last_end - first_end + 1) catch return error.CountOverflow;
    }
    return count;
}

/// The widest windows `countBoundaryWindows` counts width by width; larger missed limits use `countAcceptedWindows`.
const max_counted_widths = 8;

/// Counts accepted windows from a protein's boundaries: 0, then its sites in increasing order,
/// then its length. Gives the same count as `countAcceptedWindows` over the sites alone.
pub fn countBoundaryWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize) Error!usize {
    if (min_len == 0 or min_len > max_len) return error.InvalidLength;
    std.debug.assert(boundaries.len >= 2);
    if (missed >= max_counted_widths) {
        return countAcceptedWindows(boundaries[1 .. boundaries.len - 1], boundaries[boundaries.len - 1], missed, min_len, max_len);
    }
    return countWindowsByWidth(boundaries, missed + 1, min_len, max_len);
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
    mass: ?MassBounds = null,
};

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

fn inlining(comptime with_mass: bool) std.builtin.CallModifier {
    return if (with_mass) .always_inline else .auto;
}

// No state without mass bounds.
fn MassEndsOf(comptime with_mass: bool) type {
    return if (with_mass) MassEnds else struct {};
}

// Per-protein state for the mass bounds: indexes that only grow with the start, since each
// threshold rises with it. Starts whose ends may fall anywhere move pointers over positions;
// starts whose ends are sites move pointers over the sites, which are fewer.
const MassEnds = struct {
    // The smallest end whose span reaches the minimum mass.
    first: usize = 0,
    // The largest end whose span stays within the maximum mass.
    last: usize = 0,
    // The first site whose span reaches the minimum mass.
    first_site: usize = 0,
    // The first site whose span exceeds the maximum mass or holds a residue without one.
    past_site: usize = 0,
    // Into `unknown`: the first residue without a mass at or after the start.
    unknown_index: usize = 0,

    // Narrows `range` to the ends whose span from `start` has a mass in `bounds` and only residues
    // with masses.
    fn narrow(self: *MassEnds, sites: []const usize, bounds: MassBounds, start: usize, range: EndRange) ?EndRange {
        while (self.unknown_index < bounds.unknown.len and bounds.unknown[self.unknown_index] < start) self.unknown_index += 1;
        const sequence_len = bounds.running.len - 1;
        const known_end = if (self.unknown_index < bounds.unknown.len) bounds.unknown[self.unknown_index] else sequence_len;
        return if (range.every_end) self.narrowEvery(bounds, start, known_end, range) else self.narrowSites(sites, bounds, start, known_end, range);
    }

    // Each walk stops at the last end still allowed, which keeps it a bound for later starts.
    fn narrowEvery(self: *MassEnds, bounds: MassBounds, start: usize, known_end: usize, range: EndRange) ?EndRange {
        const running = bounds.running;
        const base = running[start];
        var last = @min(range.last, known_end);
        self.first = @max(self.first, start);
        while (self.first <= last and running[self.first] - base < bounds.min) self.first += 1;
        self.last = @max(self.last, start);
        while (self.last < last and running[self.last + 1] - base <= bounds.max) self.last += 1;
        last = @min(last, self.last);
        const first = @max(range.first, self.first);
        if (first > last) return null;
        return .{ .first = first, .last = last, .every_end = true };
    }

    // The same bounds as positions: below the first site that reaches the minimum, and before the
    // first that does not stay within the maximum. The protein end follows the last site.
    fn narrowSites(self: *MassEnds, sites: []const usize, bounds: MassBounds, start: usize, known_end: usize, range: EndRange) ?EndRange {
        const running = bounds.running;
        const base = running[start];
        const sequence_len = running.len - 1;
        while (self.first_site < sites.len and (sites[self.first_site] <= start or running[sites[self.first_site]] - base < bounds.min)) self.first_site += 1;
        while (self.past_site < sites.len and (sites[self.past_site] <= start or
            (running[sites[self.past_site]] - base <= bounds.max and sites[self.past_site] <= known_end))) self.past_site += 1;
        const first = if (self.first_site < sites.len)
            sites[self.first_site]
        else if (running[sequence_len] - base >= bounds.min) sequence_len else return null;
        const last = if (self.past_site < sites.len)
            sites[self.past_site] - 1
        else if (running[sequence_len] - base <= bounds.max and sequence_len <= known_end) sequence_len else sequence_len - 1;
        const narrowed_first = @max(range.first, first);
        const narrowed_last = @min(range.last, last);
        if (narrowed_first > narrowed_last) return null;
        return .{ .first = narrowed_first, .last = narrowed_last, .every_end = false };
    }
};

// Per-protein state for full spans within mass bounds: indexes into the boundaries (0, the sites,
// then the length) that only grow with the start, as `MassEnds` does over positions.
const MassWindowEnds = struct {
    // The first end boundary that meets both minimums.
    first: usize = 0,
    // The last end boundary within both maximums, the missed-cleavage limit, and the residues with masses.
    last: usize = 0,
    unknown_index: usize = 0,

    // The end boundaries of the spans from boundary `segment`, or null when there are none.
    fn ends(self: *MassWindowEnds, boundaries: []const usize, widths: usize, min_len: usize, max_len: usize, bounds: MassBounds, segment: usize) ?[2]usize {
        const running = bounds.running;
        const start = boundaries[segment];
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

fn windowWidths(missed: usize, segments: usize) usize {
    return @min(missed +| 1, segments);
}

/// Full spans within mass bounds, from a protein's boundaries: 0, its sites in increasing order,
/// then its length. Gives the windows of `WindowCursor` whose mass is in bounds and whose residues
/// all have masses, in the same order.
pub const MassWindowCursor = struct {
    boundaries: []const usize,
    widths: usize,
    min_len: usize,
    max_len: usize,
    bounds: MassBounds,
    ends: MassWindowEnds = .{},
    segment: usize = 0,
    end: usize = 1,
    last: usize = 0,

    /// Borrows `boundaries` for the cursor's lifetime. It holds at least the two ends.
    pub fn init(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, bounds: MassBounds) Error!MassWindowCursor {
        std.debug.assert(boundaries.len >= 2);
        const sequence_len = boundaries[boundaries.len - 1];
        try checkOptions(sequence_len, .{ .specificity = .full, .missed = missed, .min_len = min_len, .max_len = max_len, .mass = bounds });
        return .{ .boundaries = boundaries, .widths = windowWidths(missed, boundaries.len - 1), .min_len = min_len, .max_len = max_len, .bounds = bounds };
    }

    pub fn next(self: *MassWindowCursor) ?Window {
        while (self.end > self.last) {
            if (self.segment + 1 >= self.boundaries.len) return null;
            const segment = self.segment;
            self.segment += 1;
            const range = self.ends.ends(self.boundaries, self.widths, self.min_len, self.max_len, self.bounds, segment) orelse continue;
            self.end = range[0];
            self.last = range[1];
        }
        const end = self.end;
        self.end += 1;
        const segment = self.segment - 1;
        return .{ .start = self.boundaries[segment], .end = self.boundaries[end], .missed = end - segment - 1 };
    }
};

/// Counts the spans `MassWindowCursor` would return.
pub noinline fn countMassWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, bounds: MassBounds) align(kernel_alignment) Error!usize {
    std.debug.assert(boundaries.len >= 2);
    try checkOptions(boundaries[boundaries.len - 1], .{ .specificity = .full, .missed = missed, .min_len = min_len, .max_len = max_len, .mass = bounds });
    const widths = windowWidths(missed, boundaries.len - 1);
    var ends: MassWindowEnds = .{};
    var count: usize = 0;
    for (0..boundaries.len - 1) |segment| {
        const range = ends.ends(boundaries, widths, min_len, max_len, bounds, segment) orelse continue;
        count = std.math.add(usize, count, range[1] - range[0] + 1) catch return error.CountOverflow;
    }
    return count;
}

/// Reports whether the initiator-methionine variant adds a start boundary to `sequence`.
pub fn initiatorStart(enabled: bool, sequence: []const u8) bool {
    return enabled and sequence.len >= 2 and sequence[0] == 'M';
}

/// Iterates the spans of one protein by increasing start, then increasing end, without allocating.
/// Takes options without mass bounds; `MassSpanCursor` takes them with.
pub const SpanCursor = SpanCursorOf(false);

/// `SpanCursor` for options with mass bounds. A separate type keeps the mass steps out of the
/// loops that run without them.
pub const MassSpanCursor = SpanCursorOf(true);

fn SpanCursorOf(comptime with_mass: bool) type {
    return struct {
        const Self = @This();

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
        mass_ends: MassEndsOf(with_mass) = .{},

        /// Borrows `sites` for the cursor's lifetime.
        ///
        /// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
        /// Site order and bounds are not validated.
        pub fn init(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!Self {
            try checkOptions(sequence_len, options);
            if ((options.mass != null) != with_mass) return error.InvalidMass;
            return .{ .sites = sites, .sequence_len = sequence_len, .options = options };
        }

        /// Returns the next span, or `null` when the protein has no more.
        pub fn next(self: *Self) ?Window {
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

        fn nextStart(self: *Self) void {
            self.active = false;
            self.start += 1;
        }

        // One scan for every specificity: copies per specificity, as the count loops have, would
        // all be inlined into the row loops that call `next`, and slow them.
        fn beginStart(self: *Self) bool {
            while (self.start < self.sequence_len and self.sequence_len - self.start >= self.options.min_len) : (self.start += 1) {
                // Every specificity reports missed cleavages, so the sites are tracked for all.
                while (self.sites_at_or_before_start < self.sites.len and
                    self.sites[self.sites_at_or_before_start] <= self.start)
                {
                    self.sites_at_or_before_start += 1;
                }
                const range = @call(inlining(with_mass), spanEnds, .{ with_mass, null, .auto, self.sites, self.sequence_len, self.options, self.start, self.sites_at_or_before_start, &self.mass_ends }) orelse continue;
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
}

/// Counts the spans `SpanCursor`, or with mass bounds `MassSpanCursor`, would return, without
/// building them.
///
/// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
pub fn countSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!usize {
    try checkOptions(sequence_len, options);
    if (options.mass != null) return countMassSpans(sites, sequence_len, options);
    if (options.specificity == .none) return countEverySpan(sequence_len, options.min_len, options.max_len);
    return countBoundedSpans(sites, sequence_len, options);
}

/// Full and semi spans. It checks the length bounds itself as well, which keeps its compiled loop
/// the same however `countSpans` dispatches to it.
noinline fn countBoundedSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) align(kernel_alignment) Error!usize {
    return countSpansWith(false, null, sites, sequence_len, options);
}

/// Spans of every specificity within mass bounds, one compiled loop per specificity.
noinline fn countMassSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) align(kernel_alignment) Error!usize {
    return switch (options.specificity) {
        inline else => |specificity| countSpansWith(true, specificity, sites, sequence_len, options),
    };
}

/// One start at a time. `fixed` compiles the loop for one specificity; null reads it from `options`.
inline fn countSpansWith(comptime with_mass: bool, comptime fixed: ?Specificity, sites: []const usize, sequence_len: usize, options: SpanOptions) Error!usize {
    if (options.min_len == 0 or options.min_len > options.max_len) return error.InvalidLength;
    var count: usize = 0;
    var at_or_before: usize = 0;
    // Both end bounds only grow with the start, so the sites inside them are tracked by two
    // forward-moving indexes: the first site at or after `range.first`, and the first past `range.last`.
    var first_site: usize = 0;
    var past_last: usize = 0;
    var mass_ends: MassEndsOf(with_mass) = .{};
    var start: usize = 0;
    while (start < sequence_len and sequence_len - start >= options.min_len) : (start += 1) {
        if (fixed != .none) {
            while (at_or_before < sites.len and sites[at_or_before] <= start) at_or_before += 1;
        }
        const range = @call(inlining(with_mass), spanEnds, .{ with_mass, fixed, .always_inline, sites, sequence_len, options, start, at_or_before, &mass_ends }) orelse continue;
        const ends = if (range.every_end)
            range.last - range.first + 1
        else blk: {
            while (first_site < sites.len and sites[first_site] < range.first) first_site += 1;
            past_last = @max(past_last, first_site);
            while (past_last < sites.len and sites[past_last] <= range.last) past_last += 1;
            const protein_end: usize = if (range.last == sequence_len) 1 else 0;
            break :blk past_last - first_site + protein_end;
        };
        count = std.math.add(usize, count, ends) catch return error.CountOverflow;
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
    return std.math.cast(usize, lengths * (first + last) / 2) orelse error.CountOverflow;
}

const EndRange = struct {
    first: usize,
    last: usize,
    every_end: bool,
};

// Inclusive end bounds for spans starting at `start`, or null when none qualify.
// `every_end` means any position may end the span; otherwise only sites and the protein end may.
// Callers with mass bounds inline it: most starts end here, and a call per start costs more than
// the test. Without them it is small enough that the compiler inlines it unasked.
fn spanEnds(
    comptime with_mass: bool,
    comptime fixed: ?Specificity,
    // Inlining the mass narrowing speeds the count loops, whose state fits in registers, and
    // slows the cursors, whose state is in memory anyway.
    comptime narrowing: std.builtin.CallModifier,
    sites: []const usize,
    sequence_len: usize,
    options: SpanOptions,
    start: usize,
    sites_at_or_before_start: usize,
    mass_ends: *MassEndsOf(with_mass),
) ?EndRange {
    const specificity = fixed orelse options.specificity;
    // A fixed non-specific loop skips the boundary test, which only decides `every_end`.
    const every_end = if (fixed == .none) true else every: {
        const at_site = sites_at_or_before_start > 0 and sites[sites_at_or_before_start - 1] == start;
        const bounded = start == 0 or at_site or (options.initiator_start and start == 1);
        break :every switch (specificity) {
            .none => true,
            .semi => bounded,
            .full => if (bounded) false else return null,
        };
    };
    var last = sequence_len;
    if (specificity != .none) {
        // The (missed + 1)-th site after `start` is the farthest end with at most `missed` internal sites.
        const limit_index = std.math.add(usize, sites_at_or_before_start, options.missed) catch sites.len;
        if (limit_index < sites.len) last = sites[limit_index];
    }
    last = @min(last, start +| options.max_len);
    const first = start +| options.min_len;
    if (first > last) return null;
    const range = EndRange{ .first = first, .last = last, .every_end = every_end };
    if (!with_mass) return range;
    return @call(narrowing, MassEnds.narrow, .{ mass_ends, sites, options.mass.?, start, range });
}

fn checkOptions(sequence_len: usize, options: SpanOptions) Error!void {
    if (options.min_len == 0 or options.min_len > options.max_len) return error.InvalidLength;
    if (options.mass) |bounds| {
        if (bounds.min > bounds.max or bounds.running.len != sequence_len +| 1) return error.InvalidMass;
    }
}

// --- Site scans ---

fn findSitesSimdResidue(sequence: []const u8, needle: u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    const splat: SimdBytes = @splat(needle);
    while (sequence.len - pos >= SIMD_CHUNK) {
        const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
        const lanes: @Vector(SIMD_CHUNK, u1) = @select(
            u1,
            chunk == splat,
            @as(@Vector(SIMD_CHUNK, u1), @splat(1)),
            @as(@Vector(SIMD_CHUNK, u1), @splat(0)),
        );
        var mask: u32 = @bitCast(lanes);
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
        if (sequence[pos] != needle) continue;
        const site = pos + 1;
        if (site < sequence.len) {
            out[count] = site;
            count += 1;
        }
    }
    return count;
}

fn findSitesSimdKr(sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    const k_splat: SimdBytes = @splat('K');
    const r_splat: SimdBytes = @splat('R');
    while (sequence.len - pos >= SIMD_CHUNK) {
        const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
        const lanes: @Vector(SIMD_CHUNK, u1) = @select(
            u1,
            (chunk == k_splat) | (chunk == r_splat),
            @as(@Vector(SIMD_CHUNK, u1), @splat(1)),
            @as(@Vector(SIMD_CHUNK, u1), @splat(0)),
        );
        var mask: u32 = @bitCast(lanes);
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
        if (sequence[pos] != 'K' and sequence[pos] != 'R') continue;
        const site = pos + 1;
        if (site < sequence.len) {
            out[count] = site;
            count += 1;
        }
    }
    return count;
}

fn findSitesContext(rule: rules.ContextRule, sequence: []const u8, out: []usize) align(kernel_alignment) usize {
    if (ContextAnchor.of(rule)) |anchor| return findSitesAnchoredContext(rule, anchor, sequence, out);
    return switch (rule.kernel) {
        .generic => findSitesGenericContext(rule, sequence, out, 1, 0),
        .single_and_pair_alternatives => findSitesSingleAndPairContext(rule, sequence, out),
    };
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
        var before = rules.ByteSet{};
        var after = rules.ByteSet{};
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

    fn members(set: *const rules.ByteSet) u32 {
        var total: u32 = 0;
        for (set.words) |word| total += @popCount(word);
        return total;
    }

    fn addSet(into: *rules.ByteSet, from: *const rules.ByteSet) void {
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
    var count = already;
    var bond = @max(from, 1);
    while (bond < sequence.len) : (bond += 1) {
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

fn findSitesResidue(rule: rules.ResidueRule, sequence: []const u8, out: []usize) align(kernel_alignment) usize {
    if (rule.direction == .after and rule.restrict.isEmpty()) {
        if (rule.kernel == .after_single and rule.cut.eql(K_SET)) {
            return findSitesSimdResidue(sequence, 'K', out);
        }
        if (rule.kernel == .after_pair and rule.cut.eql(KR_SET)) {
            return findSitesSimdKr(sequence, out);
        }
    }
    if (ResidueList.of(rule.cut)) |cut| {
        if (ResidueList.of(rule.restrict)) |restrict| {
            return findSitesSimdSets(rule, cut, restrict, sequence, out);
        }
    }
    return findSitesResidueGeneric(rule, sequence, out, 0, 0);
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

    fn of(set: rules.ByteSet) ?ResidueList {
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

    fn of(set: rules.ByteSet) ?LetterMask {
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

test "[unit] - [context kernel]: applies local rejection before alternatives" {
    const blocked = [_]rules.Pattern{
        .{
            .before = &.{rules.ByteSet.init("K")},
            .after = &.{rules.ByteSet.init("P")},
        },
    };
    const alternatives = [_]rules.ContextAlternative{
        .{
            .match = .{ .before = &.{rules.ByteSet.init("K")} },
            .reject = blocked[0..],
        },
        .{
            .match = .{
                .before = &.{ rules.ByteSet.init("K"), rules.ByteSet.init("W") },
                .after = &.{rules.ByteSet.init("P")},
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
            .cut = rules.ByteSet.init(cut_bytes[0..cut_len]),
            .restrict = rules.ByteSet.init(restrict_bytes[0..restrict_len]),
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
    try std.testing.expectError(error.CountOverflow, countSpans(&.{}, std.math.maxInt(usize) - 1, every));
    // A window shorter than the protein: lengths 3 to 5 in 10 residues give 8 + 7 + 6 spans.
    try std.testing.expectEqual(@as(usize, 21), try countSpans(&.{}, 10, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
    try std.testing.expectEqual(@as(usize, 0), try countSpans(&.{}, 2, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
}
