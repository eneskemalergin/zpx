//! Digestion: the spans of each protein under a set definition, and the `zpx digest` job that
//! writes them.
//!
//! - Spans: enumerates and counts a protein's spans from its cleavage boundaries: full,
//!   semi-specific, or non-specific, with missed cleavages, length limits, the initiator
//!   methionine, and a neutral mass window over prefix sums. Counts are exact `u64`; a job
//!   total past 2^64 - 1 fails as `CounterOverflow`.
//! - The digest job: reads records from a FASTA reader one at a time and writes each span as TSV
//!   with coordinates, as FASTA, as peptidoforms, or as counts, holding one protein at a time.
//!   Its rows are written through `tsv.zig`.

const std = @import("std");

const definition = @import("definition.zig");
const fasta = @import("fasta.zig");
const streams = @import("streams.zig");
const tsv = @import("tsv.zig");
const Failure = @import("failure.zig").Failure;
const rules = @import("rules.zig");
const mass = @import("mass.zig");
const mods = @import("mods.zig");

// --- Spans ---

const MAX_RESIDUES = std.math.maxInt(u32);

pub const Span = struct {
    start: usize,
    end: usize,
    missed: usize,
};

const FullCursor = FullCursorOf(false);

const InitiatorFullCursor = FullCursorOf(true);

fn countFullSpans(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool) u64 {
    std.debug.assert(boundaries.len >= 2);
    const segments = boundaries.len - 1;
    var count = countFullByWidth(boundaries, missed +| 1, min_len, max_len);
    if (initiatorAdds(initiator_start, boundaries[segments], boundaries[1])) {
        for (boundaries[1 .. 1 + @min(missed +| 1, segments)]) |end| {
            count += @intFromBool(end - 1 -% min_len <= max_len - min_len);
        }
    }
    return count;
}

fn initiatorAdds(initiator_start: bool, sequence_len: usize, first_site: ?usize) bool {
    return initiator_start and sequence_len >= 2 and first_site != 1;
}

fn FullCursorOf(comptime with_initiator: bool) type {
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
        first_start: if (with_initiator) usize else void = if (with_initiator) 0 else {},
        initiator: if (with_initiator) bool else void = if (with_initiator) false else {},

        fn init(
            sites: []const usize,
            sequence_len: usize,
            missed: usize,
            min_len: usize,
            max_len: usize,
        ) Self {
            const segment_count = sites.len + 1;
            const max_width = @min(missed +| 1, segment_count);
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

        fn next(self: *Self) ?Span {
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

noinline fn countFullByWidth(boundaries: []const usize, widths: usize, min_len: usize, max_len: usize) u64 {
    const segments = boundaries.len - 1;
    const spread = max_len - min_len;
    var count: u64 = 0;
    var width: usize = 1;
    while (width <= @min(widths, segments, max_len)) : (width += 1) {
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

pub const Specificity = enum {
    full,
    semi,
    none,
};

const SpanOptions = struct {
    specificity: Specificity,
    missed: usize,
    min_len: usize,
    max_len: usize,
    initiator_start: bool = false,
    mass: ?MassBounds = null,
};

pub fn initiatorStart(enabled: bool, sequence: []const u8) bool {
    return enabled and sequence.len >= 2 and sequence[0] == 'M';
}

pub fn startsProtein(start: usize, initiator_start: bool) bool {
    return start == 0 or (initiator_start and start == 1);
}

const SpanCursor = struct {
    sites: []const usize,
    sequence_len: usize,
    options: SpanOptions,
    start: usize = 0,
    sites_at_or_before_start: usize = 0,
    end: usize = 0,
    end_limit: usize = 0,
    next_site: usize = 0,
    first_site: usize = 0,
    every_end: bool = false,
    active: bool = false,

    fn init(sites: []const usize, sequence_len: usize, options: SpanOptions) SpanCursor {
        std.debug.assert(options.mass == null);
        return .{ .sites = sites, .sequence_len = sequence_len, .options = options };
    }

    fn next(self: *SpanCursor) ?Span {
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
            self.first_site = @max(self.first_site, self.sites_at_or_before_start);
            while (self.first_site < self.sites.len and self.sites[self.first_site] < range.first) self.first_site += 1;
            self.next_site = self.first_site;
            self.active = true;
            return true;
        }
        return false;
    }
};

fn countSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) u64 {
    std.debug.assert(options.mass == null);
    if (options.specificity == .none) return countEverySpan(sequence_len, options.min_len, options.max_len);
    return countBoundedSpans(sites, sequence_len, options);
}

noinline fn countBoundedSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) u64 {
    var count: u64 = 0;
    var at_or_before: usize = 0;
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
        count += ends;
    }
    return count;
}

fn countEverySpan(sequence_len: usize, min_len: usize, max_len: usize) u64 {
    const longest = @min(max_len, sequence_len);
    if (min_len > longest) return 0;
    const lengths: u128 = longest - min_len + 1;
    const first: u128 = sequence_len + 1 - min_len;
    const last: u128 = sequence_len + 1 - longest;
    return @intCast(lengths * (first + last) / 2);
}

const EndRange = struct {
    first: usize,
    last: usize,
    every_end: bool,
};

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
        const limit_index = std.math.add(usize, sites_at_or_before_start, options.missed) catch sites.len;
        if (limit_index < sites.len) last = sites[limit_index];
    }
    last = @min(last, start +| options.max_len);
    const first = start +| options.min_len;
    if (first > last) return null;
    return .{ .first = first, .last = last, .every_end = every_end };
}

const MassBounds = struct {
    running: []const u64,
    unknown: []const usize,
    min: u64,
    max: u64,
};

const MassSpanCursor = struct {
    scan: MassScan,
    range: MassScan.Range = undefined,
    end: usize = 1,
    next_boundary: usize = 0,
    active: bool = false,

    fn init(boundaries: []const usize, options: SpanOptions) MassSpanCursor {
        const bounds = massBounds(boundaries, options.mass);
        return .{ .scan = MassScan.init(boundaries, options, bounds) };
    }

    fn next(self: *MassSpanCursor) ?Span {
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

const MassStarts = struct {
    end: usize,
    first: usize,
    last: usize,
};

const MassEndCursor = struct {
    running: []const u64,
    unknown: []const usize,
    min_len: usize,
    max_len: usize,
    min: u64,
    max: u64,
    sequence_len: usize,
    end: usize,
    light: usize = 0,
    short: usize = 0,
    unknown_index: usize = 0,
    after_unknown: usize = 0,

    fn init(boundaries: []const usize, options: SpanOptions) MassEndCursor {
        const bounds = massBounds(boundaries, options.mass);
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

    fn next(self: *MassEndCursor) ?MassStarts {
        const running = self.running;
        while (self.end <= self.sequence_len) {
            const end = self.end;
            self.end += 1;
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

const MassSpanRun = struct {
    anchor: usize,
    by_start: bool,
    first: usize,
    last: usize,
};

const MassSiteCursor = struct {
    boundaries: []const usize,
    running: []const u64,
    unknown: []const usize,
    min_len: usize,
    max_len: usize,
    missed: usize,
    min: u64,
    max: u64,
    initiator: bool,
    start_index: usize = 0,
    initiator_next: bool = false,
    start_unknown: usize = 0,
    end_index: usize = 1,
    end: usize = 0,
    starts_low: usize = 0,
    starts_high: usize = 0,
    segment: usize = 0,
    in_end: bool = false,
    end_unknown: usize = 0,

    fn init(boundaries: []const usize, options: SpanOptions) MassSiteCursor {
        const bounds = massBounds(boundaries, options.mass);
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

    fn next(self: *MassSiteCursor) ?MassSpanRun {
        const boundaries = self.boundaries;
        const segments = boundaries.len - 1;
        const running = self.running;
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
            const high = @min(start +| self.max_len, known_end, boundaries[@min(segment +| self.missed +| 1, segments)]);
            if (low > high) continue;
            const base = running[start];
            if (running[high] < base +| self.min or running[low] > base +| self.max) continue;
            const first = lowerBound(running, low, high + 1, base +| self.min);
            const last = upperBound(running, first, high + 1, base +| self.max);
            if (first == last) continue;
            return .{ .anchor = start, .by_start = true, .first = first, .last = last - 1 };
        }
        while (true) {
            if (!self.in_end) {
                if (self.end_index > segments) return null;
                const index = self.end_index;
                self.end_index += 1;
                const end = boundaries[index];
                if (end < self.min_len) continue;
                while (self.end_unknown < self.unknown.len and self.unknown[self.end_unknown] < end) self.end_unknown += 1;
                const after_unknown = if (self.end_unknown > 0) self.unknown[self.end_unknown - 1] + 1 else 0;
                const reach_segment = index -| (self.missed +| 1);
                const low = @max(end -| self.max_len, after_unknown, boundaries[reach_segment]);
                const high = end - self.min_len;
                const top = running[end];
                if (low > high or top < self.min) continue;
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

fn countMassSpans(boundaries: []const usize, options: SpanOptions) u64 {
    const bounds = massBounds(boundaries, options.mass);
    return switch (options.specificity) {
        inline else => |specificity| countMassScan(specificity, MassScan.init(boundaries, options, bounds)),
    };
}

const MassWindowCursor = struct {
    boundaries: []const usize,
    widths: usize,
    min_len: usize,
    max_len: usize,
    bounds: MassBounds,
    initiator: bool,
    ends: MassWindowEnds = .{},
    segment: usize = 0,
    start: usize = 0,
    current_segment: usize = 0,
    current_start: usize = 0,
    end: usize = 1,
    last: usize = 0,

    fn init(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool, bounds: MassBounds) MassWindowCursor {
        _ = massBounds(boundaries, bounds);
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

    fn next(self: *MassWindowCursor) ?Span {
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

noinline fn countMassWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool, bounds: MassBounds) u64 {
    _ = massBounds(boundaries, bounds);
    const segments = boundaries.len - 1;
    const widths = @min(missed +| 1, segments);
    var ends: MassWindowEnds = .{};
    var count: u64 = 0;
    for (0..segments) |segment| {
        if (ends.ends(boundaries, widths, min_len, max_len, bounds, segment, boundaries[segment])) |range| {
            count += range[1] - range[0] + 1;
        }
        if (segment == 0 and initiatorAdds(initiator_start, boundaries[segments], boundaries[1])) {
            const range = ends.ends(boundaries, widths, min_len, max_len, bounds, 0, 1) orelse continue;
            count += range[1] - range[0] + 1;
        }
    }
    return count;
}

fn massBounds(boundaries: []const usize, window: ?MassBounds) MassBounds {
    const bounds = window.?;
    std.debug.assert(boundaries.len >= 2 and bounds.min <= bounds.max and bounds.running.len == boundaries[boundaries.len - 1] + 1);
    return bounds;
}

inline fn gallop(from: usize, end: usize, context: anytype) usize {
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

const RunningBelow = struct {
    running: []const u64,
    value: u64,
    inline fn holds(self: RunningBelow, index: usize) bool {
        return self.running[index] < self.value;
    }
};

const RunningAtMost = struct {
    running: []const u64,
    value: u64,
    inline fn holds(self: RunningAtMost, index: usize) bool {
        return self.running[index] <= self.value;
    }
};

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

const MassScan = struct {
    boundaries: []const usize,
    bounds: MassBounds,
    min_len: usize,
    max_len: usize,
    missed: usize,
    specificity: Specificity,
    initiator: bool,
    start: usize = 0,
    segment: usize = 0,
    unknown_index: usize = 0,
    first: usize = 0,
    last: usize = 0,
    first_boundary: usize = 0,
    last_boundary: usize = 0,

    const Range = struct {
        first: usize,
        last: usize,
        at_boundaries: bool,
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
                self.start = known_end + 1;
                continue;
            }
            const segment = self.segment;
            const at_boundary = boundaries[segment] == start or (self.initiator and start == 1);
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
                if (specificity == .semi) high = @min(high, boundaries[@min(segment +| self.missed +| 1, segments)]);
                const low = start + self.min_len;
                if (low > high) {
                    self.start += 1;
                    continue;
                }
                if (running[low] >= reach and running[high] <= limit) {
                    self.first = low;
                    self.last = high;
                    return .{ .first = low, .last = high, .at_boundaries = false, .segment = segment };
                }
                self.first = gallop(@max(self.first, low), high + 1, RunningBelow{ .running = running, .value = reach });
                if (self.first > high) {
                    self.start = if (high == known_end) known_end + 1 else start + 1;
                    continue;
                }
                const first = self.first;
                if (running[first] > limit) {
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

fn lowerBound(running: []const u64, from: usize, end: usize, value: u64) usize {
    var low = from;
    var high = end;
    while (low < high) {
        const middle = low + (high - low) / 2;
        if (running[middle] < value) low = middle + 1 else high = middle;
    }
    return low;
}

fn upperBound(running: []const u64, from: usize, end: usize, value: u64) usize {
    var low = from;
    var high = end;
    while (low < high) {
        const middle = low + (high - low) / 2;
        if (running[middle] <= value) low = middle + 1 else high = middle;
    }
    return low;
}

noinline fn countMassScan(comptime specificity: Specificity, initial: MassScan) u64 {
    var scan = initial;
    var count: u64 = 0;
    while (scan.nextFor(specificity, false)) |range| : (scan.start += 1) {
        count += range.last - range.first + 1;
    }
    return count;
}

const MassWindowEnds = struct {
    first: usize = 0,
    last: usize = 0,
    unknown_index: usize = 0,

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

// --- The digest job ---

pub const Format = enum {
    tsv,
    fasta,
    count,
    forms,
};

const Definition = definition.Definition;

pub const Summary = struct {
    records: u64 = 0,
    residues: u64 = 0,
    sites: u64 = 0,
    occurrences: u64 = 0,
    skipped: u64 = 0,
    rejected: u64 = 0,
    peptidoforms: u64 = 0,
    modifiable: u64 = 0,
    most_forms: u64 = 0,
};

pub const Spans = struct {
    allocator: std.mem.Allocator,
    definition: *const Definition,
    window: ?mass.Window,
    sites_found: Sites,
    finder: rules.SiteFinder,
    boundaries_buffer: std.ArrayList(usize) = .empty,
    end_boundaries: [2]usize = undefined,
    boundaries: []const usize = &.{},
    options: SpanOptions = undefined,
    running_buffer: std.ArrayList(mass.Mass) = .empty,
    unknown_buffer: std.ArrayList(usize) = .empty,
    residue_masses: [256]mass.Mass = @splat(0),
    residue_min: mass.Mass = 0,
    residue_max: mass.Mass = 0,
    heaviest_residue: mass.Mass = 0,
    length_limit: usize = std.math.maxInt(usize),

    pub const Sites = enum { all, bounding };

    pub fn init(allocator: std.mem.Allocator, set: *const Definition, sites_found: Sites) Spans {
        return initWindow(allocator, set, sites_found, set.mass);
    }

    pub fn initWindow(allocator: std.mem.Allocator, set: *const Definition, sites_found: Sites, window: ?mass.Window) Spans {
        var self = Spans{ .allocator = allocator, .definition = set, .window = window, .sites_found = sites_found, .finder = .init(set.rule.rule) };
        if (window) |bounds| {
            for (set.residue_masses.masses, 'A'..) |residue_mass, letter| self.residue_masses[letter] = residue_mass;
            self.heaviest_residue = std.mem.max(mass.Mass, &self.residue_masses);
            self.residue_min = bounds.min -| mass.WATER;
            self.residue_max = (bounds.max orelse std.math.maxInt(mass.Mass)) -| mass.WATER;
        }
        return self;
    }

    pub fn deinit(self: *Spans) void {
        self.boundaries_buffer.deinit(self.allocator);
        self.running_buffer.deinit(self.allocator);
        self.unknown_buffer.deinit(self.allocator);
    }

    pub fn prepare(self: *Spans, sequence: []const u8) error{ OutOfMemory, RecordTooLarge, ProteinTooHeavy }!void {
        if (sequence.len > MAX_RESIDUES) return error.RecordTooLarge;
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
            .max_len = @min(set.length.max orelse std.math.maxInt(usize), self.length_limit),
            .initiator_start = initiatorStart(set.initiator_met, sequence),
        };
        if (self.window != null) try self.prepareMasses(sequence);
    }

    fn prepareMasses(self: *Spans, sequence: []const u8) error{ OutOfMemory, ProteinTooHeavy }!void {
        try self.running_buffer.resize(self.allocator, sequence.len + 1);
        self.unknown_buffer.clearRetainingCapacity();
        const running = self.running_buffer.items;
        running[0] = 0;
        const heaviest = std.math.mul(mass.Mass, sequence.len, self.heaviest_residue) catch std.math.maxInt(mass.Mass);
        const sum = if (heaviest <= std.math.maxInt(mass.Mass) - mass.WATER)
            try self.sumMasses(sequence, running, false)
        else
            try self.sumMasses(sequence, running, true);
        if (sum > std.math.maxInt(mass.Mass) - mass.WATER) return error.ProteinTooHeavy;
        self.options.mass = .{ .running = running, .unknown = self.unknown_buffer.items, .min = self.residue_min, .max = self.residue_max };
    }

    inline fn sumMasses(self: *Spans, sequence: []const u8, running: []mass.Mass, comptime checked: bool) error{ OutOfMemory, ProteinTooHeavy }!mass.Mass {
        var sum: mass.Mass = 0;
        for (sequence, running[1..], 0..) |residue, *slot, position| {
            const residue_mass = self.residue_masses[residue];
            if (residue_mass == 0) {
                @branchHint(.unlikely);
                try self.unknown_buffer.append(self.allocator, position);
            }
            sum = if (checked) std.math.add(mass.Mass, sum, residue_mass) catch return error.ProteinTooHeavy else sum + residue_mass;
            slot.* = sum;
        }
        return sum;
    }

    pub fn peptideMass(self: *const Spans, span: Span) mass.Mass {
        const running = self.options.mass.?.running;
        return running[span.end] - running[span.start] + mass.WATER;
    }

    pub fn sites(self: *const Spans) []const usize {
        return self.boundaries[1 .. self.boundaries.len - 1];
    }

    fn sequenceLen(self: *const Spans) usize {
        return self.boundaries[self.boundaries.len - 1];
    }

    fn fullSpecificity(self: *const Spans) bool {
        return self.options.specificity == .full;
    }

    pub fn count(self: *const Spans) u64 {
        if (self.sequenceLen() == 0) return 0;
        const options = self.options;
        if (self.options.mass) |bounds| {
            if (self.fullSpecificity()) return countMassWindows(self.boundaries, options.missed, options.min_len, options.max_len, options.initiator_start, bounds);
            return countMassSpans(self.boundaries, self.options);
        }
        if (self.fullSpecificity()) return countFullSpans(self.boundaries, options.missed, options.min_len, options.max_len, options.initiator_start);
        return countSpans(self.sites(), self.sequenceLen(), self.options);
    }

    pub fn skipped(self: *const Spans) u64 {
        const bounds = self.options.mass orelse return 0;
        if (bounds.unknown.len == 0) return 0;
        var any_mass = bounds;
        any_mass.min = 0;
        any_mass.max = std.math.maxInt(u64);
        var known_options = self.options;
        known_options.mass = any_mass;
        var all_options = self.options;
        all_options.mass = null;
        const options = self.options;
        if (self.fullSpecificity()) {
            const all = countFullSpans(self.boundaries, options.missed, options.min_len, options.max_len, options.initiator_start);
            return all - countMassWindows(self.boundaries, options.missed, options.min_len, options.max_len, options.initiator_start, any_mass);
        }
        const all = countSpans(self.sites(), self.sequenceLen(), all_options);
        return all - countMassSpans(self.boundaries, known_options);
    }

    fn fullCursor(self: *const Spans) FullCursor {
        std.debug.assert(self.fullSpecificity() and self.options.mass == null and !self.options.initiator_start);
        return FullCursor.init(self.sites(), self.sequenceLen(), self.options.missed, self.options.min_len, self.options.max_len);
    }

    fn initiatorFullCursor(self: *const Spans) InitiatorFullCursor {
        std.debug.assert(self.fullSpecificity() and self.options.mass == null and self.options.initiator_start);
        return InitiatorFullCursor.init(self.sites(), self.sequenceLen(), self.options.missed, self.options.min_len, self.options.max_len);
    }

    fn massWindowCursor(self: *const Spans) MassWindowCursor {
        std.debug.assert(self.fullSpecificity() and self.options.mass != null);
        return MassWindowCursor.init(self.boundaries, self.options.missed, self.options.min_len, self.options.max_len, self.options.initiator_start, self.options.mass.?);
    }

    fn spanCursor(self: *const Spans) SpanCursor {
        return SpanCursor.init(self.sites(), self.sequenceLen(), self.options);
    }

    fn massSpanCursor(self: *const Spans) MassSpanCursor {
        return MassSpanCursor.init(self.boundaries, self.options);
    }

    pub fn cursor(self: *const Spans) Cursor {
        if (self.options.mass != null) {
            return if (self.fullSpecificity()) .{ .mass_windows = self.massWindowCursor() } else .{ .mass_spans = self.massSpanCursor() };
        }
        if (self.sequenceLen() == 0) return .{ .spans = SpanCursor.init(&.{}, 0, self.options) };
        if (!self.fullSpecificity()) return .{ .spans = self.spanCursor() };
        return if (self.options.initiator_start) .{ .initiator_full = self.initiatorFullCursor() } else .{ .full = self.fullCursor() };
    }

    pub inline fn forEach(self: *const Spans, visitor: anytype) !void {
        const running = self.options.mass.?.running;
        switch (self.options.specificity) {
            .full => {
                var windows = self.massWindowCursor();
                while (windows.next()) |span| try visitor.span(span.start, span.end, running[span.end] - running[span.start] + mass.WATER);
            },
            .none => {
                var ends = MassEndCursor.init(self.boundaries, self.options);
                while (ends.next()) |starts| {
                    const top = running[starts.end] + mass.WATER;
                    for (starts.first..starts.last + 1) |start| try visitor.span(start, starts.end, top - running[start]);
                }
            },
            .semi => {
                var runs = MassSiteCursor.init(self.boundaries, self.options);
                while (runs.next()) |site_run| {
                    if (site_run.by_start) {
                        const from = running[site_run.anchor];
                        for (site_run.first..site_run.last + 1) |end| try visitor.span(site_run.anchor, end, running[end] - from + mass.WATER);
                    } else {
                        const top = running[site_run.anchor] + mass.WATER;
                        for (site_run.first..site_run.last + 1) |start| try visitor.span(start, site_run.anchor, top - running[start]);
                    }
                }
            },
        }
    }
};

pub const Cursor = union(enum) {
    full: FullCursor,
    initiator_full: InitiatorFullCursor,
    spans: SpanCursor,
    mass_windows: MassWindowCursor,
    mass_spans: MassSpanCursor,

    pub fn next(self: *Cursor) ?Span {
        return switch (self.*) {
            inline else => |*inner| inner.next(),
        };
    }
};

fn checkFormat(set: *const Definition, format: Format) error{ ModificationsNeedForms, FixedModsWithoutMass }!void {
    const plan = &set.modifications;
    if (plan.isEmpty() or format == .forms or format == .count) return;
    if (!plan.onlyResidueFixed()) return error.ModificationsNeedForms;
    if (set.mass == null) return error.FixedModsWithoutMass;
}

pub const Request = struct {
    input: []const u8,
    definition: *const Definition,
    format: Format = .tsv,
};

pub fn run(allocator: std.mem.Allocator, io: std.Io, request: Request, writer: *std.Io.Writer, failure: *Failure) !Summary {
    try checkFormat(request.definition, request.format);
    var opened = try streams.openInput(allocator, io, request.input, 0, .strict, failure);
    defer opened.deinit();
    return runReader(allocator, &opened.reader, request.definition, request.format, writer) catch |err| {
        failure.* = opened.stopped(err == error.ProteinTooHeavy or err == error.RecordTooLarge or err == error.PeptideTooLong);
        return err;
    };
}

pub fn runReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    set: *const Definition,
    format: Format,
    writer: *std.Io.Writer,
) !Summary {
    try checkFormat(set, format);
    const modified = !set.modifications.onlyResidueFixed();
    if (format == .forms or (format == .count and modified)) return runForms(allocator, reader, set, format, writer);
    var spans = Spans.init(allocator, set, .all);
    defer spans.deinit();

    var counts: Summary = .{};
    var emitter = Emitter{ .format = format, .writer = writer, .counts = &counts, .set = set };

    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try addCounter(&counts.skipped, spans.skipped());

        if (format == .count) {
            try addCounter(&counts.occurrences, spans.count());
            continue;
        }

        try emitter.beginRecord(record);
        var cursor = spans.cursor();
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
) !Summary {
    if ((set.length.max orelse 0) > mods.MAX_PEPTIDE_LEN) return error.LengthAboveLimit;
    const plan = &set.modifications;
    if (format == .count and set.mass == null) {
        if (mods.Counter.init(allocator, plan, set.length.min)) |counter| return countForms(allocator, reader, set, counter, writer);
    }
    const window = set.mass orelse mass.Window{};
    const max = window.max orelse std.math.maxInt(mass.Mass);
    const bounds = plan.deltaBounds();
    var spans = Spans.initWindow(allocator, set, .all, .{
        .min = window.min -| bounds.up,
        .max = if (window.max) |limit| limit +| bounds.down else null,
    });
    spans.length_limit = mods.MAX_PEPTIDE_LEN;
    defer spans.deinit();
    var placer = mods.Placer.init(allocator, plan);
    defer placer.deinit();
    var counts: Summary = .{};
    var forms = FormWriter{ .writer = writer, .min = window.min, .max = max, .write = format == .forms, .set = set };
    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try addCounter(&counts.skipped, spans.skipped());
        try placer.prepare(record.sequence);
        if (forms.write) try forms.beginRecord(record);
        const protein_starts_after_initiator = spans.options.initiator_start;
        var cursor = spans.cursor();
        while (cursor.next()) |span| {
            try placer.select(.{
                .start = span.start,
                .end = span.end,
                .protein_n = startsProtein(span.start, protein_starts_after_initiator),
                .protein_c = span.end == record.sequence.len,
            });
            const base = spans.peptideMass(span);
            const found = if (forms.write) found: {
                forms.beginSpan(span, base);
                try placer.forEach(&forms);
                break :found forms.rows;
            } else try placer.countWithin(base, window.min, max);
            if (found == 0) continue;
            try addCounter(&counts.occurrences, 1);
            try addCounter(&counts.peptidoforms, found);
            if (placer.modifiable()) try addCounter(&counts.modifiable, 1);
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
    prefix_sums: mods.Counter,
    writer: *std.Io.Writer,
) !Summary {
    var spans = Spans.init(allocator, set, .all);
    spans.length_limit = mods.MAX_PEPTIDE_LEN;
    defer spans.deinit();
    var counter = prefix_sums;
    defer counter.deinit();
    var counts: Summary = .{};
    while (try reader.next()) |record| {
        if (!try prepareRecord(&counts, &spans, record)) continue;
        try counter.prepare(record.sequence);
        var cursor = spans.cursor();
        const forms = switch (cursor) {
            inline else => |*inner| try countRecordForms(&counter, inner, spans.options.initiator_start, record.sequence.len, &counts),
        };
        try addCounter(&counts.peptidoforms, forms);
    }
    try writeCount(writer, counts, set, true);
    return counts;
}

fn prepareRecord(counts: *Summary, spans: *Spans, record: fasta.Record) !bool {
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

noinline fn countRecordForms(counter: *mods.Counter, cursor: anytype, after_initiator: bool, len: usize, counts: *Summary) error{ CounterOverflow, PeptideTooLong }!u64 {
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
            .protein_n = startsProtein(span.start, after_initiator),
            .protein_c = span.end == len,
        });
        counts.occurrences += 1;
        forms = std.math.add(u64, forms, found.peptidoforms) catch return error.CounterOverflow;
        counts.modifiable += @intFromBool(found.modifiable);
        counts.most_forms = @max(counts.most_forms, found.peptidoforms);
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
    ordinal: tsv.NumberField = .{},
    identifier: []const u8 = "",
    span: Span = undefined,
    base: mass.Mass = 0,
    rows: u64 = 0,
    head_buffer: [256]u8 = undefined,
    head_len: usize = 0,

    fn beginRecord(self: *FormWriter, record: fasta.Record) !void {
        try tsv.checkField(record.identifier);
        self.ordinal.set(record.number);
        self.identifier = record.identifier;
    }

    fn beginSpan(self: *FormWriter, span: Span, base: mass.Mass) void {
        self.span = span;
        self.base = base;
        self.rows = 0;
        self.head_len = 0;
    }

    inline fn fillHead(self: *FormWriter) bool {
        if (self.head_len != 0) return true;
        const numbers = [_]usize{ self.span.start, self.span.end, self.span.missed };
        var needed = self.ordinal.len + self.identifier.len + 1;
        for (numbers) |value| needed += tsv.decimalLength(value) + 1;
        if (needed > self.head_buffer.len) return false;
        var at = tsv.put(&self.head_buffer, 0, self.ordinal.slice());
        at = tsv.put(&self.head_buffer, at, self.identifier);
        self.head_buffer[at] = '\t';
        at += 1;
        for (numbers) |value| {
            at = tsv.putDecimal(&self.head_buffer, at, value);
            self.head_buffer[at] = '\t';
            at += 1;
        }
        self.head_len = at;
        return true;
    }

    inline fn writeHead(self: *FormWriter) !void {
        if (self.fillHead()) return self.writer.writeAll(self.head_buffer[0..self.head_len]);
        try self.writer.writeAll(self.ordinal.slice());
        try self.writer.writeAll(self.identifier);
        try self.writer.writeByte('\t');
        for ([_]usize{ self.span.start, self.span.end, self.span.missed }) |value| try self.writer.print("{d}\t", .{value});
    }

    pub inline fn form(self: *FormWriter, placer: *mods.Placer, delta: mass.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        self.rows += 1;
        if (!self.write) return;
        if (!self.wrote_header) {
            @branchHint(.unlikely);
            try writeTableHead(self.writer, self.set, FORMS_HEADER);
            self.wrote_header = true;
        }
        if (self.fillHead()) {
            const bound = self.head_len + placer.formBound() + "\t".len + mass.MAX_DALTONS_TEXT + "\n".len;
            if (bound <= self.writer.buffer.len) {
                const out = try self.writer.writableSliceGreedy(bound);
                var at = tsv.put(out, 0, self.head_buffer[0..self.head_len]);
                at += placer.renderForm(out[at..]);
                out[at] = '\t';
                at += 1;
                at += mass.renderDaltons(@intCast(total), out[at..]);
                out[at] = '\n';
                self.writer.advance(at + 1);
                return;
            }
        }
        try self.writeHead();
        try placer.writeForm(self.writer);
        try self.writer.writeByte('\t');
        try mass.formatDaltons(@intCast(total), self.writer);
        try self.writer.writeByte('\n');
    }
};

pub fn addCounter(target: *u64, amount: u64) error{CounterOverflow}!void {
    target.* = std.math.add(u64, target.*, amount) catch return error.CounterOverflow;
}

const TSV_HEADER = "record\tidentifier\tstart\tend\tmissed\tpeptide\n";
const FORMS_HEADER = "record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n";

noinline fn writeTableHead(writer: *std.Io.Writer, set: *const Definition, header: []const u8) std.Io.Writer.Error!void {
    try definition.writeLine(set, writer);
    try writer.writeAll(header);
}

const Emitter = struct {
    format: Format,
    writer: *std.Io.Writer,
    counts: *Summary,
    set: *const Definition,
    ordinal: tsv.NumberField = .{},
    wrote_header: bool = false,

    fn beginRecord(self: *Emitter, record: fasta.Record) !void {
        if (self.format != .tsv) return;
        try tsv.checkField(record.identifier);
        self.ordinal.set(record.number);
    }

    noinline fn writeRecord(self: *Emitter, record: fasta.Record, cursor: anytype) !void {
        switch (self.format) {
            inline .tsv, .fasta => |format| try self.writeRows(format, record, cursor),
            .count, .forms => unreachable,
        }
    }

    fn writeRows(self: *Emitter, comptime format: Format, record: fasta.Record, cursor: anytype) !void {
        var rows: u64 = 0;
        const Step = @TypeOf(cursor.*);
        while (@call(.always_inline, Step.next, .{cursor})) |span| {
            const peptide = record.sequence[span.start..span.end];
            switch (format) {
                .tsv => {
                    if (!self.wrote_header) {
                        @branchHint(.unlikely);
                        try writeTableHead(self.writer, self.set, TSV_HEADER);
                        self.wrote_header = true;
                    }
                    const head = .{ self.ordinal.slice(), record.identifier, "\t" };
                    try tsv.writeRow(self.writer, 3, head, 3, .{ span.start, span.end, span.missed }, peptide);
                },
                .fasta => try tsv.writeRow(self.writer, 3, .{ ">", record.identifier, "\n" }, 0, .{}, peptide),
                .count, .forms => comptime unreachable,
            }
            rows += 1;
        }
        try addCounter(&self.counts.occurrences, rows);
    }
};

fn writeCount(writer: *std.Io.Writer, counts: Summary, set: *const Definition, with_forms: bool) !void {
    try writer.print("records={d}\tresidues={d}\tsites={d}\toccurrences={d}", .{
        counts.records,
        counts.residues,
        counts.sites,
        counts.occurrences,
    });
    if (set.mass != null or with_forms) try writer.print("\tskipped={d}", .{counts.skipped});
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (with_forms) try writer.print("\tpeptidoforms={d}\tmodifiable={d}\tmost_forms={d}", .{ counts.peptidoforms, counts.modifiable, counts.most_forms });
    try writer.writeAll("\n");
}

// --- Tests ---

test "[edge] - [spans]: the non-specific count is exact at the protein limit" {
    const every = SpanOptions{ .specificity = .none, .missed = 0, .min_len = 1, .max_len = std.math.maxInt(usize) };
    try std.testing.expectEqual(@as(u64, MAX_RESIDUES * (MAX_RESIDUES + 1) / 2), countSpans(&.{}, MAX_RESIDUES, every));
    try std.testing.expectEqual(@as(u64, 21), countSpans(&.{}, 10, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
    try std.testing.expectEqual(@as(u64, 0), countSpans(&.{}, 2, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
}

test "[failure] - [spans]: a protein over 2^32 - 1 residues is refused before it is read" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var spans = Spans.init(std.testing.allocator, &set, .all);
    defer spans.deinit();
    const residue = [_]u8{'A'};
    try std.testing.expectError(error.RecordTooLarge, spans.prepare(@as([*]const u8, &residue)[0 .. MAX_RESIDUES + 1]));
}

test "[edge] - [spans]: a protein whose residues and water weigh 2^64 - 1 nanodaltons passes, and one nanodalton more is refused" {
    const allocator = std.testing.allocator;
    var plain = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    defer plain.deinit();
    const count = 100;
    const largest = std.math.maxInt(mass.Mass) - mass.WATER;
    const rest = largest - plain.residue_masses.of('C');
    const per_a = rest / count;
    const remainder = rest % count;
    var sequence: [count + 1]u8 = @splat('A');
    sequence[count] = 'C';
    for ([_]u64{ 0, 1 }) |extra| {
        const a_delta = per_a - plain.residue_masses.of('A');
        const c_delta = remainder + extra;
        var declared_a: [48]u8 = undefined;
        var declared_c: [48]u8 = undefined;
        const a_text = try std.fmt.bufPrint(&declared_a, "[+{d}.{d:0>9}]@A", .{ a_delta / mass.PER_DALTON, a_delta % mass.PER_DALTON });
        const c_text = try std.fmt.bufPrint(&declared_c, "[+{d}.{d:0>9}]@C", .{ c_delta / mass.PER_DALTON, c_delta % mass.PER_DALTON });
        var set = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .mass = .{},
            .modifications = &.{ .{ .kind = .fixed, .text = a_text }, .{ .kind = .fixed, .text = c_text } },
        }, null);
        defer set.deinit();
        var spans = Spans.init(allocator, &set, .all);
        defer spans.deinit();
        if (extra == 0) try spans.prepare(&sequence) else try std.testing.expectError(error.ProteinTooHeavy, spans.prepare(&sequence));
    }
}

test "[failure] - [counts]: a job total past 2^64 - 1 fails as CounterOverflow, and one at it is exact" {
    var total: u64 = std.math.maxInt(u64) - 1;
    try addCounter(&total, 1);
    try std.testing.expectEqual(std.math.maxInt(u64), total);
    try std.testing.expectError(error.CounterOverflow, addCounter(&total, 1));
}

fn expectSameSpans(want: anytype, got: anytype) !void {
    var plain = want;
    var fast = got;
    while (plain.next()) |span| try std.testing.expectEqual(span, fast.next() orelse return error.MissingSpan);
    try std.testing.expect(fast.next() == null);
    try std.testing.expect(fast.next() == null);
}

test "[property] - [spans]: the full cursors and counters give the plain path's spans and count for every short site layout" {
    var boundaries: [10]usize = undefined;
    for (0..9) |length| {
        for (0..@as(usize, 1) << @intCast(length -| 1)) |layout| {
            var segments: usize = 1;
            boundaries[0] = 0;
            for (1..@max(length, 1)) |site| {
                if (layout >> @intCast(site - 1) & 1 == 0) continue;
                boundaries[segments] = site;
                segments += 1;
            }
            boundaries[segments] = length;
            const protein = boundaries[0 .. segments + 1];
            const sites = protein[1..segments];
            for ([_]bool{ false, true }) |initiator| for ([_]usize{ 0, 1, 2, 6, 7, 8, std.math.maxInt(usize) }) |missed| for (1..10) |min_len| for (min_len..11) |bound| {
                const max_len = if (bound == 10) std.math.maxInt(usize) else bound;
                const full = SpanOptions{ .specificity = .full, .missed = missed, .min_len = min_len, .max_len = max_len, .initiator_start = initiator };
                const plain = SpanCursor.init(sites, length, full);
                if (initiator) {
                    try expectSameSpans(plain, InitiatorFullCursor.init(sites, length, missed, min_len, max_len));
                } else try expectSameSpans(plain, FullCursor.init(sites, length, missed, min_len, max_len));
                try std.testing.expectEqual(countBoundedSpans(sites, length, full), countFullSpans(protein, missed, min_len, max_len, initiator));
                var every = full;
                every.specificity = .none;
                try std.testing.expectEqual(countBoundedSpans(sites, length, every), countEverySpan(length, min_len, max_len));
            };
        }
    }
}

test "[property] - [mass spans]: the mass window paths and run cursors give the plain mass path's spans and count" {
    var prng = std.Random.DefaultPrng.init(0x6a12);
    const random = prng.random();
    var running: [61]u64 = undefined;
    var unknown: [60]usize = undefined;
    var boundaries: [61]usize = undefined;
    for (0..6000) |round| {
        const length = 1 + random.uintLessThan(usize, 60);
        const density = 1 + random.uintLessThan(usize, 8);
        var unknowns: usize = 0;
        var segments: usize = 1;
        boundaries[0] = 0;
        running[0] = 0;
        for (1..length + 1) |end| {
            const residue: u64 = if (round % 4 == 0 and random.uintLessThan(u8, 12) == 0) 0 else 1 + random.uintLessThan(u64, 4);
            if (residue == 0) {
                unknown[unknowns] = end - 1;
                unknowns += 1;
            }
            running[end] = running[end - 1] + residue;
            if (end == length or random.uintLessThan(usize, density) != 0) continue;
            boundaries[segments] = end;
            segments += 1;
        }
        boundaries[segments] = length;
        const protein = boundaries[0 .. segments + 1];
        const low = random.uintLessThan(u64, running[length] + 2);
        const min_len = 1 + random.uintLessThan(usize, 4);
        const options = SpanOptions{
            .specificity = ([_]Specificity{ .full, .semi, .none })[round % 3],
            .missed = ([_]usize{ 0, 1, 2, std.math.maxInt(usize) })[random.uintLessThan(usize, 4)],
            .min_len = min_len,
            .max_len = if (random.boolean()) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 20),
            .initiator_start = random.boolean(),
            .mass = .{ .running = running[0 .. length + 1], .unknown = unknown[0..unknowns], .min = low, .max = if (random.boolean()) std.math.maxInt(u64) else low + random.uintLessThan(u64, 12) },
        };
        var plain = MassSpanCursor.init(protein, options);
        var count: u64 = 0;
        while (plain.next()) |_| count += 1;
        try std.testing.expectEqual(count, countMassSpans(protein, options));
        var fast: u64 = 0;
        switch (options.specificity) {
            .full => {
                try expectSameSpans(MassSpanCursor.init(protein, options), MassWindowCursor.init(protein, options.missed, min_len, options.max_len, options.initiator_start, options.mass.?));
                fast = countMassWindows(protein, options.missed, min_len, options.max_len, options.initiator_start, options.mass.?);
            },
            .semi => {
                var runs = MassSiteCursor.init(protein, options);
                while (runs.next()) |site_run| fast += site_run.last + 1 - site_run.first;
            },
            .none => {
                var ends = MassEndCursor.init(protein, options);
                while (ends.next()) |starts| fast += starts.last + 1 - starts.first;
            },
        }
        try std.testing.expectEqual(count, fast);
    }
}

test "[edge] - [spans]: the full cursor and counter keep spans at the protein limit" {
    const limit = MAX_RESIDUES;
    const sites = [_]usize{ limit - 3, limit - 1 };
    const cases = [_]struct { min: usize, max: usize, expected: []const Span }{
        .{ .min = 2, .max = 2, .expected = &.{.{ .start = limit - 3, .end = limit - 1, .missed = 0 }} },
        .{ .min = limit, .max = limit, .expected = &.{.{ .start = 0, .end = limit, .missed = 2 }} },
        .{ .min = limit - 2, .max = limit - 1, .expected = &.{.{ .start = 0, .end = limit - 1, .missed = 1 }} },
    };
    for (cases) |case| {
        var cursor = FullCursor.init(&sites, limit, limit, case.min, case.max);
        for (case.expected) |expected| try std.testing.expectEqual(expected, cursor.next() orelse return error.MissingSpan);
        try std.testing.expect(cursor.next() == null);
        try std.testing.expectEqual(case.expected.len, countFullSpans(&.{ 0, sites[0], sites[1], limit }, limit, case.min, case.max, false));
    }
}
