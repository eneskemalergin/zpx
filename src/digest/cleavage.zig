//! Finds cleavage sites, and enumerates and counts a protein's spans under a digest's limits.

const std = @import("std");

const fasta = @import("../fasta.zig");
const rules = @import("../rules.zig");

pub const Error = error{
    InvalidLength,
    InvalidMass,
    InputTooLarge,
    CounterOverflow,
};

pub const Window = struct {
    start: usize,
    end: usize,
    missed: usize,
};

pub fn checkLengths(min_len: usize, max_len: usize) error{InvalidLength}!void {
    if (min_len == 0 or min_len > max_len) return error.InvalidLength;
}

pub const WindowCursor = WindowCursorOf(false);

pub const InitiatorWindowCursor = WindowCursorOf(true);

pub fn countBoundaryWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool) Error!usize {
    try checkLengths(min_len, max_len);
    std.debug.assert(boundaries.len >= 2);
    const segments = boundaries.len - 1;
    var count = countWindowsByWidth(boundaries, missed +| 1, min_len, max_len);
    if (initiatorAdds(initiator_start, boundaries[segments], boundaries[1])) {
        for (boundaries[1 .. 1 + @min(missed +| 1, segments)]) |end| {
            count += @intFromBool(end - 1 -% min_len <= max_len - min_len);
        }
    }
    return count;
}

fn maxWidth(missed: usize, segment_count: usize) usize {
    if (missed == std.math.maxInt(usize)) return segment_count;
    return @min(std.math.add(usize, missed, 1) catch segment_count, segment_count);
}

fn initiatorAdds(initiator_start: bool, sequence_len: usize, first_site: ?usize) bool {
    return initiator_start and sequence_len >= 2 and first_site != 1;
}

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
        first_start: if (with_initiator) usize else void = if (with_initiator) 0 else {},
        initiator: if (with_initiator) bool else void = if (with_initiator) false else {},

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

noinline fn countWindowsByWidth(boundaries: []const usize, widths: usize, min_len: usize, max_len: usize) usize {
    const segments = boundaries.len - 1;
    // `len - min_len <= spread` holds exactly when `min_len <= len <= max_len`, by unsigned wraparound.
    const spread = max_len - min_len;
    var count: usize = 0;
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

pub const SpanOptions = struct {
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

pub const SpanCursor = struct {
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

    pub fn init(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!SpanCursor {
        try checkLengths(options.min_len, options.max_len);
        if (options.mass != null) return error.InvalidMass;
        return .{ .sites = sites, .sequence_len = sequence_len, .options = options };
    }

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
            self.first_site = @max(self.first_site, self.sites_at_or_before_start);
            while (self.first_site < self.sites.len and self.sites[self.first_site] < range.first) self.first_site += 1;
            self.next_site = self.first_site;
            self.active = true;
            return true;
        }
        return false;
    }
};

pub fn countSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!usize {
    try checkLengths(options.min_len, options.max_len);
    if (options.mass != null) return error.InvalidMass;
    if (options.specificity == .none) return countEverySpan(sequence_len, options.min_len, options.max_len);
    return countBoundedSpans(sites, sequence_len, options);
}

noinline fn countBoundedSpans(sites: []const usize, sequence_len: usize, options: SpanOptions) Error!usize {
    try checkLengths(options.min_len, options.max_len);
    var count: usize = 0;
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
        count = std.math.add(usize, count, ends) catch return error.CounterOverflow;
    }
    return count;
}

fn countEverySpan(sequence_len: usize, min_len: usize, max_len: usize) Error!usize {
    const longest = @min(max_len, sequence_len);
    if (min_len > longest) return 0;
    const lengths: u128 = longest - min_len + 1;
    const first: u128 = sequence_len + 1 - min_len;
    const last: u128 = sequence_len + 1 - longest;
    return std.math.cast(usize, lengths * (first + last) / 2) orelse error.CounterOverflow;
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

pub const MassBounds = struct {
    running: []const u64,
    unknown: []const usize,
    min: u64,
    max: u64,
};

pub const MassSpanCursor = struct {
    scan: MassScan,
    range: MassScan.Range = undefined,
    end: usize = 1,
    next_boundary: usize = 0,
    active: bool = false,

    pub fn init(boundaries: []const usize, options: SpanOptions) Error!MassSpanCursor {
        const bounds = try checkMassOptions(boundaries, options);
        return .{ .scan = MassScan.init(boundaries, options, bounds) };
    }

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

pub const MassStarts = struct {
    end: usize,
    first: usize,
    last: usize,
};

pub const MassEndCursor = struct {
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

pub const MassSpanRun = struct {
    anchor: usize,
    by_start: bool,
    first: usize,
    last: usize,
};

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

pub fn countMassSpans(boundaries: []const usize, options: SpanOptions) Error!usize {
    const bounds = try checkMassOptions(boundaries, options);
    return switch (options.specificity) {
        inline else => |specificity| countMassScan(specificity, MassScan.init(boundaries, options, bounds)),
    };
}

pub const MassWindowCursor = struct {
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

pub noinline fn countMassWindows(boundaries: []const usize, missed: usize, min_len: usize, max_len: usize, initiator_start: bool, bounds: MassBounds) Error!usize {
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

fn checkMassOptions(boundaries: []const usize, options: SpanOptions) Error!MassBounds {
    try checkLengths(options.min_len, options.max_len);
    std.debug.assert(boundaries.len >= 2);
    const bounds = options.mass orelse return error.InvalidMass;
    if (bounds.min > bounds.max or bounds.running.len != boundaries[boundaries.len - 1] +| 1) return error.InvalidMass;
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

// The scan is a local, so its state stays in registers.
noinline fn countMassScan(comptime specificity: Specificity, initial: MassScan) Error!usize {
    var scan = initial;
    var count: usize = 0;
    while (scan.nextFor(specificity, false)) |range| : (scan.start += 1) {
        count = std.math.add(usize, count, range.last - range.first + 1) catch return error.CounterOverflow;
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

test "[edge] - [spans]: the non-specific count is exact near the limit and reports overflow" {
    const every = SpanOptions{ .specificity = .none, .missed = 0, .min_len = 1, .max_len = std.math.maxInt(usize) };
    try std.testing.expectEqual(@as(usize, (1 << 63) + (1 << 31)), try countSpans(&.{}, 1 << 32, every));
    try std.testing.expectError(error.CounterOverflow, countSpans(&.{}, std.math.maxInt(usize) - 1, every));
    try std.testing.expectEqual(@as(usize, 21), try countSpans(&.{}, 10, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
    try std.testing.expectEqual(@as(usize, 0), try countSpans(&.{}, 2, .{ .specificity = .none, .missed = 0, .min_len = 3, .max_len = 5 }));
}
