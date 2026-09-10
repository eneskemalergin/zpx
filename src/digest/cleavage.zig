//! Finds cleavage sites and peptide windows for a digest.

const std = @import("std");

const rules = @import("rules");

const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);

pub const Error = error{
    InvalidLength,
    InputTooLarge,
    CountOverflow,
};

/// Writes sorted internal cleavage sites for normalized uppercase `sequence`.
///
/// The caller supplies `out.len >= sequence.len`; capacity is not checked here.
/// The last residue never produces a site.
pub fn findSites(resolved: rules.Profile, sequence: []const u8, out: []usize) usize {
    return switch (resolved.rule) {
        .scan => |rule| switch (rule) {
            .lysc => findSitesSimdResidue(sequence, 'K', out),
            .trypsin_p => findSitesSimdKr(sequence, out),
            .expasy_trypsin => findSitesExpasyTrypsin(sequence, out),
        },
        .residue => |rule| findSitesResidue(rule, sequence, out),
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

            const width = self.width;
            const segment = self.segment;
            if (width == width_limit) {
                self.segment += 1;
                self.width = 1;
            } else {
                self.width += 1;
            }

            const end_segment = segment + width;
            const start = if (segment == 0) 0 else self.sites[segment - 1];
            const end = if (end_segment == self.segment_count)
                self.sequence_len
            else
                self.sites[end_segment - 1];
            const length = end - start;
            if (length < self.min_len or length > self.max_len) continue;

            return .{ .start = start, .end = end, .missed = width - 1 };
        }
        return null;
    }
};

/// Counts accepted windows without formatting or retaining peptide bytes.
///
/// The caller supplies strictly increasing sites with `1 <= site < sequence_len`.
/// Site order and bounds are not validated.
pub fn countAcceptedWindows(
    sites: []const usize,
    sequence_len: usize,
    missed: usize,
    min_len: usize,
    max_len: usize,
) Error!usize {
    if (min_len == 0 or min_len > max_len) return error.InvalidLength;
    if (sequence_len == 0) return 0;
    const segment_count = std.math.add(usize, sites.len, 1) catch
        return error.InputTooLarge;
    const max_width = if (missed == std.math.maxInt(usize))
        segment_count
    else
        @min(std.math.add(usize, missed, 1) catch segment_count, segment_count);

    var count: usize = 0;
    var segment: usize = 0;
    while (segment < segment_count) : (segment += 1) {
        const start = if (segment == 0) 0 else sites[segment - 1];
        var width: usize = 1;
        const remaining = segment_count - segment;
        while (width <= max_width and width <= remaining) {
            const end_segment = segment + width;
            const end = if (end_segment == segment_count)
                sequence_len
            else
                sites[end_segment - 1];
            const length = end - start;
            if (length >= min_len and length <= max_len) {
                count = std.math.add(usize, count, 1) catch return error.CountOverflow;
            }
            if (width == max_width or width == remaining) break;
            width += 1;
        }
    }
    return count;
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

fn findSitesExpasyTrypsin(sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var index: usize = 0;
    while (index < sequence.len) : (index += 1) {
        const residue = sequence[index];
        var cut = false;
        if ((residue == 'K' or residue == 'R') and index + 1 < sequence.len) {
            cut = sequence[index + 1] != 'P';
        }
        if (!cut and index > 0 and index + 1 < sequence.len) {
            cut = (residue == 'K' and sequence[index - 1] == 'W' and sequence[index + 1] == 'P') or
                (residue == 'R' and sequence[index - 1] == 'M' and sequence[index + 1] == 'P');
        }
        if (!cut) continue;
        const site = index + 1;
        if (site < sequence.len) {
            out[count] = site;
            count += 1;
        }
    }
    return count;
}

fn findSitesResidue(rule: rules.ResidueRule, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var index: usize = 0;
    while (index < sequence.len) : (index += 1) {
        if (!rule.cut_after.contains(sequence[index])) continue;
        const site = index + 1;
        if (site >= sequence.len or rule.restrict_next.contains(sequence[site])) continue;
        out[count] = site;
        count += 1;
    }
    return count;
}
