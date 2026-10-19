//! Compares two cleavage rules on protein sequences: the bonds where exactly one of them cuts.

const std = @import("std");

const fasta = @import("fasta");
const output = @import("output");
const rules = @import("rules");
const cleavage = @import("cleavage");
const digest = @import("digest");

pub const Format = enum {
    tsv,
    count,
};

/// Counts from one complete input scan.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    first_sites: usize = 0,
    second_sites: usize = 0,
    /// Bonds only the first rule cuts.
    first_only: usize = 0,
    /// Bonds only the second rule cuts.
    second_only: usize = 0,
};

/// Residues shown on each side of a differing bond.
pub const CONTEXT_WIDTH = 4;

/// A bond where exactly one rule cuts.
pub const Difference = struct {
    bond: usize,
    /// True when the first rule cuts it, false when the second does.
    first: bool,
};

/// The differing bonds of one protein in increasing order, from both rules' sorted sites.
pub const Differences = struct {
    first: []const usize,
    second: []const usize,
    i: usize = 0,
    j: usize = 0,

    pub fn next(self: *Differences) ?Difference {
        while (true) {
            const a = if (self.i < self.first.len) self.first[self.i] else std.math.maxInt(usize);
            const b = if (self.j < self.second.len) self.second[self.j] else std.math.maxInt(usize);
            if (a == b) {
                if (a == std.math.maxInt(usize)) return null;
                self.i += 1;
                self.j += 1;
                continue;
            }
            if (a < b) {
                self.i += 1;
                return .{ .bond = a, .first = true };
            }
            self.j += 1;
            return .{ .bond = b, .first = false };
        }
    }
};

/// Scans records from a caller-owned FASTA reader and writes the differing bonds or their counts.
/// Memory holds one protein's sites for each rule. On failure, `writer` may hold partial output,
/// which the caller must discard.
pub fn compareReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    first: rules.Profile,
    second: rules.Profile,
    format: Format,
    writer: *std.Io.Writer,
) !Counts {
    // Each differing bond names the rule that cuts it.
    if (std.mem.eql(u8, first.canonical_id, second.canonical_id)) return error.SameRuleNames;
    var first_sites: std.ArrayList(usize) = .empty;
    defer first_sites.deinit(allocator);
    var second_sites: std.ArrayList(usize) = .empty;
    defer second_sites.deinit(allocator);

    const first_finder = cleavage.SiteFinder.init(first.rule);
    const second_finder = cleavage.SiteFinder.init(second.rule);
    var counts: Counts = .{};
    var wrote_header = false;
    while (try reader.next()) |record| {
        try digest.addCounter(&counts.records, 1);
        try digest.addCounter(&counts.residues, record.sequence.len);
        const sequence = record.sequence;
        if (sequence.len == 0) continue;
        try first_sites.resize(allocator, sequence.len);
        try second_sites.resize(allocator, sequence.len);
        const a = first_finder.find(sequence, first_sites.items);
        const b = second_finder.find(sequence, second_sites.items);
        try digest.addCounter(&counts.first_sites, a);
        try digest.addCounter(&counts.second_sites, b);

        var differences = Differences{ .first = first_sites.items[0..a], .second = second_sites.items[0..b] };
        if (format == .tsv) try output.checkField(record.identifier);
        while (differences.next()) |difference| {
            try digest.addCounter(if (difference.first) &counts.first_only else &counts.second_only, 1);
            if (format != .tsv) continue;
            if (!wrote_header) {
                try writer.writeAll("record\tidentifier\tbond\tcut_by\tcontext\n");
                wrote_header = true;
            }
            const bond = difference.bond;
            const left = sequence[bond -| CONTEXT_WIDTH..bond];
            const right = sequence[bond..@min(sequence.len, bond + CONTEXT_WIDTH)];
            const rule = if (difference.first) first.canonical_id else second.canonical_id;
            try writer.print("{d}\t{s}\t{d}\t{s}\t{s}|{s}\n", .{ record.ordinal, record.identifier, bond, rule, left, right });
        }
    }
    if (format == .count) {
        try writer.print("records={d}\tresidues={d}\tfirst_sites={d}\tsecond_sites={d}\tfirst_only={d}\tsecond_only={d}\n", .{
            counts.records,      counts.residues,   counts.first_sites,
            counts.second_sites, counts.first_only, counts.second_only,
        });
    }
    return counts;
}

// --- Tests ---

test "[unit] - [rule comparison]: yields the bonds in one site list only, in order" {
    var differences = Differences{ .first = &.{ 2, 5, 9, 12 }, .second = &.{ 3, 5, 12, 14 } };
    const expected = [_]Difference{
        .{ .bond = 2, .first = true },
        .{ .bond = 3, .first = false },
        .{ .bond = 9, .first = true },
        .{ .bond = 14, .first = false },
    };
    for (expected) |difference| try std.testing.expectEqual(difference, differences.next().?);
    try std.testing.expect(differences.next() == null);
    var none = Differences{ .first = &.{}, .second = &.{} };
    try std.testing.expect(none.next() == null);
}
