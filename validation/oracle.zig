//! A plain second implementation of what zpx computes, written from the definitions and sharing
//! no code with zpx, so that whole proteomes can be compared with it byte for byte. It holds the
//! input in memory and enumerates; nothing here is fast on purpose.
//!
//! usage: oracle count FASTA full|semi|none MISSED MIN MAX [initiator]
//!        oracle forms FASTA MISSED MIN MAX MAX_VARIABLE
//!        oracle formcount FASTA MISSED MIN MAX MAX_VARIABLE
//!        oracle decoys FASTA [keep]
//!
//! - `count` writes the line of `zpx digest --digest trypsin --format count`.
//! - `forms` writes the rows of `zpx digest --digest trypsin --format forms` with Carbamidomethyl
//!   fixed on C and, variable, Oxidation on M, Phospho on S, T, and Y, Acetyl on the protein
//!   N-terminus, and Gln->pyro-Glu on an N-terminal Q.
//! - `formcount` writes the number of peptidoforms with Oxidation on M and Phospho on S, T, and
//!   Y variable and nothing fixed, the `peptidoforms` of that digest's count line.
//! - `decoys` writes `zpx decoy --order targets-first`, with `keep` under `--keep-initiator`.
//!
//! The rule is Expasy's trypsin: after K or R unless P follows, and also in WKP and MRP. MIN and
//! MAX bound the peptide length; MAX 0 means unbounded.

const std = @import("std");

const Record = struct { identifier: []const u8, description: []const u8, sequence: []const u8 };

/// Counts of each element in a composition; a modification's may be negative.
const Formula = struct { c: i64 = 0, h: i64 = 0, n: i64 = 0, o: i64 = 0, s: i64 = 0, p: i64 = 0, se: i64 = 0 };

// AME2020 monoisotopic masses in picodaltons.
const H = 1_007_825_031_898;
const C = 12_000_000_000_000;
const N = 14_003_074_004_251;
const O = 15_994_914_619_257;
const S = 31_972_071_173_540;
const P = 30_973_761_997_680;
const SE = 79_916_521_761_000;

/// A composition's mass in nanodaltons, rounded once, halves away from zero.
fn nanodaltons(f: Formula) i64 {
    const pico = f.c * C + f.h * H + f.n * N + f.o * O + f.s * S + f.p * P + f.se * SE;
    return if (pico >= 0) @divTrunc(pico + 500, 1000) else -@divTrunc(-pico + 500, 1000);
}

/// A residue's composition, or null for a letter without one: B, J, X, and Z.
fn residue(letter: u8) ?Formula {
    return switch (letter) {
        'G' => .{ .c = 2, .h = 3, .n = 1, .o = 1 },
        'A' => .{ .c = 3, .h = 5, .n = 1, .o = 1 },
        'S' => .{ .c = 3, .h = 5, .n = 1, .o = 2 },
        'P' => .{ .c = 5, .h = 7, .n = 1, .o = 1 },
        'V' => .{ .c = 5, .h = 9, .n = 1, .o = 1 },
        'T' => .{ .c = 4, .h = 7, .n = 1, .o = 2 },
        'C' => .{ .c = 3, .h = 5, .n = 1, .o = 1, .s = 1 },
        'L', 'I' => .{ .c = 6, .h = 11, .n = 1, .o = 1 },
        'N' => .{ .c = 4, .h = 6, .n = 2, .o = 2 },
        'D' => .{ .c = 4, .h = 5, .n = 1, .o = 3 },
        'Q' => .{ .c = 5, .h = 8, .n = 2, .o = 2 },
        'K' => .{ .c = 6, .h = 12, .n = 2, .o = 1 },
        'E' => .{ .c = 5, .h = 7, .n = 1, .o = 3 },
        'M' => .{ .c = 5, .h = 9, .n = 1, .o = 1, .s = 1 },
        'H' => .{ .c = 6, .h = 7, .n = 3, .o = 1 },
        'F' => .{ .c = 9, .h = 9, .n = 1, .o = 1 },
        'R' => .{ .c = 6, .h = 12, .n = 4, .o = 1 },
        'Y' => .{ .c = 9, .h = 9, .n = 1, .o = 2 },
        'W' => .{ .c = 11, .h = 10, .n = 2, .o = 1 },
        'U' => .{ .c = 3, .h = 5, .n = 1, .o = 1, .se = 1 },
        'O' => .{ .c = 12, .h = 19, .n = 3, .o = 2 },
        else => null,
    };
}

const WATER: Formula = .{ .h = 2, .o = 1 };
const CARBAMIDOMETHYL: Formula = .{ .c = 2, .h = 3, .n = 1, .o = 1 };

/// A variable modification of `forms`, in declaration order.
const Variable = enum(u8) {
    oxidation,
    phospho,
    acetyl,
    pyro_glu,

    fn name(self: Variable) []const u8 {
        return switch (self) {
            .oxidation => "Oxidation",
            .phospho => "Phospho",
            .acetyl => "Acetyl",
            .pyro_glu => "Gln->pyro-Glu",
        };
    }

    fn formula(self: Variable) Formula {
        return switch (self) {
            .oxidation => .{ .o = 1 },
            .phospho => .{ .h = 1, .o = 3, .p = 1 },
            .acetyl => .{ .c = 2, .h = 2, .o = 1 },
            .pyro_glu => .{ .h = -3, .n = -1 },
        };
    }

    /// Whether the modification may sit on `slot` of `peptide`: slot 0 is the N-terminal group
    /// and slot `i + 1` residue `i`.
    fn fits(self: Variable, slot: usize, peptide: []const u8, protein_start: bool) bool {
        const on_residue = slot >= 1 and slot <= peptide.len;
        return switch (self) {
            .oxidation => on_residue and peptide[slot - 1] == 'M',
            .phospho => on_residue and (peptide[slot - 1] == 'S' or peptide[slot - 1] == 'T' or peptide[slot - 1] == 'Y'),
            .acetyl => slot == 0 and protein_start,
            .pyro_glu => slot == 1 and peptide[0] == 'Q',
        };
    }
};

/// One modification placed on one slot.
const Mark = struct { slot: usize, variable: Variable };

pub fn main(init: std.process.Init) !void {
    const arena = init.arena.allocator();
    const args = try init.minimal.args.toSlice(arena);
    if (args.len < 3) return usage();
    var buffer: [1 << 16]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    const out = &stdout.interface;
    const records = try read(arena, init.io, args[2]);

    const mode = args[1];
    if (std.mem.eql(u8, mode, "decoys")) {
        if (args.len > 4 or (args.len == 4 and !std.mem.eql(u8, args[3], "keep"))) return usage();
        try decoys(arena, out, records, args.len == 4);
    } else if (std.mem.eql(u8, mode, "count")) {
        if (args.len != 7 and args.len != 8) return usage();
        if (args.len == 8 and !std.mem.eql(u8, args[7], "initiator")) return usage();
        const limits = try Limits.parse(args[4..7]);
        try count(arena, out, records, args[3], limits, args.len == 8);
    } else if (std.mem.eql(u8, mode, "forms") or std.mem.eql(u8, mode, "formcount")) {
        if (args.len != 7) return usage();
        const limits = try Limits.parse(args[3..6]);
        const max_variable = try std.fmt.parseInt(usize, args[6], 10);
        if (mode.len == 5) try forms(arena, out, records, limits, max_variable) else try formCount(arena, out, records, limits, max_variable);
    } else return usage();
    try out.flush();
}

fn usage() error{Usage} {
    std.debug.print("usage: oracle count|forms|formcount|decoys FASTA ...; see the head of oracle.zig\n", .{});
    return error.Usage;
}

const Limits = struct {
    missed: usize,
    min: usize,
    max: usize,

    fn parse(args: []const []const u8) !Limits {
        const max = try std.fmt.parseInt(usize, args[2], 10);
        return .{
            .missed = try std.fmt.parseInt(usize, args[0], 10),
            .min = try std.fmt.parseInt(usize, args[1], 10),
            .max = if (max == 0) std.math.maxInt(usize) else max,
        };
    }

    fn admits(self: Limits, length: usize) bool {
        return length >= self.min and length <= self.max;
    }
};

/// Every record of a FASTA file: the identifier up to the first blank of its header, the rest of
/// the header as its description, and the letters of its sequence lines in uppercase.
fn read(arena: std.mem.Allocator, io: std.Io, path: []const u8) ![]const Record {
    const file = try std.Io.Dir.cwd().openFile(io, path, .{});
    defer file.close(io);
    var buffer: [1 << 16]u8 = undefined;
    var reader = std.Io.File.readerStreaming(file, io, &buffer);
    const text = try reader.interface.allocRemaining(arena, .limited(4 << 30));

    var residues: std.ArrayList(u8) = try .initCapacity(arena, text.len);
    const Head = struct { identifier: []const u8, description: []const u8, start: usize, end: usize };
    var heads: std.ArrayList(Head) = .empty;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (line.len > 0 and line[0] == '>') {
            if (heads.items.len > 0) heads.items[heads.items.len - 1].end = residues.items.len;
            const header = line[1..];
            const blank = std.mem.indexOfAny(u8, header, " \t") orelse header.len;
            try heads.append(arena, .{
                .identifier = header[0..blank],
                .description = std.mem.trim(u8, header[blank..], " \t"),
                .start = residues.items.len,
                .end = residues.items.len,
            });
        } else for (line) |byte| {
            if (std.ascii.isAlphabetic(byte)) residues.appendAssumeCapacity(std.ascii.toUpper(byte));
        }
    }
    if (heads.items.len > 0) heads.items[heads.items.len - 1].end = residues.items.len;

    const records = try arena.alloc(Record, heads.items.len);
    for (records, heads.items) |*record, head| record.* = .{
        .identifier = head.identifier,
        .description = head.description,
        .sequence = residues.items[head.start..head.end],
    };
    return records;
}

/// The boundaries of a protein: 0, each internal cleavage site, and its length.
fn boundaries(arena: std.mem.Allocator, sequence: []const u8) ![]const usize {
    var bounds: std.ArrayList(usize) = .empty;
    try bounds.append(arena, 0);
    for (sequence, 0..) |letter, at| {
        if (at + 1 >= sequence.len) break;
        const next = sequence[at + 1];
        const before = if (at > 0) sequence[at - 1] else 0;
        const cuts = switch (letter) {
            'K' => next != 'P' or before == 'W',
            'R' => next != 'P' or before == 'M',
            else => false,
        };
        if (cuts) try bounds.append(arena, at + 1);
    }
    if (sequence.len > 0) try bounds.append(arena, sequence.len);
    return bounds.items;
}

fn countFull(bounds: []const usize, limits: Limits) u64 {
    var total: u64 = 0;
    for (bounds, 0..) |start, i| {
        var j = i + 1;
        while (j < bounds.len and j <= i + limits.missed + 1) : (j += 1) {
            if (limits.admits(bounds[j] - start)) total += 1;
        }
    }
    return total;
}

/// Spans with one end at a boundary and at most `missed` sites inside: those starting at each
/// boundary, plus those ending at each, minus the full spans, which both count.
fn countSemi(bounds: []const usize, limits: Limits) u64 {
    if (bounds.len < 2) return 0;
    const last = bounds.len - 1;
    var total: u64 = 0;
    for (bounds[0..last], 0..) |start, i| {
        const far = bounds[@min(i + limits.missed + 1, last)];
        const longest = @min(far - start, limits.max);
        if (longest >= limits.min) total += longest - limits.min + 1;
    }
    for (bounds[1..], 1..) |end, j| {
        const near = bounds[j -| (limits.missed + 1)];
        const longest = @min(end - near, limits.max);
        if (longest >= limits.min) total += longest - limits.min + 1;
    }
    return total - countFull(bounds, limits);
}

fn countNone(length: usize, limits: Limits) u64 {
    var total: u64 = 0;
    var span = limits.min;
    while (span <= @min(limits.max, length)) : (span += 1) total += length - span + 1;
    return total;
}

/// The spans the initiator variant adds: from residue 1 of a protein starting with M to a site or
/// the protein's end, with at most `missed` sites inside, unless residue 1 is already a boundary.
fn countInitiator(sequence: []const u8, bounds: []const usize, limits: Limits) u64 {
    if (sequence.len < 2 or sequence[0] != 'M' or bounds[1] == 1) return 0;
    var total: u64 = 0;
    for (bounds[1..], 0..) |end, inside| {
        if (inside > limits.missed) break;
        if (limits.admits(end - 1)) total += 1;
    }
    return total;
}

fn count(arena: std.mem.Allocator, out: *std.Io.Writer, records: []const Record, specificity: []const u8, limits: Limits, initiator: bool) !void {
    var residues: u64 = 0;
    var sites: u64 = 0;
    var occurrences: u64 = 0;
    for (records) |record| {
        const bounds = try boundaries(arena, record.sequence);
        residues += record.sequence.len;
        sites += bounds.len -| 2;
        if (std.mem.eql(u8, specificity, "full")) {
            occurrences += countFull(bounds, limits);
            if (initiator) occurrences += countInitiator(record.sequence, bounds, limits);
        } else if (std.mem.eql(u8, specificity, "semi")) {
            occurrences += countSemi(bounds, limits);
        } else if (std.mem.eql(u8, specificity, "none")) {
            occurrences += countNone(record.sequence.len, limits);
        } else return usage();
    }
    try out.print("records={d}\tresidues={d}\tsites={d}\toccurrences={d}\n", .{ records.len, residues, sites, occurrences });
}

fn hasMass(peptide: []const u8) bool {
    for (peptide) |letter| if (residue(letter) == null) return false;
    return true;
}

fn forms(arena: std.mem.Allocator, out: *std.Io.Writer, records: []const Record, limits: Limits, max_variable: usize) !void {
    try out.writeAll("record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n");
    var candidates: std.ArrayList(Mark) = .empty;
    var chosen: std.ArrayList(Mark) = .empty;
    for (records, 0..) |record, index| {
        const bounds = try boundaries(arena, record.sequence);
        for (bounds, 0..) |start, i| {
            var j = i + 1;
            while (j < bounds.len and j <= i + limits.missed + 1) : (j += 1) {
                const peptide = record.sequence[start..bounds[j]];
                if (!limits.admits(peptide.len) or !hasMass(peptide)) continue;
                // Every slot a variable modification may take, by slot, then by declaration.
                candidates.clearRetainingCapacity();
                for (0..peptide.len + 1) |slot| {
                    if (slot >= 1 and peptide[slot - 1] == 'C') continue;
                    for (std.enums.values(Variable)) |variable| {
                        if (variable.fits(slot, peptide, start == 0)) try candidates.append(arena, .{ .slot = slot, .variable = variable });
                    }
                }
                chosen.clearRetainingCapacity();
                const row: Row = .{ .out = out, .record = index, .identifier = record.identifier, .start = start, .end = bounds[j], .missed = j - i - 1, .peptide = peptide };
                try placements(arena, row, candidates.items, &chosen, 0, max_variable);
            }
        }
    }
}

const Row = struct {
    out: *std.Io.Writer,
    record: usize,
    identifier: []const u8,
    start: usize,
    end: usize,
    missed: usize,
    peptide: []const u8,

    /// Writes the peptidoform with `chosen`, which is in slot order, and its mass: water, each
    /// residue, and each modification rounded to the nanodalton once, then summed.
    fn write(self: Row, chosen: []const Mark) !void {
        try self.out.print("{d}\t{s}\t{d}\t{d}\t{d}\t", .{ self.record, self.identifier, self.start, self.end, self.missed });
        var mass = nanodaltons(WATER);
        var next: usize = 0;
        if (chosen.len > 0 and chosen[0].slot == 0) {
            try self.out.print("[{s}]-", .{chosen[0].variable.name()});
            mass += nanodaltons(chosen[0].variable.formula());
            next = 1;
        }
        for (self.peptide, 1..) |letter, slot| {
            try self.out.writeByte(letter);
            mass += nanodaltons(residue(letter).?);
            if (letter == 'C') {
                try self.out.writeAll("[Carbamidomethyl]");
                mass += nanodaltons(CARBAMIDOMETHYL);
            } else if (next < chosen.len and chosen[next].slot == slot) {
                try self.out.print("[{s}]", .{chosen[next].variable.name()});
                mass += nanodaltons(chosen[next].variable.formula());
                next += 1;
            }
        }
        const whole: u64 = @intCast(@divTrunc(mass, 1_000_000_000));
        const part: u64 = @intCast(@mod(mass, 1_000_000_000));
        try self.out.print("\t{d}.{d:0>9}\n", .{ whole, part });
    }
};

/// Writes the form with `chosen`, then every form that adds later candidates to it, a slot at
/// most once: the forms come in the order of their marks, a form before the forms it starts.
fn placements(arena: std.mem.Allocator, row: Row, candidates: []const Mark, chosen: *std.ArrayList(Mark), from: usize, max_variable: usize) !void {
    try row.write(chosen.items);
    if (chosen.items.len == max_variable) return;
    for (candidates[from..], from..) |candidate, at| {
        if (chosen.items.len > 0 and chosen.items[chosen.items.len - 1].slot == candidate.slot) continue;
        try chosen.append(arena, candidate);
        try placements(arena, row, candidates, chosen, at + 1, max_variable);
        _ = chosen.pop();
    }
}

/// The peptidoforms with Oxidation on M and Phospho on S, T, and Y: for a peptide with `n` such
/// residues, the ways to choose at most `max_variable` of them.
fn formCount(arena: std.mem.Allocator, out: *std.Io.Writer, records: []const Record, limits: Limits, max_variable: usize) !void {
    var total: u64 = 0;
    for (records) |record| {
        const bounds = try boundaries(arena, record.sequence);
        for (bounds, 0..) |start, i| {
            var j = i + 1;
            while (j < bounds.len and j <= i + limits.missed + 1) : (j += 1) {
                const peptide = record.sequence[start..bounds[j]];
                if (!limits.admits(peptide.len) or !hasMass(peptide)) continue;
                var n: u64 = 0;
                for (peptide) |letter| n += @intFromBool(letter == 'M' or letter == 'S' or letter == 'T' or letter == 'Y');
                // C(n, 0) + C(n, 1) + ... + C(n, max_variable).
                var ways: u64 = 1;
                var sum: u64 = 0;
                for (0..max_variable + 1) |k| {
                    if (k > n) break;
                    sum += ways;
                    ways = ways * (n - k) / (k + 1);
                }
                total += sum;
            }
        }
    }
    try out.print("peptidoforms={d}\n", .{total});
}

fn decoys(arena: std.mem.Allocator, out: *std.Io.Writer, records: []const Record, keep: bool) !void {
    for (records) |record| try writeRecord(out, "", record, record.sequence);
    var reversed: std.ArrayList(u8) = .empty;
    for (records) |record| {
        reversed.clearRetainingCapacity();
        try reversed.appendSlice(arena, record.sequence);
        const kept = keep and record.sequence.len > 0 and record.sequence[0] == 'M';
        std.mem.reverse(u8, reversed.items[@intFromBool(kept)..]);
        try writeRecord(out, "rev_", record, reversed.items);
    }
}

fn writeRecord(out: *std.Io.Writer, tag: []const u8, record: Record, sequence: []const u8) !void {
    try out.print(">{s}{s}", .{ tag, record.identifier });
    if (record.description.len > 0) try out.print(" {s}", .{record.description});
    try out.print("\n{s}\n", .{sequence});
}
