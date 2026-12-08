//! Tests the search space against a plain construction from the definitions, spooled proteins
//! against proteins in memory, and the space job (`space.run`) end to end. `space.zig` tests the
//! slicing.
//!
//! The plain construction reads only the definition's values: its sites and peptidoforms come
//! from the shared oracles (`oracle.zig`), its decoys from reversing each form's text. A fuzz
//! target builds small databases and declarations against it. The goldens under
//! `tests/golden/space/` pin the job's text for spaces the plain construction also checks.

const std = @import("std");

const digest = @import("zpx").digest;
const definition = @import("zpx").definition;
const cli = @import("main").cli;
const Failure = @import("zpx").failure.Failure;
const fasta = @import("zpx").fasta;
const streams = @import("zpx").streams;
const overlap = @import("zpx").overlap;
const InputRole = @import("zpx").fasta.Role;
const Side = @import("zpx").fasta.Side;
const mass = @import("zpx").mass;
const mods = @import("zpx").mods;
const fuzz = @import("fuzz");
const command = @import("command");
const oracle = @import("oracle");
const rules = @import("zpx").rules;
const space = @import("zpx").space;
const zpx_mzpithos = @import("zpx").mzpithos;
const space_command = @import("main").space_command;
const spill = @import("zpx").spill;
const decoy = @import("zpx").decoy;

const Row = struct {
    id: u64,
    role: Side,
    text: []const u8,
    residues: []const u8,
    mass: u64,
    pair: ?u64,
    collision: bool,
    placement: mods.Placement,
    occurrences: []const [3]usize,
};

const Input = struct {
    role: InputRole,
    text: []const u8,
};

const Definition = definition.Definition;

const OXIDATION = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
const OXIDATION_AND_CARBAMIDOMETHYL = [_]definition.Declaration{
    .{ .kind = .variable, .text = "[Oxidation]@M" },
    .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
};

const Built = struct {
    rows: []Row,
    counts: space.Built,
};

const Place = enum { memory, disk };

fn build(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input) !Built {
    const spooled = try buildWith(allocator, std.testing.allocator, settings, inputs, .disk);
    const held = try buildWith(allocator, std.testing.allocator, settings, inputs, .memory);
    try expectSameRows(spooled.rows, held.rows, null, null);
    inline for (.{ "records", "residues", "occurrences", "skipped", "rejected", "peptidoforms", "targets", "decoys", "collisions" }) |name| {
        try std.testing.expectEqual(@field(spooled.counts, name), @field(held.counts, name));
    }
    return spooled;
}

fn scratchPlace(allocator: std.mem.Allocator, directory: *const std.testing.TmpDir, place: Place) !spill.Place {
    if (place == .memory) return .memory;
    return .{ .disk = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator) };
}

fn buildWith(allocator: std.mem.Allocator, memory: std.mem.Allocator, settings: *const Definition, inputs: []const Input, place: Place) !Built {
    var directory: ?std.testing.TmpDir = if (place == .disk) std.testing.tmpDir(.{}) else null;
    defer if (directory) |*made| made.cleanup();
    var scratch = spill.Scratch.init(memory, std.testing.io, if (directory) |*made| try scratchPlace(allocator, made, place) else .memory);
    defer scratch.deinit();
    var built = try space.Space.init(memory, settings, &scratch);
    defer built.deinit();
    for (inputs) |input| try addText(&built, memory, input.text, input.role);
    var entries = try built.iterator();
    defer entries.deinit();
    var rows: std.ArrayList(Row) = .empty;
    while (try entries.next()) |entry| {
        var text: std.Io.Writer.Allocating = .init(allocator);
        try mods.writePeptidoform(built.modifications, entry.residues, &entry.placement, &text.writer);
        const occurrences = try allocator.alloc([3]usize, entry.occurrences.len());
        var each = entry.occurrences.iterator();
        for (occurrences) |*slot| {
            const occurrence = (try each.next()).?;
            slot.* = .{ occurrence.record, occurrence.start, occurrence.end };
        }
        try std.testing.expectEqual(null, try each.next());
        try rows.append(allocator, .{
            .id = entry.id,
            .role = entry.side,
            .text = text.written(),
            .residues = try allocator.dupe(u8, entry.residues),
            .mass = entry.mass,
            .pair = entry.pair,
            .collision = entry.collision,
            .placement = entry.placement,
            .occurrences = occurrences,
        });
    }
    const built_counts = try entries.finish();
    const planned = try built.plan();
    inline for (.{ "records", "residues", "occurrences", "skipped", "rejected", "peptidoforms" }) |name| {
        try std.testing.expectEqual(@field(built_counts, name), @field(planned, name));
    }
    try std.testing.expect(planned.slices >= @intFromBool(planned.occurrences > 0));
    try std.testing.expect(planned.passes <= planned.slices);
    var counted = try space.Space.init(memory, settings, &scratch);
    defer counted.deinit();
    for (inputs) |input| try addText(&counted, memory, input.text, input.role);
    try std.testing.expectEqualDeep(built_counts, try counted.counts());
    return .{ .rows = rows.items, .counts = built_counts };
}

const Protein = struct { role: InputRole, sequence: []const u8 };

const PlainPeptide = struct {
    role: Side,
    residues: []const u8,
    occurrences: std.ArrayList([3]usize) = .empty,
    ends: u8 = 0,
    forms: bool = false,
};

const Expected = struct {
    role: Side,
    text: []const u8,
    residues: []const u8,
    mass: u64,
    occurrences: std.ArrayList([3]usize) = .empty,
    target: ?[]const u8 = null,
};

const STATED = [_]struct { []const u8, oracle.Declaration }{
    .{ "[Oxidation]@M", .{ .text = "Oxidation", .delta = 15_994_914_619, .sites = &.{.{ .residue = 'M', .position = .anywhere }} } },
    .{ "[Phospho]@S,T,Y", .{ .text = "Phospho", .delta = 79_966_330_887, .sites = &.{ .{ .residue = 'S', .position = .anywhere }, .{ .residue = 'T', .position = .anywhere }, .{ .residue = 'Y', .position = .anywhere } } } },
    .{ "[Phospho]@S,T,Y^2", .{ .text = "Phospho", .delta = 79_966_330_887, .sites = &.{ .{ .residue = 'S', .position = .anywhere }, .{ .residue = 'T', .position = .anywhere }, .{ .residue = 'Y', .position = .anywhere } }, .cap = 2 } },
    .{ "[Acetyl]@Protein-N-term,K", .{ .text = "Acetyl", .delta = 42_010_564_683, .sites = &.{ .{ .position = .protein_n_term }, .{ .residue = 'K', .position = .anywhere } } } },
    .{ "[Gln->pyro-Glu]@N-term:Q", .{ .text = "Gln->pyro-Glu", .delta = -17_026_549_100, .sites = &.{.{ .residue = 'Q', .position = .n_term }} } },
    .{ "[Deamidated]@N,Q^1", .{ .text = "Deamidated", .delta = 984_015_583, .sites = &.{ .{ .residue = 'N', .position = .anywhere }, .{ .residue = 'Q', .position = .anywhere } }, .cap = 1 } },
    .{ "[Amidated]@C-term", .{ .text = "Amidated", .delta = -984_015_583, .sites = &.{.{ .position = .c_term }} } },
    .{ "[Methylthio]@C", .{ .text = "Methylthio", .delta = 45_987_721_237, .sites = &.{.{ .residue = 'C', .position = .anywhere }} } },
    .{ "[Formula:C2H2O]@W", .{ .text = "Formula:C2H2O", .delta = 42_010_564_683, .sites = &.{.{ .residue = 'W', .position = .anywhere }} } },
    .{ "[Carbamidomethyl]@C", .{ .text = "Carbamidomethyl", .delta = 57_021_463_719, .sites = &.{.{ .residue = 'C', .position = .anywhere }} } },
    .{ "[Methyl]@E", .{ .text = "Methyl", .delta = 14_015_650_064, .sites = &.{.{ .residue = 'E', .position = .anywhere }} } },
    .{ "[TMT6plex]@N-term", .{ .text = "TMT6plex", .delta = 229_162_932_120, .sites = &.{.{ .position = .n_term }} } },
    .{ "[Dimethyl]@C-term:R", .{ .text = "Dimethyl", .delta = 28_031_300_128, .sites = &.{.{ .residue = 'R', .position = .c_term }} } },
    .{ "[Formyl]@Protein-N-term:M", .{ .text = "Formyl", .delta = 27_994_914_619, .sites = &.{.{ .residue = 'M', .position = .protein_n_term }} } },
    .{ "[Formyl]@K,S", .{ .text = "Formyl", .delta = 27_994_914_619, .sites = &.{ .{ .residue = 'K', .position = .anywhere }, .{ .residue = 'S', .position = .anywhere } } } },
    .{ "[Propionyl]@N-term", .{ .text = "Propionyl", .delta = 56_026_214_747, .sites = &.{.{ .position = .n_term }} } },
    .{ "[-150]@C-term", .{ .text = "-150", .delta = -150_000_000_000, .sites = &.{.{ .position = .c_term }} } },
};

fn statedOf(text: []const u8) ?oracle.Declaration {
    for (STATED) |row| {
        if (std.mem.eql(u8, row[0], text)) return row[1];
    }
    return null;
}

fn statedDeclarations(allocator: std.mem.Allocator, declarations: []const definition.Declaration) !struct { fixed: []oracle.Declaration, variable: []oracle.Declaration } {
    var fixed: std.ArrayList(oracle.Declaration) = .empty;
    var variable: std.ArrayList(oracle.Declaration) = .empty;
    for (declarations) |declared| try (if (declared.kind == .fixed) &fixed else &variable).append(allocator, statedOf(declared.text) orelse return error.DeclarationNotStated);
    return .{ .fixed = fixed.items, .variable = variable.items };
}

fn plainSpace(allocator: std.mem.Allocator, settings: *const Definition, declarations: []const definition.Declaration, proteins: []const Protein) !struct { entries: std.StringArrayHashMapUnmanaged(Expected), peptides: std.StringArrayHashMapUnmanaged(PlainPeptide), forms: u64, collisions: u64, skipped: u64 } {
    var skipped: u64 = 0;
    const stated = try statedDeclarations(allocator, declarations);
    const limit = settings.modifications.max_variable;
    const standard = mass.Residues.standard();
    const residues = &standard;
    var entries: std.StringArrayHashMapUnmanaged(Expected) = .empty;
    var peptides: std.StringArrayHashMapUnmanaged(PlainPeptide) = .empty;
    const read_ends = settings.modifications.usesProteinEnds();
    var forms: u64 = 0;
    const window = settings.mass orelse mass.Window{};
    for (proteins, 0..) |protein, record| {
        const sequence = protein.sequence;
        if (sequence.len == 0) continue;
        const site_buffer = try allocator.alloc(usize, sequence.len);
        const sites = site_buffer[0..oracle.sites(settings.rule.rule, sequence, site_buffer)];
        const initiator = settings.initiator_met and sequence.len >= 2 and sequence[0] == 'M';
        const cuts = try allocator.alloc(usize, sequence.len + 1);
        var placed: usize = 0;
        for (cuts, 0..) |*cut, at| {
            cut.* = placed;
            if (placed < sites.len and sites[placed] == at) placed += 1;
        }
        const shortest = @max(settings.length.min, 1);
        for (0..sequence.len) |start| {
            const longest = if (settings.length.max) |max| @min(sequence.len, start +| max) else sequence.len;
            if (start + shortest > longest) continue;
            for (start + shortest..longest + 1) |end| {
                const inside = cuts[end] - cuts[start + 1];
                const at_start = start == 0 or (initiator and start == 1) or cuts[start + 1] - cuts[start] == 1;
                const at_end = end == sequence.len or cuts[end + 1] - cuts[end] == 1;
                const admitted = switch (settings.specificity) {
                    .full => at_start and at_end and inside <= settings.missed,
                    .semi => (at_start or at_end) and inside <= settings.missed,
                    .none => true,
                };
                if (!admitted) continue;
                const known = for (sequence[start..end]) |letter| {
                    if (residues.of(letter) == 0) break false;
                } else true;
                if (!known) {
                    skipped += 1;
                    continue;
                }
                const max = window.max orelse std.math.maxInt(mass.Mass);
                const protein_n = start == 0 or (initiator and start == 1);
                const side: Side = if (protein.role == .decoy) .decoy else .target;
                const peptide_key = try std.fmt.allocPrint(allocator, "{s}:{s}", .{ @tagName(side), sequence[start..end] });
                const peptide = try peptides.getOrPut(allocator, peptide_key);
                if (!peptide.found_existing) peptide.value_ptr.* = .{ .role = side, .residues = sequence[start..end] };
                try peptide.value_ptr.occurrences.append(allocator, .{ record, start, end });
                peptide.value_ptr.ends |= @as(u8, 1) << @intCast(@as(u2, @intFromBool(protein_n and read_ends.n)) | @as(u2, @intFromBool(end == sequence.len and read_ends.c)) << 1);
                for (try oracle.forms(allocator, residues, stated.fixed, stated.variable, limit, sequence[start..end], protein_n, end == sequence.len)) |found| {
                    if (found.mass <= 0 or found.mass < window.min or found.mass > max) continue;
                    forms += 1;
                    peptide.value_ptr.forms = true;
                    const role = side;
                    const key = try std.fmt.allocPrint(allocator, "{s}:{s}", .{ @tagName(role), found.text });
                    const slot = try entries.getOrPut(allocator, key);
                    if (!slot.found_existing) slot.value_ptr.* = .{ .role = role, .text = found.text, .residues = sequence[start..end], .mass = @intCast(found.mass) };
                    try slot.value_ptr.occurrences.append(allocator, .{ record, start, end });
                }
            }
        }
    }

    var collisions: u64 = 0;
    const policy = settings.identity orelse space.DEFAULT_IDENTITY;
    if ((settings.decoys orelse space.DEFAULT_DECOYS).method != .none) {
        const targets = try allocator.dupe(Expected, entries.values());
        for (targets) |target| {
            const reversed = try reverseForm(allocator, target.text, keptOf(settings));
            const key = try std.fmt.allocPrint(allocator, "decoy:{s}", .{reversed.text});
            try entries.put(allocator, key, .{ .role = .decoy, .text = reversed.text, .residues = reversed.residues, .mass = target.mass, .occurrences = target.occurrences, .target = target.text });
        }
    }
    var target_residues: std.StringHashMapUnmanaged(void) = .empty;
    for (entries.values()) |entry| {
        if (entry.role == .target) try target_residues.put(allocator, try fold(allocator, entry.residues, policy), {});
    }
    for (entries.values()) |entry| {
        if (entry.role == .decoy and target_residues.contains(try fold(allocator, entry.residues, policy))) collisions += 1;
    }
    return .{ .entries = entries, .peptides = peptides, .forms = forms, .collisions = collisions, .skipped = skipped };
}

fn fold(allocator: std.mem.Allocator, residues: []const u8, policy: overlap.Policy) ![]const u8 {
    const copy = try allocator.dupe(u8, residues);
    if (policy == .il) for (copy) |*letter| {
        if (letter.* == 'I') letter.* = 'L';
    };
    return copy;
}

fn collidesWithTarget(allocator: std.mem.Allocator, settings: *const Definition, targets: *const std.StringHashMapUnmanaged(void), role: Side, residues: []const u8) !bool {
    const policy = settings.identity orelse space.DEFAULT_IDENTITY;
    if (role == .decoy) return targets.contains(try fold(allocator, residues, policy));
    if ((settings.decoys orelse space.DEFAULT_DECOYS).method == .none) return false;
    const reversed = try reverseForm(allocator, residues, keptOf(settings));
    return targets.contains(try fold(allocator, reversed.residues, policy));
}

fn keptOf(settings: *const Definition) decoy.Kept {
    return switch ((settings.decoys orelse space.DEFAULT_DECOYS).method) {
        .@"enzyme-reverse" => if (std.mem.eql(u8, settings.rule.canonical_id, "asp-n-before-d")) .first else .last,
        .@"both-ends-reverse" => .both,
        .none => unreachable,
    };
}

fn fillDefaults(settings: *Definition) !void {
    try settings.fill(settings.decoys orelse space.DEFAULT_DECOYS, settings.identity orelse space.DEFAULT_IDENTITY);
}

fn addText(built: *space.Space, memory: std.mem.Allocator, text: []const u8, role: InputRole) !void {
    var source = std.Io.Reader.fixed(text);
    var reader = fasta.Reader.init(memory, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, role);
}

fn baseMass(plan: *const mods.Plan, residues: []const u8) u64 {
    const standard = mass.Residues.standard();
    var total: i128 = mass.WATER;
    for (residues) |letter| {
        total += standard.of(letter);
        const fixed = plan.fixed_residue[0][letter - 'A'];
        if (fixed != 0) total += plan.modification(.fixed(fixed - 1)).delta;
    }
    return @intCast(total);
}

fn generatedMethod(random: std.Random) definition.Decoys.Method {
    return if (random.boolean()) .@"enzyme-reverse" else .@"both-ends-reverse";
}

fn reverseForm(allocator: std.mem.Allocator, text: []const u8, kept: decoy.Kept) !struct { text: []const u8, residues: []const u8 } {
    var rest = text;
    var n_group: []const u8 = "";
    var c_group: []const u8 = "";
    if (rest[0] == '[') {
        const close = std.mem.indexOf(u8, rest, "]-").?;
        n_group = rest[0 .. close + 2];
        rest = rest[close + 2 ..];
    }
    if (std.mem.lastIndexOf(u8, rest, "-[")) |dash| {
        c_group = rest[dash..];
        rest = rest[0..dash];
    }
    const scratch = std.heap.smp_allocator;
    var pieces: std.ArrayList([]const u8) = .empty;
    defer pieces.deinit(scratch);
    var at: usize = 0;
    while (at < rest.len) {
        var end = at + 1;
        if (end < rest.len and rest[end] == '[') end = std.mem.indexOfScalarPos(u8, rest, end, ']').? + 1;
        try pieces.append(scratch, rest[at..end]);
        at = end;
    }
    const all = pieces.items;
    var order: std.ArrayList([]const u8) = .empty;
    defer order.deinit(scratch);
    try order.ensureTotalCapacityPrecise(scratch, all.len);
    switch (kept) {
        .last => {
            var index = all.len - 1;
            while (index > 0) {
                index -= 1;
                order.appendAssumeCapacity(all[index]);
            }
            order.appendAssumeCapacity(all[all.len - 1]);
        },
        .first => {
            order.appendAssumeCapacity(all[0]);
            var index = all.len;
            while (index > 1) {
                index -= 1;
                order.appendAssumeCapacity(all[index]);
            }
        },
        .both => {
            order.appendAssumeCapacity(all[0]);
            if (all.len > 1) {
                var index = all.len - 1;
                while (index > 1) {
                    index -= 1;
                    order.appendAssumeCapacity(all[index]);
                }
                order.appendAssumeCapacity(all[all.len - 1]);
            }
        },
    }
    var out: std.ArrayList(u8) = .empty;
    try out.ensureTotalCapacityPrecise(allocator, text.len);
    var residues: std.ArrayList(u8) = .empty;
    try residues.ensureTotalCapacityPrecise(allocator, all.len);
    out.appendSliceAssumeCapacity(n_group);
    for (order.items) |piece| {
        out.appendSliceAssumeCapacity(piece);
        residues.appendAssumeCapacity(piece[0]);
    }
    out.appendSliceAssumeCapacity(c_group);
    return .{ .text = out.items, .residues = residues.items };
}

fn proteinsOf(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input) ![]Protein {
    var proteins: std.ArrayList(Protein) = .empty;
    for (inputs) |input| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        while (try reader.next()) |record| {
            if (settings.rejects(record.sequence)) continue;
            try proteins.append(allocator, .{ .role = input.role, .sequence = try allocator.dupe(u8, record.sequence) });
        }
    }
    return proteins.items;
}

fn expectMatchesOracle(allocator: std.mem.Allocator, settings: *const Definition, declarations: []const definition.Declaration, inputs: []const Input, built: Built) !void {
    const proteins = try proteinsOf(allocator, settings, inputs);
    const expected = try plainSpace(allocator, settings, declarations, proteins);
    const rows = built.rows;
    try std.testing.expectEqual(expected.entries.count(), rows.len);
    try std.testing.expectEqual(expected.forms, built.counts.peptidoforms);
    try std.testing.expectEqual(expected.collisions, built.counts.collisions);
    try std.testing.expectEqual(expected.skipped, built.counts.skipped);
    var previous: ?struct { base: u64, role: Side, residues: []const u8, placement: mods.Placement } = null;
    for (rows, 0..) |row, index| {
        try std.testing.expectEqual(@as(u64, index), row.id);
        const key = try std.fmt.allocPrint(allocator, "{s}:{s}", .{ @tagName(row.role), row.text });
        const want = expected.entries.get(key) orelse {
            std.debug.print("unexpected entry {s}\n", .{key});
            return error.TestUnexpectedResult;
        };
        try std.testing.expectEqualStrings(want.residues, row.residues);
        try std.testing.expectEqual(want.mass, row.mass);
        try std.testing.expectEqualSlices([3]usize, want.occurrences.items, row.occurrences);
        const base = baseMass(&settings.modifications, row.residues);
        if (previous) |before| {
            try std.testing.expect(before.base <= base);
            if (before.base == base) {
                try std.testing.expect(@intFromEnum(before.role) <= @intFromEnum(row.role));
                if (before.role == row.role) {
                    const residues = orderPeptides(before.residues, row.residues);
                    try std.testing.expect(residues != .gt);
                    if (residues == .eq) try std.testing.expect(placementLess(before.placement, row.placement));
                }
            }
        }
        previous = .{ .base = base, .role = row.role, .residues = row.residues, .placement = row.placement };
        if (row.role == .decoy and want.target != null) {
            const target = rows[row.pair.?];
            try std.testing.expectEqualStrings(want.target.?, target.text);
            try std.testing.expectEqual(@as(?u64, row.id), target.pair);
        }
    }
    var collisions: u64 = 0;
    for (rows) |row| collisions += @intFromBool(row.collision);
    try std.testing.expectEqual(expected.collisions, collisions);
}

fn orderPeptides(a: []const u8, b: []const u8) std.math.Order {
    for (a[0..@min(a.len, b.len)], b[0..@min(a.len, b.len)]) |x, y| {
        const fx: u8 = if (x == 'I') 'L' else x;
        const fy: u8 = if (y == 'I') 'L' else y;
        if (fx != fy) return std.math.order(fx, fy);
    }
    if (a.len != b.len) return std.math.order(a.len, b.len);
    return std.mem.order(u8, a, b);
}

fn placementLess(a: mods.Placement, b: mods.Placement) bool {
    for (0..@min(a.len, b.len)) |index| {
        if (a.slots[index] != b.slots[index]) return a.slots[index] < b.slots[index];
        if (a.ids[index] != b.ids[index]) return @intFromEnum(a.ids[index]) < @intFromEnum(b.ids[index]);
    }
    return a.len < b.len;
}

const POOL = [_]struct { mods.Kind, []const u8 }{
    .{ .variable, "[Oxidation]@M" },
    .{ .variable, "[Phospho]@S,T,Y^2" },
    .{ .variable, "[Acetyl]@Protein-N-term,K" },
    .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
    .{ .variable, "[Deamidated]@N,Q^1" },
    .{ .variable, "[Amidated]@C-term" },
    .{ .variable, "[Methylthio]@C" },
    .{ .variable, "[Formula:C2H2O]@W" },
    .{ .fixed, "[Carbamidomethyl]@C" },
    .{ .fixed, "[Methyl]@E" },
    .{ .fixed, "[TMT6plex]@N-term" },
    .{ .fixed, "[Dimethyl]@C-term:R" },
    .{ .fixed, "[Formyl]@Protein-N-term:M" },
};

const PROFILES = [_][]const u8{ "trypsin", "lys-c", "asp-n-before-d", "no-cleavage", "trypsin-no-proline" };

const RandomCase = struct {
    declarations: []const definition.Declaration,
    inputs: []const Input,
    fields: definition.Fields,
};

const RandomPool = struct { plan: mods.Plan, declarations: []definition.Declaration };

fn randomPool(allocator: std.mem.Allocator, random: std.Random) !RandomPool {
    var plan = mods.Plan{};
    var declarations: std.ArrayList(definition.Declaration) = .empty;
    for (POOL) |entry| {
        if (random.uintLessThan(u8, 3) != 0) continue;
        plan.add(entry[0], entry[1]) catch continue;
        try declarations.append(allocator, .{ .kind = entry[0], .text = entry[1] });
    }
    return .{ .plan = plan, .declarations = declarations.items };
}

fn randomCase(allocator: std.mem.Allocator, random: std.Random, trial: usize, decoy_modulus: usize, rich_headers: bool) !RandomCase {
    const alphabet = "MSTYKRPQNCEDGAIL";
    const pool = try randomPool(allocator, random);
    const plan = pool.plan;
    const declarations = pool.declarations;
    const max_variable: ?usize = if (plan.hasVariable()) random.uintLessThan(usize, 4) else null;

    const decoy_input = trial % decoy_modulus == 0;
    var inputs: std.ArrayList(Input) = .empty;
    for (0..1 + random.uintLessThan(usize, 3)) |index| {
        var text: std.ArrayList(u8) = .empty;
        for (0..1 + random.uintLessThan(usize, 3)) |record| {
            if (rich_headers and record != 1) {
                try text.print(allocator, ">p{d}_{d} protein {d} GN=G{d}\n", .{ index, record, trial, record });
            } else {
                try text.print(allocator, ">p{d}_{d}\n", .{ index, record });
            }
            for (0..random.uintLessThan(usize, 13)) |_| {
                const letter = if (random.uintLessThan(u8, 40) == 0) 'X' else alphabet[random.uintLessThan(usize, alphabet.len)];
                try text.append(allocator, letter);
            }
            if (random.boolean()) try text.appendSlice(allocator, "AIKSLR");
            try text.append(allocator, '\n');
        }
        const role: InputRole = if (index == 0) .target else if (decoy_input and index == 1) .decoy else if (random.boolean()) .contaminant else .entrapment;
        try inputs.append(allocator, .{ .role = role, .text = text.items });
    }
    const specificity: digest.Specificity = switch (random.uintLessThan(u8, 3)) {
        0 => .full,
        1 => .semi,
        else => .none,
    };
    const min_len = 1 + random.uintLessThan(usize, 3);
    var fields = definition.Fields{
        .rule = try rules.resolve(PROFILES[random.uintLessThan(usize, PROFILES.len)]),
        .specificity = specificity,
        .missed = random.uintLessThan(usize, 3),
        .length = .{ .min = min_len, .max = if (random.boolean()) null else min_len + random.uintLessThan(usize, 8) },
        .initiator_met = random.boolean(),
        .modifications = declarations,
        .max_variable = max_variable,
        .decoys = .{ .method = if (decoy_input) .none else generatedMethod(random) },
        .identity = if (random.boolean()) .il else .exact,
    };
    if (specificity == .none) fields.missed = null;
    if (random.uintLessThan(u8, 3) == 0) {
        const low = (300 + random.uintLessThan(u64, 900)) * mass.PER_DALTON;
        fields.mass = .{ .min = low, .max = low + random.uintLessThan(u64, 1500) * mass.PER_DALTON };
    }
    return .{ .declarations = declarations, .inputs = inputs.items, .fields = fields };
}

fn randomFasta(allocator: std.mem.Allocator, seed: u64, records: usize, length: usize) ![]const u8 {
    var text: std.ArrayList(u8) = .empty;
    var prng = std.Random.DefaultPrng.init(seed);
    for (0..records) |record| {
        try text.print(allocator, ">r{d}\n", .{record});
        for (0..length) |_| try text.append(allocator, "ACDEFGHIKLMNPQRSTVWY"[prng.random().uintLessThan(usize, 20)]);
        try text.append(allocator, '\n');
    }
    return text.items;
}

// --- Tests ---

test "[edge] - [search space]: keeps a peptide of exactly the length limit and leaves out one residue longer" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const limit = try allocator.alloc(u8, mods.MAX_PEPTIDE_LEN);
    @memset(limit, 'A');
    const longer = try allocator.alloc(u8, mods.MAX_PEPTIDE_LEN + 1);
    @memset(longer, 'A');
    const text = try std.mem.concat(allocator, u8, &.{ ">short\nMK\n>limit\n", limit, "\n>long\n", longer, "\n" });
    const inputs = [_]Input{.{ .role = .target, .text = text }};
    const settings = try definition.init(.{
        .rule = try rules.resolve("no-cleavage"),
        .length = .{ .min = 1, .max = mods.MAX_PEPTIDE_LEN },
        .decoys = .{ .method = .none },
    }, null);
    const built = try build(allocator, &settings, &inputs);
    try std.testing.expectEqual(@as(u64, 2), built.counts.occurrences);
    try std.testing.expectEqual(@as(u64, 2), built.counts.targets);
    try std.testing.expectEqual(@as(usize, 2), built.rows.len);
    try std.testing.expectEqual(@as(usize, mods.MAX_PEPTIDE_LEN), built.rows[1].residues.len);
}

test "[failure] - [search space]: refuses a --length maximum above the peptide limit" {
    const bounded = try definition.init(.{ .rule = try rules.resolve("trypsin"), .length = .{ .min = 1, .max = mods.MAX_PEPTIDE_LEN + 1 } }, null);
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    try std.testing.expectError(error.LengthAboveLimit, space.Space.init(std.testing.allocator, &bounded, &scratch));
}

test "[integration] - [search space]: a rule without a cleavage side takes both-ends decoys and refuses enzyme-reverse ones" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const declarations = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const settings = try definition.init(.{
        .rule = try rules.resolve("pepsin-1-3"),
        .missed = 2,
        .length = .{ .min = 4, .max = 12 },
        .modifications = &declarations,
        .max_variable = 1,
        .decoys = .{ .method = .@"both-ends-reverse" },
    }, null);
    try std.testing.expectError(error.RuleWithoutCleavageSide, settings.admits(.{ .method = .@"enzyme-reverse" }, .il));
    const inputs = [_]Input{.{ .role = .target, .text = ">p\nMKWVTFISLLFLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQ\n" }};
    const built = try build(allocator, &settings, &inputs);
    try std.testing.expect(built.counts.decoys > 0);
    try expectMatchesOracle(allocator, &settings, &declarations, &inputs, built);
}

test "[unit] - [search space]: a rule that never cuts keeps the last residue of its enzyme-reverse decoy" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{
        .rule = try rules.resolve("no-cleavage"),
        .specificity = .none,
        .length = .{ .min = 11, .max = 11 },
        .decoys = .{ .method = .@"enzyme-reverse" },
    }, null);
    const inputs = [_]Input{.{ .role = .target, .text = ">p\nMKWVTFISLLK\n" }};
    const built = try build(allocator, &settings, &inputs);
    try std.testing.expectEqual(@as(usize, 2), built.rows.len);
    try std.testing.expectEqual(@as(u64, 1), built.counts.targets);
    try std.testing.expectEqual(@as(u64, 1), built.counts.decoys);
    try std.testing.expectEqualStrings("MKWVTFISLLK", built.rows[0].residues);
    try std.testing.expectEqualStrings("LLSIFTVWKMK", built.rows[1].residues);
    try std.testing.expectEqual(Side.decoy, built.rows[1].role);
    try std.testing.expectEqual(built.rows[0].mass, built.rows[1].mass);
    try std.testing.expectEqual(@as(?u64, 0), built.rows[1].pair);
}

test "[unit] - [search space]: peptides of equal mass are separate entries under both identity policies" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const inputs = [_]Input{ .{ .role = .target, .text = ">p\nNK\n" }, .{ .role = .target, .text = ">q\nGGK\n" } };
    for ([_]overlap.Policy{ .il, .exact }) |policy| {
        const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .identity = policy, .decoys = .{ .method = .none } }, null);
        const built = try build(allocator, &settings, &inputs);
        try std.testing.expectEqual(@as(u64, 2), built.counts.targets);
        try std.testing.expectEqual(@as(usize, 2), built.rows.len);
        try std.testing.expectEqual(built.rows[0].mass, built.rows[1].mass);
        try std.testing.expectEqualStrings("GGK", built.rows[0].residues);
        try std.testing.expectEqualStrings("NK", built.rows[1].residues);
    }
}

test "[unit] - [search space]: il folds I and L only for collisions, while exact keeps each decoy apart" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const inputs = [_]Input{ .{ .role = .target, .text = ">p\nIAK\n" }, .{ .role = .target, .text = ">q\nALK\n" } };
    const exact = try definition.init(.{ .rule = try rules.resolve("trypsin"), .identity = .exact }, null);
    const exact_built = try build(allocator, &exact, &inputs);
    try std.testing.expectEqual(@as(u64, 2), exact_built.counts.targets);
    try std.testing.expectEqual(@as(u64, 2), exact_built.counts.decoys);
    try std.testing.expectEqual(@as(u64, 0), exact_built.counts.collisions);
    const il = try definition.init(.{ .rule = try rules.resolve("trypsin"), .identity = .il }, null);
    const il_built = try build(allocator, &il, &inputs);
    try std.testing.expectEqual(@as(u64, 2), il_built.counts.targets);
    try std.testing.expectEqual(@as(u64, 2), il_built.counts.decoys);
    try std.testing.expectEqual(@as(u64, 2), il_built.counts.collisions);
    try std.testing.expectEqualStrings("AIK", il_built.rows[2].residues);
    try std.testing.expect(il_built.rows[2].collision);
}

test "[property] - [search space]: entries, masses, occurrences, decoys, and collisions equal a plain construction" {
    var prng = std.Random.DefaultPrng.init(0x5ace);
    const random = prng.random();
    for (0..400) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const case = try randomCase(allocator, random, trial, 7, false);
        const settings = try definition.init(case.fields, null);
        try expectMatchesOracle(allocator, &settings, case.declarations, case.inputs, try build(allocator, &settings, case.inputs));
    }
}

const PeptideRow = struct { side: Side, residues: []const u8, mass: u64, ends: u8, collision: bool, occurrences: []const [3]usize };

fn peptideRows(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input, place: Place) !struct { rows: []PeptideRow, counts: space.Built } {
    const bytes = try spaceFileIn(allocator, settings, inputs, null, place);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.open(allocator, bytes, &diagnostic);
    defer reader.deinit();
    const rows = try allocator.alloc(PeptideRow, reader.rowCount());
    for (rows, 0..) |*slot, index| {
        const found = try reader.row(index);
        const side: Side = if (found.sources.contains(.decoy)) .decoy else .target;
        if (side == .decoy) try std.testing.expectEqual(@as(usize, 1), found.sources.count());
        var occurrences: std.ArrayList([3]usize) = .empty;
        var each = try reader.occurrences(index, found);
        while (try each.next()) |occurrence| try occurrences.append(allocator, .{ occurrence.record, occurrence.start, occurrence.end });
        slot.* = .{ .side = side, .residues = try allocator.dupe(u8, found.residues), .mass = found.mass, .ends = found.ends, .collision = found.collision, .occurrences = occurrences.items };
    }
    return .{ .rows = rows, .counts = reader.counts };
}

fn expectPeptidesMatchOracle(allocator: std.mem.Allocator, settings: *const Definition, declarations: []const definition.Declaration, inputs: []const Input, counts: space.Built) !void {
    const proteins = try proteinsOf(allocator, settings, inputs);
    const plain = try plainSpace(allocator, settings, declarations, proteins);
    const policy = settings.identity orelse space.DEFAULT_IDENTITY;
    var targets: std.StringHashMapUnmanaged(void) = .empty;
    var expected: std.ArrayList(PlainPeptide) = .empty;
    for (plain.peptides.values()) |peptide| {
        if (!peptide.forms) continue;
        try expected.append(allocator, peptide);
        if (peptide.role == .target) try targets.put(allocator, try fold(allocator, peptide.residues, policy), {});
    }
    for ([_]Place{ .disk, .memory }) |place| {
        const found = try peptideRows(allocator, settings, inputs, place);
        try std.testing.expectEqual(expected.items.len, found.rows.len);
        inline for (.{ "records", "residues", "occurrences", "skipped", "rejected", "peptidoforms", "targets", "decoys", "collisions" }) |name| {
            try std.testing.expectEqual(@field(counts, name), @field(found.counts, name));
        }
        var previous: ?PeptideRow = null;
        for (found.rows) |row| {
            const key = try std.fmt.allocPrint(allocator, "{s}:{s}", .{ @tagName(row.side), row.residues });
            const want = plain.peptides.get(key) orelse return error.TestUnexpectedResult;
            try std.testing.expect(want.forms);
            try std.testing.expectEqual(baseMass(&settings.modifications, row.residues), row.mass);
            try std.testing.expectEqual(want.ends, row.ends);
            try std.testing.expectEqualSlices([3]usize, want.occurrences.items, row.occurrences);
            const collides = try collidesWithTarget(allocator, settings, &targets, row.side, row.residues);
            try std.testing.expectEqual(collides, row.collision);
            if (previous) |before| {
                try std.testing.expect(before.mass <= row.mass);
                if (before.mass == row.mass) {
                    try std.testing.expect(@intFromEnum(before.side) <= @intFromEnum(row.side));
                    if (before.side == row.side) try std.testing.expect(orderPeptides(before.residues, row.residues) == .lt);
                }
            }
            previous = row;
        }
    }
}

test "[property] - [space file]: peptide rows are the plain construction's distinct peptides, with every occurrence, end, and collision, built with memory and disk scratch" {
    var prng = std.Random.DefaultPrng.init(0x9e97);
    const random = prng.random();
    for (0..300) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const case = try randomCase(allocator, random, trial, 5, false);
        const settings = try definition.init(case.fields, null);
        const counted = try build(allocator, &settings, case.inputs);
        try expectPeptidesMatchOracle(allocator, &settings, case.declarations, case.inputs, counted.counts);
    }
}

const StoredRecord = struct { sequence: []const u8, identifier: []const u8, description: []const u8, role: InputRole, input: u16, number: u32 };

fn storedRecords(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input) ![]StoredRecord {
    var records: std.ArrayList(StoredRecord) = .empty;
    for (inputs, 0..) |input, index| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(allocator, &source, @intCast(index), .strict);
        while (try reader.next()) |record| {
            if (settings.rejects(record.sequence)) continue;
            try records.append(allocator, .{
                .sequence = try allocator.dupe(u8, record.sequence),
                .identifier = try allocator.dupe(u8, record.identifier),
                .description = try allocator.dupe(u8, record.description),
                .role = input.role,
                .input = @intCast(index),
                .number = record.number,
            });
        }
    }
    return records.items;
}

fn spaceFile(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input, sink: ?std.Io.File) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    return spaceFileIn(allocator, settings, inputs, sink, .disk);
}

fn spaceFileIn(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input, sink: ?std.Io.File, place: Place) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, try scratchPlace(allocator, &directory, place));
    defer scratch.deinit();
    var built = try space.Space.init(std.testing.allocator, settings, &scratch);
    defer built.deinit();
    var bytes: zpx_mzpithos.Bytes = .empty;
    defer bytes.deinit(std.testing.allocator);
    var file = try space.FileWriter.init(std.testing.allocator, if (sink) |handle| .{ .file = .{ .file = handle, .io = std.testing.io } } else .{ .memory = &bytes }, &scratch, built.definition);
    defer file.deinit();
    built.file = &file;
    for (inputs) |input| {
        try addText(&built, std.testing.allocator, input.text, input.role);
        var content: streams.ContentHash = .{};
        content.update(input.text);
        try file.input(input.role, content);
    }
    _ = try built.writeFile(&file);
    const out = try allocator.alignedAlloc(u8, .fromByteUnits(zpx_mzpithos.SMALL_ALIGN), bytes.items.len);
    @memcpy(out, bytes.items);
    return out;
}

fn expectedBuckets(rows: u64, least: u64, most: u64) struct { first: u64, shift: u64, count: u64 } {
    if (rows == 0) return .{ .first = 0, .shift = 0, .count = 0 };
    var shift: u64 = 33;
    while (shift > 0) {
        shift -= 1;
        const count = (most >> @intCast(shift)) - (least >> @intCast(shift)) + 1;
        if (rows <= 512 * count) return .{ .first = least >> @intCast(shift), .shift = shift, .count = count };
    }
    return .{ .first = least, .shift = 0, .count = most - least + 1 };
}

const SiteEntries = struct {
    entries: [mods.MAX_DECLARATIONS]usize = undefined,
    len: usize = 0,

    fn of(settings: *const Definition) SiteEntries {
        const plan = &settings.modifications;
        var result: SiteEntries = .{};
        for (0..plan.variable_count) |entry| {
            var taken = false;
            for (plan.variable_residue[0]) |mask| taken = taken or (mask >> @intCast(entry)) & 1 != 0;
            if (!taken) continue;
            result.entries[result.len] = entry;
            result.len += 1;
        }
        return result;
    }

    fn slice(self: *const SiteEntries) []const usize {
        return self.entries[0..self.len];
    }
};

fn rowWidth(settings: *const Definition) u32 {
    return @intCast(12 + SiteEntries.of(settings).len);
}

fn missedInside(sites: []const usize, start: usize, end: usize) u8 {
    var inside: usize = 0;
    for (sites) |site| inside += @intFromBool(site > start and site < end);
    return @intCast(@min(inside, 255));
}

fn expectSites(settings: *const Definition, residues: []const u8, sites: []const u8) !void {
    const columns = SiteEntries.of(settings).slice();
    try std.testing.expectEqual(columns.len, sites.len);
    for (columns, sites) |entry, got| {
        var held: usize = 0;
        for (residues) |letter| held += (settings.modifications.variable_residue[0][letter - 'A'] >> @intCast(entry)) & 1;
        try std.testing.expectEqual(@as(u8, @intCast(@min(held, 255))), got);
    }
}

fn formsAt(forms_of: std.StringHashMapUnmanaged([2]u64), residues: []const u8) [2]u64 {
    return forms_of.get(residues) orelse @as([2]u64, @splat(0));
}

fn expectFileMatchesOracle(allocator: std.mem.Allocator, settings: *const Definition, declarations: []const definition.Declaration, inputs: []const Input, counts: space.Built) !void {
    const bytes = try spaceFile(allocator, settings, inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const file = try zpx_mzpithos.open(allocator, bytes, &diagnostic);
    try zpx_mzpithos.verify(file, &diagnostic);
    try std.testing.expectEqualStrings(space.FILE_KIND, zpx_mzpithos.nameText(&file.kind));
    try std.testing.expectEqual(space.FILE_KIND_VERSION, file.kind_version);
    try std.testing.expectEqual(@as(u32, 0), file.part_index);
    try std.testing.expectEqual(@as(u32, 1), file.part_count);
    try std.testing.expectEqual(@as(u32, 0), file.parent_count);
    try std.testing.expectEqual(@as(u32, 4096), std.mem.readInt(u32, file.bytes[84..88], .little));
    const layout = [_]struct { []const u8, zpx_mzpithos.Layout, u32, zpx_mzpithos.Hint }{
        .{ "definition", .bytes, 1, .none },                  .{ "record.residues.bytes", .bytes, 1, .random },
        .{ "record.residues.offsets", .offsets, 8, .none },   .{ "record.identifier.bytes", .bytes, 1, .none },
        .{ "record.identifier.offsets", .offsets, 8, .none }, .{ "record.role", .unsigned, 1, .none },
        .{ "record.input", .unsigned, 2, .none },             .{ "record.ordinal", .unsigned, 4, .none },
        .{ "record.description.bytes", .bytes, 1, .none },    .{ "record.description.offsets", .offsets, 8, .none },
        .{ "input.role", .unsigned, 1, .none },               .{ "input.size", .unsigned, 8, .none },
        .{ "input.hash", .unsigned, 8, .none },               .{ "peptide.row", .records, rowWidth(settings), .random },
        .{ "peptide.missed", .unsigned, 1, .random },         .{ "peptide.bucket", .unsigned, 4, .none },
        .{ "form.bin.forms", .unsigned, 8, .none },           .{ "form.bin.residues", .unsigned, 8, .none },
        .{ "repeat.peptide", .unsigned, 4, .random },         .{ "repeat.start", .unsigned, 4, .random },
        .{ "meta", .records, 144, .none },
    };
    try std.testing.expectEqual(@as(u32, layout.len), file.section_count);
    for (layout, 0..) |want, index| {
        const entry = file.entry(@intCast(index));
        try std.testing.expectEqualStrings(want[0], zpx_mzpithos.nameText(&entry.name));
        try std.testing.expectEqual(want[1], entry.layout);
        try std.testing.expectEqual(want[2], entry.width);
        try std.testing.expectEqual(want[3], entry.hint);
        try std.testing.expectEqual(@as(u16, 0), entry.merge);
    }
    const section = struct {
        fn of(opened: zpx_mzpithos.File, name: []const u8) []const u8 {
            return opened.sectionBytes(opened.find(name).?);
        }
        fn typed(opened: zpx_mzpithos.File, comptime T: type, name: []const u8) ![]const T {
            return opened.column(T, opened.find(name).?);
        }
    };

    var text: std.Io.Writer.Allocating = .init(allocator);
    try definition.write(settings, &text.writer);
    try std.testing.expectEqualStrings(text.written(), section.of(file, "definition"));

    const records = try storedRecords(allocator, settings, inputs);
    var residues: std.ArrayList(u8) = .empty;
    var identifiers: std.ArrayList(u8) = .empty;
    var descriptions: std.ArrayList(u8) = .empty;
    const record_offsets = try allocator.alloc(u64, records.len + 1);
    const identifier_offsets = try allocator.alloc(u64, records.len + 1);
    const description_offsets = try allocator.alloc(u64, records.len + 1);
    for (records, 0..) |record, index| {
        record_offsets[index] = residues.items.len;
        identifier_offsets[index] = identifiers.items.len;
        description_offsets[index] = descriptions.items.len;
        try residues.appendSlice(allocator, record.sequence);
        try identifiers.appendSlice(allocator, record.identifier);
        try descriptions.appendSlice(allocator, record.description);
        try std.testing.expectEqual(@as(u8, @intFromEnum(record.role)), (try section.typed(file, u8, "record.role"))[index]);
        try std.testing.expectEqual(record.input, (try section.typed(file, u16, "record.input"))[index]);
        try std.testing.expectEqual(record.number, (try section.typed(file, u32, "record.ordinal"))[index]);
    }
    record_offsets[records.len] = residues.items.len;
    identifier_offsets[records.len] = identifiers.items.len;
    description_offsets[records.len] = descriptions.items.len;
    try std.testing.expectEqualStrings(descriptions.items, section.of(file, "record.description.bytes"));
    try std.testing.expectEqualSlices(u8, std.mem.sliceAsBytes(description_offsets), section.of(file, "record.description.offsets"));
    try std.testing.expectEqualStrings(residues.items, section.of(file, "record.residues.bytes"));
    try std.testing.expectEqualStrings(identifiers.items, section.of(file, "record.identifier.bytes"));
    try std.testing.expectEqualSlices(u8, std.mem.sliceAsBytes(record_offsets), section.of(file, "record.residues.offsets"));
    try std.testing.expectEqualSlices(u8, std.mem.sliceAsBytes(identifier_offsets), section.of(file, "record.identifier.offsets"));
    try std.testing.expectEqual(records.len, (try section.typed(file, u8, "record.role")).len);
    for (inputs, 0..) |input, index| {
        try std.testing.expectEqual(@as(u8, @intFromEnum(input.role)), (try section.typed(file, u8, "input.role"))[index]);
        try std.testing.expectEqual(@as(u64, input.text.len), (try section.typed(file, u64, "input.size"))[index]);
        try std.testing.expectEqual(std.hash.XxHash3.hash(0, input.text), (try section.typed(file, u64, "input.hash"))[index]);
    }

    const proteins = try proteinsOf(allocator, settings, inputs);
    const plain = try plainSpace(allocator, settings, declarations, proteins);
    const policy = settings.identity orelse space.DEFAULT_IDENTITY;
    var targets: std.StringHashMapUnmanaged(void) = .empty;
    var rows: std.ArrayList(PlainPeptide) = .empty;
    for (plain.peptides.values()) |peptide| {
        if (!peptide.forms) continue;
        try rows.append(allocator, peptide);
        if (peptide.role == .target) try targets.put(allocator, try fold(allocator, peptide.residues, policy), {});
    }
    const Base = struct {
        plan: *const mods.Plan,
        fn of(self: @This(), residues_of: []const u8) u64 {
            return baseMass(self.plan, residues_of);
        }
        fn less(self: @This(), a: PlainPeptide, b: PlainPeptide) bool {
            const ma = self.of(a.residues);
            const mb = self.of(b.residues);
            if (ma != mb) return ma < mb;
            if (a.role != b.role) return @intFromEnum(a.role) < @intFromEnum(b.role);
            return orderPeptides(a.residues, b.residues) == .lt;
        }
    };
    const base: Base = .{ .plan = &settings.modifications };
    std.mem.sort(PlainPeptide, rows.items, base, Base.less);

    const site_entries = SiteEntries.of(settings);
    const columns = site_entries.slice();
    const width = 12 + columns.len;
    const records_bytes = section.of(file, "peptide.row");
    try std.testing.expectEqual(rows.items.len * width, records_bytes.len);
    const meta_view = section.of(file, "meta");
    const file_first = std.mem.readInt(u64, meta_view[80..88], .little);
    const file_shift: u6 = @intCast(std.mem.readInt(u64, meta_view[88..96], .little));
    const file_firsts = try section.typed(file, u32, "peptide.bucket");
    const row_count = rows.items.len;
    const masses = try allocator.alloc(u64, row_count);
    const starts = try allocator.alloc(u32, row_count);
    const lengths = try allocator.alloc(u16, row_count);
    const flags = try allocator.alloc(u8, row_count);
    const sources = try allocator.alloc(u8, row_count);
    const sites = try allocator.alloc(u8, row_count * columns.len);
    var row_bucket: usize = 0;
    for (0..row_count) |index| {
        while (file_firsts[row_bucket + 1] <= index) row_bucket += 1;
        const record = records_bytes[index * width ..][0..width];
        const offset = std.mem.readInt(u32, record[0..4], .little);
        try std.testing.expect(@as(u64, offset) >> file_shift == 0);
        masses[index] = ((file_first + row_bucket) << file_shift) + offset;
        starts[index] = std.mem.readInt(u32, record[4..8], .little);
        lengths[index] = std.mem.readInt(u16, record[8..10], .little);
        flags[index] = record[10];
        sources[index] = record[11];
        @memcpy(sites[index * columns.len ..][0..columns.len], record[12..]);
    }
    const missed = try section.typed(file, u8, "peptide.missed");
    const repeat_rows = try section.typed(file, u32, "repeat.peptide");
    const repeat_starts = try section.typed(file, u32, "repeat.start");
    try std.testing.expectEqual(rows.items.len, masses.len);
    var repeats: usize = 0;
    var forms_of: std.StringHashMapUnmanaged([2]u64) = .empty;
    for (plain.entries.values()) |entry| {
        if (entry.target != null) continue;
        const slot = try forms_of.getOrPutValue(allocator, entry.residues, .{ 0, 0 });
        slot.value_ptr[@intFromEnum(entry.role)] += 1;
    }
    var forms_total: u64 = 0;
    for (rows.items) |row| {
        if (row.role != .target) continue;
        forms_total += formsAt(forms_of, row.residues)[@intFromEnum(Side.target)];
    }
    try std.testing.expectEqual(counts.targets, forms_total);
    const stated = try statedDeclarations(allocator, declarations);
    const window = settings.mass orelse mass.Window{};
    const standard = mass.Residues.standard();
    var form_masses: std.ArrayList([2]u64) = .empty;
    for (rows.items) |row| {
        if (row.role != .target) continue;
        for (0..4) |ends| {
            if ((row.ends >> @intCast(ends)) & 1 == 0) continue;
            for (try oracle.forms(allocator, &standard, stated.fixed, stated.variable, settings.modifications.max_variable, row.residues, ends & 1 != 0, ends & 2 != 0)) |found| {
                if (found.mass <= 0 or found.mass < window.min or found.mass > window.max orelse std.math.maxInt(mass.Mass)) continue;
                try form_masses.append(allocator, .{ @intCast(found.mass), row.residues.len });
            }
        }
    }
    var form_shift: u6 = 20;
    if (form_masses.items.len > 0) {
        var lightest: u64 = std.math.maxInt(u64);
        var heaviest: u64 = 0;
        for (form_masses.items) |found| {
            lightest = @min(lightest, found[0]);
            heaviest = @max(heaviest, found[0]);
        }
        while ((heaviest >> form_shift) - (lightest >> form_shift) + 1 > 16384) form_shift += 1;
    }
    var form_bins: std.AutoArrayHashMapUnmanaged(u64, [2]u64) = .empty;
    for (form_masses.items) |found| {
        const bin = try form_bins.getOrPutValue(allocator, found[0] >> form_shift, .{ 0, 0 });
        bin.value_ptr.*[0] += 1;
        bin.value_ptr.*[1] += found[1];
    }
    var form_first: u64 = 0;
    var form_last: u64 = 0;
    for (form_bins.keys(), 0..) |bin, at| {
        form_first = if (at == 0) bin else @min(form_first, bin);
        form_last = @max(form_last, bin);
    }
    var want_forms: std.ArrayList(u64) = .empty;
    var want_residues: std.ArrayList(u64) = .empty;
    try want_forms.append(allocator, 0);
    try want_residues.append(allocator, 0);
    if (form_bins.count() > 0) for (form_first..form_last + 1) |bin| {
        const held = form_bins.get(bin) orelse .{ 0, 0 };
        try want_forms.append(allocator, want_forms.items[want_forms.items.len - 1] + held[0]);
        try want_residues.append(allocator, want_residues.items[want_residues.items.len - 1] + held[1]);
    };
    try std.testing.expectEqualSlices(u64, want_forms.items, try section.typed(file, u64, "form.bin.forms"));
    try std.testing.expectEqualSlices(u64, want_residues.items, try section.typed(file, u64, "form.bin.residues"));
    const record_sites = try allocator.alloc([]usize, records.len);
    for (records, record_sites) |record, *slot| {
        const buffer = try allocator.alloc(usize, record.sequence.len);
        slot.* = buffer[0..oracle.sites(settings.rule.rule, record.sequence, buffer)];
    }
    for (rows.items, 0..) |row, index| {
        try std.testing.expectEqual(base.of(row.residues), masses[index]);
        const first = row.occurrences.items[0];
        try std.testing.expectEqual(record_offsets[first[0]] + first[1], starts[index]);
        try std.testing.expectEqual(row.residues.len, lengths[index]);
        const collides = try collidesWithTarget(allocator, settings, &targets, row.role, row.residues);
        const repeated = row.occurrences.items.len > 1;
        var outer: u8 = 0;
        for (row.occurrences.items) |occurrence| {
            const protein = records[occurrence[0]].sequence;
            const initiator = settings.initiator_met and protein.len >= 2 and protein[0] == 'M';
            if (occurrence[1] == 0 or (initiator and occurrence[1] == 1)) outer |= 1;
            if (occurrence[2] == protein.len) outer |= 2;
        }
        try std.testing.expectEqual(row.ends | @as(u8, @intFromBool(collides)) << 4 | @as(u8, @intFromBool(repeated)) << 5 | outer << 6, flags[index]);
        try std.testing.expectEqual(missedInside(record_sites[first[0]], first[1], first[2]), missed[index]);
        try expectSites(settings, row.residues, sites[index * columns.len ..][0..columns.len]);
        var holding: u8 = 0;
        for (row.occurrences.items) |occurrence| holding |= @as(u8, 1) << @intCast(@intFromEnum(records[occurrence[0]].role));
        try std.testing.expectEqual(holding, sources[index]);
        for (row.occurrences.items[1..]) |occurrence| {
            try std.testing.expectEqual(@as(u32, @intCast(index)), repeat_rows[repeats]);
            try std.testing.expectEqual(record_offsets[occurrence[0]] + occurrence[1], repeat_starts[repeats]);
            repeats += 1;
        }
    }
    try std.testing.expectEqual(repeats, repeat_rows.len);

    const least = if (masses.len > 0) masses[0] else 0;
    const most = if (masses.len > 0) masses[masses.len - 1] else 0;
    const buckets = expectedBuckets(masses.len, least, most);
    const firsts = try section.typed(file, u32, "peptide.bucket");
    try std.testing.expectEqual(buckets.count + 1, firsts.len);
    for (firsts, 0..) |first_row, bucket| {
        var want: usize = 0;
        while (want < masses.len and (masses[want] >> @intCast(buckets.shift)) - buckets.first < bucket) want += 1;
        try std.testing.expectEqual(want, first_row);
    }
    var held_forms: [4]u64 = @splat(0);
    for (rows.items) |row| {
        const forms = formsAt(forms_of, row.residues)[@intFromEnum(row.role)];
        var holding: u8 = 0;
        for (row.occurrences.items) |occurrence| holding |= @as(u8, 1) << @intCast(@intFromEnum(records[occurrence[0]].role));
        for (&held_forms, 0..) |*held, role| {
            if ((holding >> @intCast(role)) & 1 != 0) held.* += forms;
        }
    }
    const meta_bytes = section.of(file, "meta");
    const want_meta = [_]u64{ counts.records, counts.residues, counts.rejected, counts.skipped, counts.occurrences, rows.items.len, counts.peptidoforms, counts.targets, counts.decoys, counts.collisions, buckets.first, buckets.shift, form_first, form_shift, held_forms[0], held_forms[1], held_forms[2], held_forms[3] };
    for (want_meta, 0..) |value, at| try std.testing.expectEqual(value, std.mem.readInt(u64, meta_bytes[at * 8 ..][0..8], .little));
}

test "[property] - [space file]: sections hold the plain construction's records, inputs, peptides, repeats, buckets, and counts" {
    var prng = std.Random.DefaultPrng.init(0xf11e);
    const random = prng.random();
    for (0..150) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const case = try randomCase(allocator, random, trial, 5, true);
        const settings = try definition.init(case.fields, null);
        var filled = settings;
        try fillDefaults(&filled);
        const counted = try build(allocator, &filled, case.inputs);
        try expectFileMatchesOracle(allocator, &filled, case.declarations, case.inputs, counted.counts);
    }
}

test "[property] - [space file]: a file with rows past the writer's first 64 KiB batch matches the plain construction's sections" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const declarations = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
    };
    var settings = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .missed = 2,
        .length = .{ .min = 6, .max = 30 },
        .modifications = &declarations,
        .max_variable = 2,
    }, null);
    try fillDefaults(&settings);
    const inputs = [_]Input{.{ .role = .target, .text = try randomFasta(allocator, 0xba7c, 8, 6000) }};
    const built = try peptideRows(allocator, &settings, &inputs, .memory);
    try std.testing.expect(built.rows.len * 10 > 64 << 10);
    try expectFileMatchesOracle(allocator, &settings, &declarations, &inputs, built.counts);
}

fn expectReaderMatchesBuild(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const Input, random: std.Random) !void {
    const bytes = try spaceFile(allocator, settings, inputs, null);
    const built = try peptideRows(allocator, settings, inputs, .memory);
    const records = try storedRecords(allocator, settings, inputs);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.open(allocator, bytes, &diagnostic);
    defer reader.deinit();
    try std.testing.expectEqual(built.rows.len, reader.rowCount());
    try std.testing.expectEqual(built.counts.peptidoforms, reader.counts.peptidoforms);
    try std.testing.expectEqual(built.counts.collisions, reader.counts.collisions);
    const generate = (settings.decoys orelse space.DEFAULT_DECOYS).method != .none;
    var decoy_buffer: [256]u8 = undefined;
    const window_decoys = try allocator.alloc(u8, reader.decoyBound());
    for (built.rows, 0..) |want, index| {
        const found = try reader.row(index);
        try std.testing.expectEqualStrings(want.residues, found.residues);
        try std.testing.expectEqualStrings(want.residues, try reader.rowResidues(index));
        try std.testing.expectEqual(want.mass, found.mass);
        try std.testing.expectEqual(want.ends, found.ends);
        try std.testing.expectEqual(want.collision, found.collision);
        try std.testing.expectEqual(want.occurrences.len > 1, found.repeated);
        var holding: std.EnumSet(InputRole) = .{};
        var starts = false;
        var ends = false;
        var each = try reader.occurrences(index, found);
        var alone = try reader.occurrencesAt(index);
        for (want.occurrences) |occurrence| {
            const got = (try each.next()).?;
            try std.testing.expectEqual(occurrence, [3]usize{ got.record, got.start, got.end });
            const by_index = (try alone.next()).?;
            try std.testing.expectEqual(occurrence, [3]usize{ by_index.record, by_index.start, by_index.end });
            const protein = records[occurrence[0]];
            holding.insert(protein.role);
            starts = starts or occurrence[1] == 0 or (occurrence[1] == 1 and settings.initiator_met and protein.sequence[0] == 'M');
            ends = ends or occurrence[2] == protein.sequence.len;
        }
        try std.testing.expectEqual(null, try each.next());
        try std.testing.expectEqual(null, try alone.next());
        try std.testing.expectEqual(holding.bits.mask, found.sources.bits.mask);
        try std.testing.expectEqual(@as(usize, want.residues.len), reader.rowLength(index));
        try std.testing.expectEqual(@as(u8, holding.bits.mask), reader.rowSources(index));
        try std.testing.expectEqual([2]bool{ starts, ends }, [2]bool{ found.starts_protein, found.ends_protein });
        try std.testing.expectEqual([2]bool{ starts, ends }, [2]bool{ reader.rowStartsProtein(index), reader.rowEndsProtein(index) });
        try std.testing.expectEqual(want.collision, reader.rowCollision(index));
        try expectSites(settings, want.residues, reader.rowSites(index));
        if (reader.decoyResidues(found, &decoy_buffer)) |residues| {
            try std.testing.expect(generate);
            const reversed = try reverseForm(allocator, found.residues, keptOf(settings));
            try std.testing.expectEqualStrings(reversed.residues, residues);
            var by_index: [256]u8 = undefined;
            try std.testing.expectEqualStrings(reversed.residues, (try reader.decoyResiduesAt(index, &by_index)).?);
        } else {
            try std.testing.expect(!generate);
            try std.testing.expectEqual(null, try reader.decoyResiduesAt(index, &decoy_buffer));
        }
    }
    for (records, 0..) |want, index| {
        const found = try reader.record(index);
        try std.testing.expectEqualStrings(want.sequence, found.residues);
        try std.testing.expectEqualStrings(want.identifier, found.identifier);
        try std.testing.expectEqual(want.role, found.role);
        try std.testing.expectEqual(want.input, found.input);
        try std.testing.expectEqual(want.number, found.ordinal);
        try std.testing.expectEqualStrings(want.description, found.description);
        const gene_at = std.mem.indexOf(u8, want.description, "GN=");
        if (gene_at) |at| {
            const value = want.description[at + 3 ..];
            try std.testing.expectEqualStrings(value[0 .. std.mem.indexOfScalar(u8, value, ' ') orelse value.len], found.gene() orelse return error.TestUnexpectedResult);
        } else try std.testing.expectEqual(null, found.gene());
    }
    for (0..20) |_| {
        const pick = struct {
            fn bound(rows: []const PeptideRow, chooser: std.Random) u64 {
                if (rows.len == 0 or chooser.boolean()) return chooser.uintLessThan(u64, 6000 * mass.PER_DALTON);
                const base = rows[chooser.uintLessThan(usize, rows.len)].mass;
                return switch (chooser.uintLessThan(u8, 3)) {
                    0 => base,
                    1 => base -| 1,
                    else => base +| 1,
                };
            }
        };
        var low = pick.bound(built.rows, random);
        var high = pick.bound(built.rows, random);
        if (high < low) std.mem.swap(u64, &low, &high);
        const window = reader.window(low, high);
        var start: usize = 0;
        while (start < built.rows.len and built.rows[start].mass < low) start += 1;
        var end = start;
        while (end < built.rows.len and built.rows[end].mass <= high) end += 1;
        try std.testing.expectEqual(start, window.start);
        try std.testing.expectEqual(end, window.end);
        var candidates = space.FileCandidates.init(&reader, low, high, window_decoys);
        for (start..end) |index| {
            const want = try reader.row(index);
            const target = (try candidates.next()) orelse return error.TestUnexpectedResult;
            try std.testing.expectEqual(index, target.row);
            try std.testing.expect(!target.decoy);
            try std.testing.expectEqualStrings(want.residues, target.residues);
            try std.testing.expectEqual(want.mass, target.mass);
            try std.testing.expectEqual(want.missed, reader.rowMissed(target.row));
            try std.testing.expectEqualSlices(u8, want.sites, target.sites);
            try std.testing.expectEqual(want.ends, target.ends);
            try std.testing.expectEqual(want.collision, target.collision);
            if (!generate or want.sources.contains(.decoy)) continue;
            const decoy_side = (try candidates.next()) orelse return error.TestUnexpectedResult;
            try std.testing.expectEqual(index, decoy_side.row);
            try std.testing.expect(decoy_side.decoy);
            const reversed = try reverseForm(allocator, want.residues, keptOf(settings));
            try std.testing.expectEqualStrings(reversed.residues, decoy_side.residues);
            try std.testing.expectEqual(want.collision, decoy_side.collision);
        }
        try std.testing.expectEqual(null, try candidates.next());
    }
}

test "[property] - [space file]: the reader gives back the build's peptides, occurrences, records, decoys, and mass windows" {
    var prng = std.Random.DefaultPrng.init(0x4ead);
    const random = prng.random();
    const alphabet = "MSTYKRPQNCEDGAIL";
    for (0..120) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const pool = try randomPool(allocator, random);
        const plan = pool.plan;
        const declarations = pool.declarations;
        const decoy_input = trial % 5 == 0;
        var inputs: std.ArrayList(Input) = .empty;
        for (0..1 + random.uintLessThan(usize, 3)) |index| {
            var text: std.ArrayList(u8) = .empty;
            for (0..1 + random.uintLessThan(usize, 4)) |record| {
                switch (record % 3) {
                    0 => try text.print(allocator, ">p{d}_{d}\n", .{ index, record }),
                    1 => try text.print(allocator, ">p{d}_{d} Kinase {d} OS=Homo sapiens GN=K{d} PE=1\n", .{ index, record, record, index }),
                    else => try text.print(allocator, ">p{d}_{d} uncharacterized protein\n", .{ index, record }),
                }
                for (0..random.uintLessThan(usize, 20)) |_| try text.append(allocator, alphabet[random.uintLessThan(usize, alphabet.len)]);
                if (random.boolean()) try text.appendSlice(allocator, "AIKSLR");
                try text.append(allocator, '\n');
            }
            const role: InputRole = if (index == 0) .target else if (decoy_input and index == 1) .decoy else if (random.boolean()) .contaminant else .entrapment;
            try inputs.append(allocator, .{ .role = role, .text = text.items });
        }
        var settings = try definition.init(.{
            .rule = try rules.resolve(PROFILES[random.uintLessThan(usize, PROFILES.len)]),
            .specificity = if (random.boolean()) .full else .semi,
            .missed = random.uintLessThan(usize, 3),
            .length = .{ .min = 1 + random.uintLessThan(usize, 3), .max = null },
            .modifications = declarations,
            .max_variable = if (plan.hasVariable()) random.uintLessThan(usize, 3) else null,
            .decoys = .{ .method = if (decoy_input) .none else generatedMethod(random) },
            .identity = if (random.boolean()) .il else .exact,
        }, null);
        try settings.fill(settings.decoys.?, settings.identity.?);
        try expectReaderMatchesBuild(allocator, &settings, inputs.items, random);
    }
}

test "[property] - [space file]: the table and count line match the job's output, and entry ids, ranks, mass ranges, and row seeks agree with it" {
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const dir = try directory.dir.realPathFileAlloc(io, ".", std.testing.allocator);
    defer std.testing.allocator.free(dir);
    var prng = std.Random.DefaultPrng.init(0x7ab1e);
    const random = prng.random();
    const alphabet = "MSTYKRPQNCEDGAILX";
    for (0..200) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const pool = try randomPool(allocator, random);
        const plan = pool.plan;
        const declarations = pool.declarations;
        const decoy_input = trial % 5 == 0;
        var list: std.ArrayList(streams.Input) = .empty;
        for (0..1 + random.uintLessThan(usize, 3)) |index| {
            var text: std.ArrayList(u8) = .empty;
            for (0..1 + random.uintLessThan(usize, 4)) |record| {
                try text.print(allocator, ">p{d}_{d}\n", .{ index, record });
                if (random.boolean()) try text.append(allocator, 'M');
                if (random.uintLessThan(u8, 4) == 0) try text.appendSlice(allocator, "AIKSLR");
                for (0..random.uintLessThan(usize, 24)) |_| try text.append(allocator, alphabet[random.uintLessThan(usize, alphabet.len)]);
                if (random.boolean()) try text.appendSlice(allocator, "AIKSLR");
                try text.append(allocator, '\n');
            }
            const name = try std.fmt.allocPrint(allocator, "input-{d}.fa", .{index});
            try directory.dir.writeFile(io, .{ .sub_path = name, .data = text.items });
            const role: InputRole = if (index == 0) .target else if (decoy_input and index == 1) .decoy else if (random.boolean()) .contaminant else .entrapment;
            try list.append(allocator, .{ .path = try std.fs.path.join(allocator, &.{ dir, name }), .role = role });
        }
        const low = random.uintLessThan(u64, 1500) * mass.PER_DALTON;
        const settings = try definition.init(.{
            .rule = try rules.resolve(PROFILES[random.uintLessThan(usize, PROFILES.len)]),
            .specificity = if (random.boolean()) .full else .semi,
            .missed = random.uintLessThan(usize, 3),
            .length = .{ .min = 1 + random.uintLessThan(usize, 3), .max = null },
            .initiator_met = random.boolean(),
            .ambiguity = if (random.uintLessThan(u8, 4) == 0) .reject else .skip,
            .mass = if (random.boolean()) null else .{ .min = low, .max = low + random.uintLessThan(u64, 2500) * mass.PER_DALTON },
            .modifications = declarations,
            .max_variable = if (plan.hasVariable()) random.uintLessThan(usize, 3) else null,
            .decoys = .{ .method = if (decoy_input or random.uintLessThan(u8, 4) == 0) .none else generatedMethod(random) },
            .identity = if (random.boolean()) .il else .exact,
        }, null);
        var failure: Failure = .{};
        const table = try spaceOutput(allocator, list.items, &settings, null, null, .tsv, &failure);
        const count = try spaceOutput(allocator, list.items, &settings, null, null, .count, &failure);
        var bytes: zpx_mzpithos.Bytes = .empty;
        _ = try spaceOutput(allocator, list.items, &settings, null, null, .{ .mzpithos = .{ .memory = &bytes } }, &failure);
        var diagnostic: zpx_mzpithos.Diagnostic = .{};
        var reader = try space.FileReader.open(allocator, bytes.items, &diagnostic);
        defer reader.deinit();
        var rendered: std.Io.Writer.Allocating = .init(allocator);
        try reader.writeTable(io, &rendered.writer);
        try std.testing.expectEqualStrings(table, rendered.written());
        var line: std.Io.Writer.Allocating = .init(allocator);
        try reader.writeCountLine(&line.writer);
        const job_inputs = try streams.Inputs.init(list.items);
        if (try reader.holdings()) |holdings| try space.writeHoldings(&line.writer, &holdings, &job_inputs);
        try std.testing.expectEqualStrings(count, line.written());

        var entries = try space.FileEntries.init(allocator, io, &reader, .{ .start = 0, .end = reader.rowCount() });
        defer entries.deinit();
        var table_entries: std.ArrayList(space.FileEntry) = .empty;
        var previous: ?space.FileEntry = null;
        var id: u64 = 0;
        while (try entries.next()) |entry| : (id += 1) {
            try std.testing.expectEqual(id, entry.id);
            var rank: u32 = 0;
            if (previous) |seen| {
                if (seen.row == entry.row and seen.side == entry.side and std.mem.eql(u8, seen.residues, entry.residues)) rank = seen.rank + 1;
            }
            try std.testing.expectEqual(rank, entry.rank);
            previous = entry;
            var kept = entry;
            kept.residues = try allocator.dupe(u8, entry.residues);
            try table_entries.append(allocator, kept);
        }
        try expectPeptidoformsInMassOrder(allocator, &reader, table_entries.items, random);
        var single = try space.FileEntries.init(allocator, io, &reader, .{ .start = 0, .end = 0 });
        defer single.deinit();
        for (0..reader.rowCount()) |row| {
            single.seek(.{ .start = row, .end = row + 1 });
            var at: usize = 0;
            while (try single.next()) |entry| {
                while (at < table_entries.items.len and table_entries.items[at].row != row) at += 1;
                const want = if (at < table_entries.items.len) table_entries.items[at] else return error.TestUnexpectedResult;
                at += 1;
                try std.testing.expectEqual(want.side, entry.side);
                try std.testing.expectEqualStrings(want.residues, entry.residues);
                try std.testing.expectEqual(std.math.Order.eq, mods.Placement.order(&want.placement, &entry.placement));
                try std.testing.expectEqual(want.mass, entry.mass);
                try std.testing.expectEqual(want.rank, entry.rank);
                try std.testing.expectEqual(want.collision, entry.collision);
                if (row % 2 == 1) break;
            }
            if (row % 2 == 1) continue;
            while (at < table_entries.items.len and table_entries.items[at].row != row) at += 1;
            try std.testing.expectEqual(table_entries.items.len, at);
        }
        const rows = reader.rowCount();
        single.seek(.{ .start = rows, .end = rows + 3 });
        try std.testing.expectEqual(null, try single.next());
        single.seek(.{ .start = rows + 5, .end = 0 });
        try std.testing.expectEqual(null, try single.next());
        var past = try space.FileEntries.init(allocator, io, &reader, .{ .start = rows + 1, .end = rows + 9 });
        defer past.deinit();
        try std.testing.expectEqual(null, try past.next());
    }
}

fn expectFormMass(reader: *const space.FileReader, residues: []const u8, placement: *const mods.Placement, form_mass: u64) !void {
    const plan = &reader.set.modifications;
    const residue_masses = mass.Residues.standard();
    var slot_masses: [256]mass.Delta = undefined;
    const slots = reader.set.slotMasses(residues, placement, &slot_masses);
    var total: i128 = mass.WATER;
    var placed: usize = 0;
    for (0..residues.len + 2) |slot| {
        var id: ?mods.Id = null;
        if (placed < placement.len and placement.slots[placed] == slot) {
            id = placement.ids[placed];
            placed += 1;
        } else if (slot >= 1 and slot <= residues.len) {
            const fixed = plan.fixed_residue[0][residues[slot - 1] - 'A'];
            if (fixed != 0) id = .fixed(fixed - 1);
        }
        const residue = if (slot == 0 or slot > residues.len) 0 else residue_masses.of(residues[slot - 1]);
        const at_slot = @as(mass.Delta, @intCast(residue)) + if (id) |held| plan.modification(held).delta else 0;
        try std.testing.expectEqual(at_slot, slots[slot]);
        total += at_slot;
    }
    try std.testing.expectEqual(placement.len, placed);
    try std.testing.expectEqual(residues.len + 2, slots.len);
    try std.testing.expectEqual(@as(i128, form_mass), total);
}

fn expectPeptidoformsInMassOrder(allocator: std.mem.Allocator, reader: *space.FileReader, table_entries: []const space.FileEntry, random: std.Random) !void {
    const Keyed = struct {
        entry: space.FileEntry,
        rank: u32,
        generated: bool,

        fn before(_: void, a: @This(), b: @This()) bool {
            if (a.entry.mass != b.entry.mass) return a.entry.mass < b.entry.mass;
            if (a.entry.row != b.entry.row) return a.entry.row < b.entry.row;
            if (a.rank != b.rank) return a.rank < b.rank;
            return !a.generated and b.generated;
        }
    };
    const generated = reader.decoy_method != .none;
    const expected = try allocator.alloc(Keyed, table_entries.len);
    for (table_entries, expected) |entry, *keyed| {
        const is_generated = generated and entry.side == .decoy;
        const target_rank = if (is_generated) table_entries[@intCast(entry.pair orelse return error.TestUnexpectedResult)].rank else entry.rank;
        keyed.* = .{ .entry = entry, .rank = target_rank, .generated = is_generated };
    }
    std.mem.sort(Keyed, expected, {}, Keyed.before);
    const Range = struct { low: u64, high: u64 };
    var ranges: std.ArrayList(Range) = .empty;
    try ranges.append(allocator, .{ .low = 0, .high = std.math.maxInt(u64) });
    const parts = try allocator.alloc(u64, 2 + random.uintLessThan(usize, 4));
    const cost: space.PartCost = .{ .per_form = random.uintLessThan(u64, 3), .per_residue = random.uintLessThan(u64, 2) };
    reader.parts(parts, cost);
    for (parts[0 .. parts.len - 1], parts[1..]) |low, high| try ranges.append(allocator, .{ .low = low, .high = high });
    const last = reader.form_residues.len - 1;
    const weighed = struct {
        fn at(file: *const space.FileReader, weights: space.PartCost, entry: usize) u128 {
            return @as(u128, file.form_forms[entry]) * weights.per_form + @as(u128, file.form_residues[entry]) * weights.per_residue;
        }
    };
    const total = weighed.at(reader, cost, last);
    for (parts[1 .. parts.len - 1], 1..) |edge, part| {
        const want = total * part / (parts.len - 1);
        const bin: usize = @intCast((edge >> reader.form_shift) - reader.form_first);
        try std.testing.expectEqual(edge, (reader.form_first + bin) << reader.form_shift);
        try std.testing.expect(weighed.at(reader, cost, bin) >= want or bin == last);
        if (bin > 0) try std.testing.expect(weighed.at(reader, cost, bin - 1) < want);
    }
    const low = random.uintLessThan(u64, 3000) * mass.PER_DALTON;
    try ranges.append(allocator, .{ .low = low, .high = low + random.uintLessThan(u64, 1000) * mass.PER_DALTON });
    if (expected.len > 0) {
        const exact = expected[random.uintLessThan(usize, expected.len)].entry.mass;
        try ranges.append(allocator, .{ .low = exact, .high = exact + 1 });
        try ranges.append(allocator, .{ .low = exact, .high = exact });
        try ranges.append(allocator, .{ .low = 0, .high = exact });
    }
    var keys = try space.FileKeys.init(allocator, std.testing.io, reader);
    defer keys.deinit();
    try std.testing.expectEqual(null, try keys.get(.{ .row = @intCast(reader.rowCount()), .rank = 0, .decoy = false }));
    var at_part: usize = 0;
    for (ranges.items, 0..) |range, index| {
        var forms = try space.FilePeptidoforms.init(allocator, std.testing.io, reader, range.low, range.high);
        defer forms.deinit();
        for (expected) |want| {
            if (want.entry.mass < range.low or want.entry.mass >= range.high) continue;
            if (index > 0 and index < parts.len) at_part += 1;
            const got = (try forms.next()) orelse return error.TestUnexpectedResult;
            try std.testing.expectEqual(want.entry.row, got.row);
            try std.testing.expectEqual(want.rank, got.rank);
            try std.testing.expectEqual(want.generated, got.decoy);
            try std.testing.expectEqual(want.entry.side, got.side);
            try std.testing.expectEqualStrings(want.entry.residues, got.residues);
            try std.testing.expectEqual(std.math.Order.eq, mods.Placement.order(&want.entry.placement, &got.placement));
            try std.testing.expectEqual(want.entry.mass, got.mass);
            try std.testing.expectEqual(want.entry.collision, got.collision);
            if (index > 0) continue;
            try expectFormMass(reader, got.residues, &got.placement, got.mass);
            const kept = got;
            const residues = try allocator.dupe(u8, got.residues);
            const resolved = (try keys.get(kept.key())) orelse return error.TestUnexpectedResult;
            try std.testing.expectEqualStrings(residues, resolved.residues);
            try std.testing.expectEqual(std.math.Order.eq, mods.Placement.order(&kept.placement, &resolved.placement));
            try std.testing.expectEqual(kept.mass, resolved.mass);
            try std.testing.expectEqual(kept.side, resolved.side);
            try std.testing.expectEqual(kept.collision, resolved.collision);
            try std.testing.expectEqual(kept.key(), resolved.key());
            const partner = try keys.get(kept.key().pair());
            if (generated and !(kept.side == .decoy and !kept.decoy)) {
                const found = partner orelse return error.TestUnexpectedResult;
                try std.testing.expectEqual(kept.key().pair(), found.key());
                try std.testing.expectEqual(kept.mass, found.mass);
            } else try std.testing.expectEqual(null, partner);
        }
        try std.testing.expectEqual(null, try forms.next());
    }
    try std.testing.expectEqual(expected.len, at_part);
}

test "[integration] - [space file]: a form held only at protein ends counts only those occurrences, read from the file as in the table" {
    const io = std.testing.io;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "ends.fa", .data = ">a\nAIKSLR\n>b\nGKAIKSLR\n>c\nMAIKR\n" });
    const dir = try directory.dir.realPathFileAlloc(io, ".", allocator);
    const inputs = [_]streams.Input{.{ .path = try std.fs.path.join(allocator, &.{ dir, "ends.fa" }), .role = .target }};
    for ([_]bool{ false, true }) |initiator_met| {
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .initiator_met = initiator_met,
            .modifications = &.{.{ .kind = .variable, .text = "[Acetyl]@Protein-N-term,K" }},
            .max_variable = 1,
            .decoys = .{ .method = .@"enzyme-reverse" },
            .identity = .il,
        }, null);
        var failure: Failure = .{};
        const table = try spaceOutput(allocator, &inputs, &settings, null, null, .tsv, &failure);
        var bytes: zpx_mzpithos.Bytes = .empty;
        _ = try spaceOutput(allocator, &inputs, &settings, null, null, .{ .mzpithos = .{ .memory = &bytes } }, &failure);
        var diagnostic: zpx_mzpithos.Diagnostic = .{};
        var reader = try space.FileReader.open(allocator, bytes.items, &diagnostic);
        defer reader.deinit();
        var rendered: std.Io.Writer.Allocating = .init(allocator);
        try reader.writeTable(io, &rendered.writer);
        try std.testing.expectEqualStrings(table, rendered.written());
        const acetylated = std.mem.indexOf(u8, table, "\t[Acetyl]-AIK\t").?;
        const fields = table[acetylated..][0..std.mem.indexOfScalar(u8, table[acetylated..], '\n').?];
        try std.testing.expect(std.mem.indexOf(u8, fields, if (initiator_met) "\t2\t2\ttarget\t" else "\t1\t1\ttarget\t") != null);
        try std.testing.expectEqual(@as(?u16, 1), reader.accession(.variable(0)));
    }
}

fn reseal(bytes: []u8) void {
    const sections = std.mem.readInt(u32, bytes[60..64], .little);
    const parents = std.mem.readInt(u32, bytes[72..76], .little);
    const frame: usize = @intCast(@min(zpx_mzpithos.frameBytes(sections, parents).?, bytes.len));
    std.mem.writeInt(u64, bytes[104..112], std.hash.XxHash3.hash(0, bytes[zpx_mzpithos.HEADER_BYTES..frame]), .little);
    std.mem.writeInt(u64, bytes[120..128], std.hash.XxHash3.hash(0, bytes[0..120]), .little);
}

fn withSection(allocator: std.mem.Allocator, good: []align(zpx_mzpithos.SMALL_ALIGN) const u8, changed: u32, width: u32) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const file = try zpx_mzpithos.open(allocator, good, &diagnostic);
    var bytes: zpx_mzpithos.Bytes = .empty;
    var writer = try zpx_mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = space.FILE_KIND, .kind_version = space.FILE_KIND_VERSION, .section_count = file.section_count });
    defer writer.deinit();
    for (0..file.section_count) |index| {
        const entry = file.entry(@intCast(index));
        const data = file.sectionBytes(@intCast(index));
        const keep = index != changed;
        try writer.section(zpx_mzpithos.nameText(&entry.name), entry.layout, if (keep) entry.width else width, entry.hint, if (keep) data else data[0 .. data.len - data.len % width]);
    }
    _ = try writer.finish();
    return bytes.items;
}

fn withBytes(allocator: std.mem.Allocator, good: []align(zpx_mzpithos.SMALL_ALIGN) const u8, changed: u32, at: usize, value: []const u8) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const file = try zpx_mzpithos.open(allocator, good, &diagnostic);
    const copy = try allocator.dupe(u8, file.sectionBytes(changed));
    @memcpy(copy[at..][0..value.len], value);
    return withData(allocator, good, changed, copy);
}

fn withData(allocator: std.mem.Allocator, good: []align(zpx_mzpithos.SMALL_ALIGN) const u8, changed: u32, replaced: []const u8) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const file = try zpx_mzpithos.open(allocator, good, &diagnostic);
    var bytes: zpx_mzpithos.Bytes = .empty;
    var writer = try zpx_mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = space.FILE_KIND, .kind_version = space.FILE_KIND_VERSION, .section_count = file.section_count });
    defer writer.deinit();
    for (0..file.section_count) |index| {
        const entry = file.entry(@intCast(index));
        try writer.section(zpx_mzpithos.nameText(&entry.name), entry.layout, entry.width, entry.hint, if (index == changed) replaced else file.sectionBytes(@intCast(index)));
    }
    _ = try writer.finish();
    return bytes.items;
}

test "[unit] - [space file]: input roles store bytes 0 through 3 for target, contaminant, entrapment, and decoy" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .decoys = .{ .method = .none } }, null);
    const inputs = [_]Input{
        .{ .role = .target, .text = ">t\nMKAK\n" },
        .{ .role = .contaminant, .text = ">c\nGKR\n" },
        .{ .role = .entrapment, .text = ">e\nAAKR\n" },
        .{ .role = .decoy, .text = ">d\nPKR\n" },
    };
    const bytes = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const file = try zpx_mzpithos.open(allocator, bytes, &diagnostic);
    const want = [_]u8{ 0, 1, 2, 3 };
    try std.testing.expectEqualSlices(u8, &want, try file.column(u8, file.find("record.role").?));
    try std.testing.expectEqualSlices(u8, &want, try file.column(u8, file.find("input.role").?));
}

test "[unit] - [space file]: residues are stored uppercase and the description without its surrounding blanks" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .decoys = .{ .method = .none } }, null);
    try fillDefaults(&settings);
    const inputs = [_]Input{.{ .role = .target, .text = ">p1   Mixed Case protein  \nmkwvk\n" }};
    const bytes = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.open(allocator, bytes, &diagnostic);
    defer reader.deinit();
    const found = try reader.record(0);
    try std.testing.expectEqualStrings("MKWVK", found.residues);
    try std.testing.expectEqualStrings("p1", found.identifier);
    try std.testing.expectEqualStrings("Mixed Case protein", found.description);
    const counted = try build(allocator, &settings, &inputs);
    try expectFileMatchesOracle(allocator, &settings, &[_]definition.Declaration{}, &inputs, counted.counts);
}

test "[failure] - [space file]: under reject, records holding ambiguity codes are left out of the record sections and counted as rejected" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .ambiguity = .reject }, null);
    try fillDefaults(&settings);
    const inputs = [_]Input{.{ .role = .target, .text = ">p1\nMKWVTFISLLK\n>p2\nMKBWK\n>p3\nAAKLR\n>p4\nJKR\n" }};
    const counted = try build(allocator, &settings, &inputs);
    try std.testing.expectEqual(@as(u64, 4), counted.counts.records);
    try std.testing.expectEqual(@as(u64, 2), counted.counts.rejected);
    try expectFileMatchesOracle(allocator, &settings, &[_]definition.Declaration{}, &inputs, counted.counts);
}

test "[integration] - [space file]: the fixture's file holds the sections the contract gives, under a pinned identity" {
    const io = std.testing.io;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const dir = try directory.dir.realPathFileAlloc(io, ".", allocator);
    const path = try std.fs.path.join(allocator, &.{ dir, "digest.mzpithos" });
    const printed = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", path });
    try std.testing.expectEqualStrings("records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\ttargets=5\tdecoys=5\tcollisions=4\tidentity=340841da04ba895c\n", printed);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.openPath(allocator, io, path, &diagnostic);
    defer reader.deinit();
    try zpx_mzpithos.verify(reader.frame, &diagnostic);
    try std.testing.expectEqual(@as(u64, PINNED_IDENTITY), reader.identity());
    try std.testing.expectEqualStrings(
        \\{"schema":"zpx.definition.v3","rule":"trypsin","specificity":"full","missed":0,"length":{"min":1,"max":null},"initiator_met":false,"ambiguity":"skip","mass":null,"fixed":[],"variable":[],"max_variable":null,"strict_sites":false,"decoys":{"method":"enzyme-reverse","collisions":"flag"},"identity":"il"}
    , reader.frame.sectionBytes(reader.frame.find("definition").?));

    try std.testing.expectEqualStrings("MKWKRPAAKAAKRPAAKRP", reader.residues);
    try std.testing.expectEqualSlices(i64, &.{ 0, 9, 9, 14, 19 }, reader.record_offsets);
    try std.testing.expectEqualStrings("alphaemptylowercaselowercase", reader.identifiers);
    try std.testing.expectEqualSlices(i64, &.{ 0, 5, 10, 19, 28 }, reader.identifier_offsets);
    try std.testing.expectEqualStrings("first proteinrecordduplicateduplicate", reader.descriptions);
    try std.testing.expectEqualSlices(i64, &.{ 0, 13, 19, 28, 37 }, reader.description_offsets);
    try std.testing.expectEqualSlices(u8, &.{ 0, 0, 0, 0 }, reader.record_roles);
    try std.testing.expectEqualSlices(u16, &.{ 0, 0, 0, 0 }, reader.record_inputs);
    try std.testing.expectEqualSlices(u32, &.{ 0, 1, 2, 3 }, reader.record_ordinals);

    const fasta_bytes = try std.Io.Dir.cwd().readFileAlloc(io, "tests/data/digest.fa", allocator, .unlimited);
    try std.testing.expectEqualSlices(u8, &.{0}, reader.input_roles);
    try std.testing.expectEqualSlices(u64, &.{100}, reader.input_sizes);
    try std.testing.expectEqualSlices(u64, &.{std.hash.XxHash3.hash(0, fasta_bytes)}, reader.input_hashes);

    const masses = [_]u64{ 271_164_439_549, 277_146_012_778, 288_179_755_260, 332_184_840_641, 541_333_630_126 };
    const offsets = [_]u32{ 581_499_901, 2_268_105_834, 416_946_428, 1_472_358_849, 167_750_830 };
    const starts = [_]u32{ 12, 0, 9, 2, 4 };
    const lengths = [_]u16{ 2, 2, 3, 2, 5 };
    const flags = [_]u8{ 0xb1, 0x51, 0x71, 0x11, 0x81 };
    try std.testing.expectEqual(@as(usize, 12), reader.row_width);
    const records_bytes = reader.frame.sectionBytes(reader.frame.find("peptide.row").?);
    try std.testing.expectEqual(@as(usize, 60), records_bytes.len);
    for (0..5) |index| {
        const record = records_bytes[index * 12 ..][0..12];
        try std.testing.expectEqual(offsets[index], std.mem.readInt(u32, record[0..4], .little));
        try std.testing.expectEqual(starts[index], std.mem.readInt(u32, record[4..8], .little));
        try std.testing.expectEqual(lengths[index], std.mem.readInt(u16, record[8..10], .little));
        try std.testing.expectEqual(flags[index], record[10]);
        try std.testing.expectEqual(@as(u8, 1), record[11]);
        try std.testing.expectEqual(masses[index], reader.rowMass(index));
    }
    try std.testing.expectEqualSlices(u8, &.{ 0, 0, 0, 0, 0 }, reader.missed);
    try std.testing.expectEqual(@as(usize, 65), reader.buckets.len);
    for (reader.buckets, 0..) |first_row, bucket| {
        const want: u32 = if (bucket >= 64) 5 else if (bucket >= 15) 4 else if (bucket >= 5) 3 else if (bucket >= 2) 2 else if (bucket >= 1) 1 else 0;
        try std.testing.expectEqual(want, first_row);
    }
    try std.testing.expectEqual(@as(u64, 16_162), reader.form_first);
    try std.testing.expectEqual(@as(u6, 24), reader.form_shift);
    try std.testing.expectEqual(@as(usize, 16_105), reader.form_residues.len);
    for (reader.form_residues, reader.form_forms, 0..) |before, forms_before, entry| {
        const want: u64 = if (entry >= 16_104) 14 else if (entry >= 3_638) 9 else if (entry >= 1_015) 7 else if (entry >= 358) 4 else if (entry >= 1) 2 else 0;
        try std.testing.expectEqual(want, before);
        const want_forms: u64 = if (entry >= 16_104) 5 else if (entry >= 3_638) 4 else if (entry >= 1_015) 3 else if (entry >= 358) 2 else if (entry >= 1) 1 else 0;
        try std.testing.expectEqual(want_forms, forms_before);
    }
    try std.testing.expectEqualSlices(u32, &.{ 0, 2 }, reader.repeat_rows);
    try std.testing.expectEqualSlices(u32, &.{ 17, 14 }, reader.repeat_starts);

    const counts = reader.counts;
    try std.testing.expectEqual([10]u64{ 4, 19, 0, 0, 7, 5, 7, 5, 5, 4 }, [10]u64{ counts.records, counts.residues, counts.rejected, counts.skipped, counts.occurrences, reader.rowCount(), counts.peptidoforms, counts.targets, counts.decoys, counts.collisions });
    try std.testing.expectEqual(@as(u64, 63), reader.first);
    try std.testing.expectEqual(@as(u6, 32), reader.shift);
}

const PINNED_IDENTITY = 0x340841da04ba895c;

test "[integration] - [space file]: a mapped file reads as the bytes it holds, mapped here or by another, its pages released or not, and an empty file is refused" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const io = std.testing.io;
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    const inputs = [_]Input{.{ .role = .target, .text = ">a\nMKWVTFISLLCLFSSAYSRGVFRRPEPTIDEKAAMKLLCGR\n>b\nAAMKLLCGRPEPTIDEK\n" }};
    const bytes = try spaceFile(allocator, &settings, &inputs, null);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "space.mzpithos", .data = bytes });
    const path = try directory.dir.realPathFileAlloc(io, "space.mzpithos", allocator);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var mapped = try space.FileReader.openPath(allocator, io, path, &diagnostic);
    defer mapped.deinit();
    var held = try space.FileReader.open(allocator, bytes, &diagnostic);
    defer held.deinit();
    var map = try streams.Mapped.open(io, path);
    defer map.deinit(io);
    var shared = try space.FileReader.openMapped(allocator, map.bytes(), &diagnostic);
    defer shared.deinit();
    const paged = try std.testing.allocator.alignedAlloc(u8, .fromByteUnits(std.heap.page_size_min), bytes.len);
    defer std.testing.allocator.free(paged);
    @memcpy(paged, bytes);
    var in_memory = try space.FileReader.open(allocator, paged, &diagnostic);
    defer in_memory.deinit();
    try std.testing.expect(held.rowCount() > 0);
    for ([_]bool{ false, true }) |released| {
        if (released) for ([_]*space.FileReader{ &mapped, &shared, &in_memory }) |reader| reader.release();
        for ([_]*space.FileReader{ &mapped, &shared, &in_memory }) |reader| {
            try std.testing.expectEqual(held.identity(), reader.identity());
            try std.testing.expectEqual(held.rowCount(), reader.rowCount());
            for (0..held.rowCount()) |index| {
                const a = try held.row(index);
                const b = try reader.row(index);
                try std.testing.expectEqualStrings(a.residues, b.residues);
                try std.testing.expectEqual(a.mass, b.mass);
            }
        }
    }
    try directory.dir.writeFile(io, .{ .sub_path = "empty.mzpithos", .data = "" });
    const empty = try directory.dir.realPathFileAlloc(io, "empty.mzpithos", allocator);
    try std.testing.expectError(error.NotMzpithos, space.FileReader.openPath(allocator, io, empty, &diagnostic));
}

test "[failure] - [space file]: a definition section past the definition file limit is refused before it is parsed, and one at the limit is read" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const inputs = [_]Input{.{ .role = .target, .text = ">r\nMKLLPRAKWVTFISLLK\n" }};
    const good = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var opened = try space.FileReader.open(allocator, good, &diagnostic);
    const index = opened.frame.find("definition").?;
    const text = opened.frame.sectionBytes(index);
    const padded = try allocator.alloc(u8, definition.MAX_BYTES + 1);
    @memcpy(padded[0..text.len], text);
    @memset(padded[text.len..], ' ');
    opened.deinit();
    try std.testing.expectError(error.BadSpaceFile, space.FileReader.open(allocator, try withData(allocator, good, index, padded), &diagnostic));
    try std.testing.expectEqual(@as(?u32, index), diagnostic.section);
    var fits = try space.FileReader.open(allocator, try withData(allocator, good, index, padded[0 .. padded.len - 1]), &diagnostic);
    fits.deinit();
}

fn sectionAt(reader: *const space.FileReader, name: []const u8) struct { index: u32, offset: u64 } {
    const index = reader.frame.find(name).?;
    return .{ .index = index, .offset = reader.frame.entry(index).offset };
}

fn poke(bytes: []u8, at: u64, width: u8, value: u64) void {
    switch (width) {
        1 => bytes[@intCast(at)] = @intCast(value),
        2 => std.mem.writeInt(u16, bytes[@intCast(at)..][0..2], @intCast(value), .little),
        4 => std.mem.writeInt(u32, bytes[@intCast(at)..][0..4], @intCast(value), .little),
        else => std.mem.writeInt(u64, bytes[@intCast(at)..][0..8], value, .little),
    }
}

fn damageableFile(allocator: std.mem.Allocator) ![]align(zpx_mzpithos.SMALL_ALIGN) u8 {
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &OXIDATION, .max_variable = 1 }, null);
    const inputs = [_]Input{.{ .role = .target, .text = try randomFasta(allocator, 0xdead, 4, 4000) }};
    return spaceFile(allocator, &settings, &inputs, null);
}

test "[failure] - [space file]: open refuses a damaged file, naming the section" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const good = try damageableFile(allocator);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var opened = try space.FileReader.open(allocator, good, &diagnostic);
    const meta = sectionAt(&opened, "meta");
    const buckets = sectionAt(&opened, "peptide.bucket");
    const record_offsets = sectionAt(&opened, "record.residues.offsets");
    const description_offsets = sectionAt(&opened, "record.description.offsets");
    const definition_at = sectionAt(&opened, "definition");
    const row_records = sectionAt(&opened, "peptide.row");
    const form_forms = sectionAt(&opened, "form.bin.forms");
    const form_residues = sectionAt(&opened, "form.bin.residues");
    const width = opened.row_width;
    const records = opened.record_roles.len;
    const bucket_count = opened.buckets.len;
    try std.testing.expect(bucket_count >= 4);
    const occurrence_total = opened.counts.occurrences;
    const record_total = opened.counts.records;
    const middle_fall = opened.buckets[2] + 1;
    opened.deinit();
    const copy = try allocator.alignedAlloc(u8, .fromByteUnits(zpx_mzpithos.SMALL_ALIGN), good.len);

    const OpenCase = struct { at: u64, value: u64, width: u8, section: u32 };
    for ([_]OpenCase{
        .{ .at = meta.offset + 88, .value = 33, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 8, .value = 0, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 32, .value = 0, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 40, .value = 999, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 80, .value = std.math.maxInt(u64), .width = 8, .section = meta.index },
        .{ .at = buckets.offset, .value = 1, .width = 4, .section = buckets.index },
        .{ .at = buckets.offset + 4 * (bucket_count - 1), .value = 0, .width = 4, .section = buckets.index },
        .{ .at = buckets.offset + 4, .value = middle_fall, .width = 4, .section = buckets.index },
        .{ .at = record_offsets.offset + 8 * records, .value = 1, .width = 8, .section = record_offsets.index },
        .{ .at = description_offsets.offset + 8 * records, .value = 1 << 40, .width = 8, .section = description_offsets.index },
        .{ .at = form_forms.offset, .value = 1, .width = 8, .section = form_forms.index },
        .{ .at = form_forms.offset + 8, .value = std.math.maxInt(u64), .width = 8, .section = form_forms.index },
        .{ .at = form_residues.offset, .value = 1, .width = 8, .section = form_residues.index },
        .{ .at = form_residues.offset + 8, .value = std.math.maxInt(u64), .width = 8, .section = form_residues.index },
        .{ .at = meta.offset + 104, .value = 64, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 104, .value = 19, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 96, .value = std.math.maxInt(u64), .width = 8, .section = meta.index },
        .{ .at = meta.offset + 16, .value = record_total + 1, .width = 8, .section = meta.index },
        .{ .at = meta.offset + 32, .value = occurrence_total + 1, .width = 8, .section = meta.index },
        .{ .at = record_offsets.offset, .value = 1, .width = 8, .section = record_offsets.index },
        .{ .at = definition_at.offset + 2, .value = 'x', .width = 1, .section = definition_at.index },
    }) |case| {
        @memcpy(copy, good);
        poke(copy, case.at, case.width, case.value);
        try std.testing.expectError(error.BadSpaceFile, space.FileReader.open(allocator, copy, &diagnostic));
        try std.testing.expectEqual(@as(?u32, case.section), diagnostic.section);
    }

    @memcpy(copy, good);
    std.mem.writeInt(u16, copy[zpx_mzpithos.HEADER_BYTES + buckets.index * zpx_mzpithos.ENTRY_BYTES + 34 ..][0..2], 1, .little);
    reseal(copy);
    try std.testing.expectError(error.BadSpaceFile, space.FileReader.open(allocator, copy, &diagnostic));
    try std.testing.expectEqual(@as(?u32, buckets.index), diagnostic.section);

    const wide = try withSection(allocator, good, row_records.index, @intCast(width + 1));
    try std.testing.expectError(error.BadSpaceFile, space.FileReader.open(allocator, wide, &diagnostic));
    try std.testing.expectEqual(@as(?u32, row_records.index), diagnostic.section);

    const bins = try allocator.alloc(u64, 16386);
    for (bins, 0..) |*cumulative, at| cumulative.* = at;
    const many_forms = try withData(allocator, good, form_forms.index, std.mem.sliceAsBytes(bins));
    const many_bins = try withData(allocator, many_forms, form_residues.index, std.mem.sliceAsBytes(bins));
    try std.testing.expectError(error.BadSpaceFile, space.FileReader.open(allocator, many_bins, &diagnostic));
    try std.testing.expectEqual(@as(?u32, form_forms.index), diagnostic.section);

    var other: zpx_mzpithos.Bytes = .empty;
    var writer = try zpx_mzpithos.Writer.init(allocator, .{ .memory = &other }, .{ .kind = "zpx.other", .kind_version = 1, .section_count = 0 });
    _ = try writer.finish();
    try std.testing.expectError(error.NotSpaceFile, space.FileReader.open(allocator, other.items, &diagnostic));
}

test "[failure] - [space file]: use refuses a damaged row or residue, naming its section and offset" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const good = try damageableFile(allocator);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var opened = try space.FileReader.open(allocator, good, &diagnostic);
    const row_records = sectionAt(&opened, "peptide.row");
    const residues = sectionAt(&opened, "record.residues.bytes");
    const width = opened.row_width;
    const start_at = row_records.offset + 4;
    const length_at = row_records.offset + 8;
    const flags_at = row_records.offset + 10;
    const sources_at = row_records.offset + 11;
    const first_start = opened.rowStart(0);
    const opened_first = try allocator.dupe(u8, (try opened.row(0)).residues);
    const records = opened.record_roles.len;
    const residue_total = opened.residues.len;
    var unrepeated: usize = 0;
    while (opened.rowFlags(unrepeated) & 0x20 != 0) unrepeated += 1;
    opened.deinit();
    const copy = try allocator.alignedAlloc(u8, .fromByteUnits(zpx_mzpithos.SMALL_ALIGN), good.len);

    const UseCase = struct { at: u64, value: u64, width: u8, section: u32 };
    for ([_]UseCase{
        .{ .at = start_at, .value = 1 << 30, .width = 4, .section = row_records.index },
        .{ .at = start_at, .value = std.math.maxInt(u32), .width = 4, .section = row_records.index },
        .{ .at = flags_at, .value = 0x40, .width = 1, .section = row_records.index },
        .{ .at = flags_at, .value = 0x10, .width = 1, .section = row_records.index },
        .{ .at = sources_at, .value = 0x10, .width = 1, .section = row_records.index },
        .{ .at = sources_at, .value = 0, .width = 1, .section = row_records.index },
        .{ .at = length_at, .value = 0, .width = 2, .section = row_records.index },
        .{ .at = residues.offset + first_start, .value = 's', .width = 1, .section = residues.index },
    }) |case| {
        @memcpy(copy, good);
        poke(copy, case.at, case.width, case.value);
        var reader = try space.FileReader.open(allocator, copy, &diagnostic);
        defer reader.deinit();
        try std.testing.expectError(error.BadSpaceFile, reader.row(0));
        try std.testing.expectEqual(@as(?u32, case.section), reader.diagnostic.section);
        try std.testing.expectEqual(@as(?u64, case.at), reader.diagnostic.offset);
        reader.diagnostic = .{};
        if (case.at == start_at or case.at == length_at or case.section == residues.index) {
            try std.testing.expectError(error.BadSpaceFile, reader.rowResidues(0));
            try std.testing.expectEqual(@as(?u64, case.at), reader.diagnostic.offset);
        } else {
            try std.testing.expectEqual(opened_first.len, (try reader.rowResidues(0)).len);
        }
        if (case.at == start_at or case.at == flags_at or case.at == length_at) {
            try std.testing.expectError(error.BadSpaceFile, reader.occurrencesAt(0));
        } else _ = try reader.occurrencesAt(0);
    }

    @memcpy(copy, good);
    const last_residue = residues.offset + residue_total - 1;
    copy[@intCast(last_residue)] = 's';
    {
        var reader = try space.FileReader.open(allocator, copy, &diagnostic);
        defer reader.deinit();
        try std.testing.expectError(error.BadSpaceFile, reader.record(records - 1));
        try std.testing.expectEqual(@as(?u32, residues.index), reader.diagnostic.section);
        try std.testing.expectEqual(@as(?u64, last_residue), reader.diagnostic.offset);
    }

    @memcpy(copy, good);
    copy[@intCast(row_records.offset + width * unrepeated + 10)] |= 0x20;
    {
        var reader = try space.FileReader.open(allocator, copy, &diagnostic);
        defer reader.deinit();
        const found = try reader.row(unrepeated);
        try std.testing.expectError(error.BadSpaceFile, reader.occurrences(unrepeated, found));
        try std.testing.expectEqual(@as(?u32, row_records.index), reader.diagnostic.section);
    }
}

test "[failure] - [space file]: verify finds what opening and use do not, naming the section" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &OXIDATION, .max_variable = 1 }, null);
    const text = try randomFasta(allocator, 0xdead, 4, 4000);
    const inputs = [_]Input{ .{ .role = .target, .text = text }, .{ .role = .target, .text = text } };
    const good = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var probe = try space.FileReader.open(allocator, good, &diagnostic);
    try probe.verify();
    const rows = probe.rowCount();
    const width = probe.row_width;
    const last_repeat = probe.repeat_rows[probe.repeat_rows.len - 1];
    try std.testing.expect(probe.repeat_rows.len >= 2 and probe.repeat_rows[1] < last_repeat);
    var out_of_order: [4]u8 = undefined;
    std.mem.writeInt(u32, &out_of_order, last_repeat, .little);
    const buckets = probe.buckets;
    const falling = for (buckets[0 .. buckets.len - 1], buckets[1..]) |low, high| {
        if (high - low >= 3 and probe.rowMass(low) < probe.rowMass(low + 1)) break low + 2;
    } else unreachable;
    var fallen: [4]u8 = undefined;
    std.mem.writeInt(u32, &fallen, @truncate(probe.rowMass(falling - 2) & ((@as(u64, 1) << probe.shift) - 1)), .little);
    const repeats = probe.repeat_rows.len;
    var at_first: [4]u8 = undefined;
    std.mem.writeInt(u32, &at_first, probe.rowStart(probe.repeat_rows[0]), .little);
    var past_residues: [4]u8 = undefined;
    std.mem.writeInt(u32, &past_residues, @intCast(probe.residues.len), .little);
    const unflagged = [_]u8{probe.rowFlags(last_repeat) & ~@as(u8, 0x20)};
    const no_ends = [_]u8{probe.rowFlags(rows - 1) & 0x20};
    const Case = struct { name: []const u8, at: usize, value: []const u8, found: ?[]const u8 = null };
    const cases = [_]Case{
        .{ .name = "record.residues.bytes", .at = probe.residues.len - 1, .value = "s" },
        .{ .name = "peptide.row", .at = width * falling, .value = &fallen },
        .{ .name = "repeat.peptide", .at = 0, .value = &out_of_order },
        .{ .name = "peptide.row", .at = width * (rows - 1) + 10, .value = &no_ends },
        .{ .name = "record.role", .at = probe.record_roles.len - 1, .value = &[_]u8{9} },
        .{ .name = "repeat.start", .at = 0, .value = &at_first },
        .{ .name = "repeat.start", .at = 4 * (repeats - 1), .value = &past_residues },
        .{ .name = "peptide.row", .at = width * last_repeat + 10, .value = &unflagged, .found = "repeat.peptide" },
    };
    var sections: [cases.len][2]u32 = undefined;
    for (cases, &sections) |case, *section| section.* = .{ probe.frame.find(case.name).?, probe.frame.find(case.found orelse case.name).? };
    probe.deinit();
    for (cases, sections) |case, section| {
        const damaged = try withBytes(allocator, good, section[0], case.at, case.value);
        var reader = try space.FileReader.open(allocator, damaged, &diagnostic);
        defer reader.deinit();
        try std.testing.expectError(error.BadSpaceFile, reader.verify());
        try std.testing.expectEqual(@as(?u32, section[1]), reader.diagnostic.section);
    }
}

test "[failure] - [space file]: counting by input refuses damaged records, inputs, and rows, naming the section" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none, .length = .{ .min = 3, .max = 6 } }, null);
    const inputs = [_]Input{ .{ .role = .target, .text = ">a\nMKWVTFISLL\n>b\nPEPTIDEK\n" }, .{ .role = .entrapment, .text = ">c\nPEPTLDEK\n" } };
    const good = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var whole = try space.FileReader.open(allocator, good, &diagnostic);
    const held = (try whole.holdings()).?;
    try std.testing.expectEqual(space.Holding{ .peptides = 18, .only = 0 }, held.inputs[1]);
    const row = for (0..whole.rowCount()) |index| {
        if (std.mem.eql(u8, try whole.rowResidues(index), "PEPTL")) break index;
    } else unreachable;
    try std.testing.expectEqual(@as(u8, 1 << @intFromEnum(InputRole.entrapment)), whole.rowSources(row));
    try std.testing.expect((try whole.peptideSources(row)).contains(.target));
    const width = whole.row_width;
    const Case = struct { name: []const u8, at: usize, value: []const u8 };
    const cases = [_]Case{
        .{ .name = "record.input", .at = 2 * 2, .value = &.{ 9, 0 } },
        .{ .name = "record.input", .at = 0, .value = &.{ 1, 0 } },
        .{ .name = "input.role", .at = 1, .value = &.{7} },
        .{ .name = "peptide.row", .at = 8, .value = &.{ 0, 0 } },
    };
    for (cases) |case| {
        const section = whole.frame.find(case.name).?;
        const damaged = try withBytes(allocator, good, section, case.at, case.value);
        var reader = try space.FileReader.open(allocator, damaged, &diagnostic);
        defer reader.deinit();
        if (case.name[0] == 'p') {
            try std.testing.expectError(error.BadSpaceFile, reader.rowResidues(0));
            continue;
        }
        try std.testing.expectError(error.BadSpaceFile, reader.holdings());
        try std.testing.expect(reader.diagnostic.section != null);
    }
    const sourceless = try withBytes(allocator, good, whole.frame.find("peptide.row").?, width * row + 11, &.{0});
    var reader = try space.FileReader.open(allocator, sourceless, &diagnostic);
    defer reader.deinit();
    try std.testing.expectError(error.BadSpaceFile, reader.peptideSources(row));
    whole.deinit();
}

test "[failure] - [space file]: verify finds a mass offset past its bucket's width" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .specificity = .none,
        .length = .{ .min = 7, .max = 20 },
        .mass = .{ .min = 1001 * mass.PER_DALTON, .max = 1004 * mass.PER_DALTON + mass.PER_DALTON / 2 },
    }, null);
    const inputs = [_]Input{.{ .role = .target, .text = try randomFasta(allocator, 0xb0c4, 4, 6000) }};
    const good = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var probe = try space.FileReader.open(allocator, good, &diagnostic);
    try probe.verify();
    try std.testing.expect(probe.shift < 32);
    var past_bucket: [4]u8 = undefined;
    std.mem.writeInt(u32, &past_bucket, @as(u32, 1) << @intCast(probe.shift), .little);
    const last = for (probe.buckets[0 .. probe.buckets.len - 1], probe.buckets[1..]) |low, high| {
        if (high > low) break high - 1;
    } else unreachable;
    const rows_section = probe.frame.find("peptide.row").?;
    const at = last * probe.row_width;
    probe.deinit();
    const damaged = try withBytes(allocator, good, rows_section, at, &past_bucket);
    var reader = try space.FileReader.open(allocator, damaged, &diagnostic);
    defer reader.deinit();
    try std.testing.expectError(error.BadSpaceFile, reader.verify());
    try std.testing.expectEqual(@as(?u32, rows_section), reader.diagnostic.section);
}

test "[failure] - [space file]: a row longer than the definition admits is refused, so a decoy buffer of that bound suffices" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 2, .length = .{ .min = 7, .max = 12 } }, null);
    const inputs = [_]Input{.{ .role = .target, .text = ">p\nMKWVTFISLLFLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFDEHVKLVNELTEFAK\n" }};
    const good = try spaceFile(allocator, &settings, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var probe = try space.FileReader.open(allocator, good, &diagnostic);
    try std.testing.expectEqual(@as(usize, 12), probe.decoyBound());
    const rows_section = probe.frame.find("peptide.row").?;
    const row_mass = probe.rowMass(0);
    probe.deinit();
    var thirteen: [2]u8 = undefined;
    std.mem.writeInt(u16, &thirteen, 13, .little);
    const damaged = try withBytes(allocator, good, rows_section, 8, &thirteen);
    var reader = try space.FileReader.open(allocator, damaged, &diagnostic);
    defer reader.deinit();
    try std.testing.expectError(error.BadSpaceFile, reader.row(0));
    try std.testing.expectError(error.BadSpaceFile, reader.rowResidues(0));
    var buffer: [12]u8 = undefined;
    var candidates = space.FileCandidates.init(&reader, row_mass, row_mass, &buffer);
    try std.testing.expectError(error.BadSpaceFile, candidates.next());
    try std.testing.expectEqual(@as(?u32, rows_section), reader.diagnostic.section);
}

test "[failure] - [space file]: a row longer than a peptide may be is refused, never read past" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var filled = settings;
    try fillDefaults(&filled);
    var text: std.ArrayList(u8) = .empty;
    try text.appendSlice(allocator, ">long\n");
    for (0..8750) |_| try text.appendSlice(allocator, "AAAAAAAK");
    try text.append(allocator, '\n');
    const inputs = [_]Input{.{ .role = .target, .text = text.items }};
    const good = try spaceFile(allocator, &filled, &inputs, null);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var opened = try space.FileReader.open(allocator, good, &diagnostic);
    const lengths = opened.frame.find("peptide.row").?;
    const lengths_at = opened.frame.entry(lengths).offset + 8;
    const row_mass = opened.rowMass(0);
    try std.testing.expectEqual(@as(u32, 0), opened.rowStart(0));
    opened.deinit();
    const copy = try allocator.alignedAlloc(u8, .fromByteUnits(zpx_mzpithos.SMALL_ALIGN), good.len);
    @memcpy(copy, good);
    std.mem.writeInt(u16, copy[@intCast(lengths_at)..][0..2], std.math.maxInt(u16), .little);
    var reader = try space.FileReader.open(allocator, copy, &diagnostic);
    defer reader.deinit();
    try std.testing.expectError(error.BadSpaceFile, reader.row(0));
    try std.testing.expectEqual(@as(?u32, lengths), reader.diagnostic.section);
    try std.testing.expectError(error.BadSpaceFile, reader.rowResidues(0));
    const buffer = try allocator.alloc(u8, reader.decoyBound());
    var candidates = space.FileCandidates.init(&reader, row_mass, row_mass, buffer);
    try std.testing.expectError(error.BadSpaceFile, candidates.next());
}

test "[property] - [space file]: a file written to disk holds the bytes written to memory" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const io = std.testing.io;
    const settings = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .missed = 2,
        .modifications = &.{ .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }, .{ .kind = .variable, .text = "[Oxidation]@M" } },
        .max_variable = 2,
    }, null);
    const inputs = [_]Input{
        .{ .role = .target, .text = ">a\nMKWVTFISLLCLFSSAYSRGVFRRPEPTIDEKAAMKLLCGR\n>b\nAAMKLLCGRPEPTIDEK\n" },
        .{ .role = .contaminant, .text = ">c\nMKCLLAGEPKPEPTIDEK\n" },
    };
    const in_memory = try spaceFile(allocator, &settings, &inputs, null);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const handle = try directory.dir.createFile(io, "space.mzpithos", .{ .read = true });
    {
        defer handle.close(io);
        _ = try spaceFile(allocator, &settings, &inputs, handle);
    }
    const on_disk = try directory.dir.readFileAlloc(io, "space.mzpithos", allocator, .limited(1 << 20));
    try std.testing.expectEqualSlices(u8, in_memory, on_disk);
}

test "[fuzz] - [search space]: any small database and stated declarations build the space the plain construction gives" {
    defer _ = fuzz_memory.reset(.free_all);
    try fuzz.run(fuzzSpace, &.{
        &.{ "MKWVTFISLLFLFSSAYSR>AAKPEPTIDEKR", "\x81\x00", "[Formyl]@K,S", "\x00\x00\x01\x00" },
        &.{ "MCKMCRSTYKSPR", "\x86\x01", "[Propionyl]@N-term", "\x01\x01\x00\x01" },
        &.{ "QNKQAQNGGKR>MR>", "\x48\x02", "[-150]@C-term", "\x03\x02\x02\x00" },
    });
}

test "[fuzz] - [space file]: any bytes changed in a space file open, read, and verify, or are refused with a named error, never read out of bounds" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &OXIDATION, .max_variable = 1 }, null);
    var text: std.ArrayList(u8) = .empty;
    var prng = std.Random.DefaultPrng.init(0xf11e);
    for (0..3) |record| {
        try text.print(allocator, ">r{d} protein {d}\n", .{ record, record });
        for (0..150) |_| try text.append(allocator, "ACDEFGHIKLMNPQRSTVWY"[prng.random().uintLessThan(usize, 20)]);
        try text.append(allocator, '\n');
    }
    const inputs = [_]Input{ .{ .role = .target, .text = text.items }, .{ .role = .entrapment, .text = text.items[0..std.mem.indexOf(u8, text.items, ">r1").?] } };
    fuzz_space_file = try spaceFile(allocator, &settings, &inputs, null);
    defer fuzz_space_file = null;
    try fuzz.run(fuzzSpaceFile, &.{
        &.{"\x00\x10\x00\x00\x01"},
        &.{"\x00\x80\x00\x00\xff"},
        &.{"\x01\x00\x00\x00\x7f\x02\x04\x00\x00\x00"},
        &.{"\x03\x08\x00\x00\xff\x05\x00\x00\x00\x80"},
        &.{"\x07\x01\x00\x00\x00\x09\x02\x00\x00\xff\x0b\x00\x00\x00\x01"},
    });
}

var fuzz_space_file: ?[]align(zpx_mzpithos.SMALL_ALIGN) const u8 = null;

fn fuzzSpaceFile(_: void, smith: *std.testing.Smith) !void {
    const allocator = std.testing.allocator;
    const good = fuzz_space_file.?;
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    const frame = try zpx_mzpithos.open(allocator, good, &diagnostic);
    const bytes = try allocator.alignedAlloc(u8, .fromByteUnits(zpx_mzpithos.SMALL_ALIGN), good.len);
    defer allocator.free(bytes);
    @memcpy(bytes, good);
    var edits: [fuzz.MAX_PART]u8 = undefined;
    const list = edits[0..smith.slice(&edits)];
    var at: usize = 0;
    while (at + 5 <= list.len) : (at += 5) {
        const region = list[at] % (frame.section_count + 1);
        const start: usize, const len: usize = if (region == 0) .{ 0, zpx_mzpithos.HEADER_BYTES + frame.section_count * zpx_mzpithos.ENTRY_BYTES } else blk: {
            const entry = frame.entry(region - 1);
            break :blk .{ @intCast(entry.offset), @intCast(entry.length) };
        };
        if (len == 0) continue;
        bytes[start + std.mem.readInt(u24, list[at + 1 ..][0..3], .little) % len] = list[at + 4];
    }
    var reader = space.FileReader.open(allocator, bytes, &diagnostic) catch return;
    defer reader.deinit();
    readSpaceFile(allocator, &reader) catch {};
    reader.verify() catch {};
}

fn readSpaceFile(allocator: std.mem.Allocator, reader: *space.FileReader) !void {
    const decoys = try allocator.alloc(u8, reader.decoyBound());
    defer allocator.free(decoys);
    for (0..reader.rowCount()) |index| {
        _ = reader.row(index) catch continue;
        _ = reader.rowResidues(index) catch continue;
        _ = reader.decoyResiduesAt(index, decoys) catch continue;
        _ = reader.peptideSources(index) catch continue;
        var each = reader.occurrencesAt(index) catch continue;
        while (each.next() catch null) |_| {}
    }
    for (0..reader.record_roles.len) |index| _ = reader.record(index) catch continue;
    _ = reader.holdings() catch null;
    const range = reader.massRange() orelse return;
    var candidates = space.FileCandidates.init(reader, range.low, range.high, decoys);
    while (candidates.next() catch null) |_| {}
    var forms = try space.FilePeptidoforms.init(allocator, std.testing.io, reader, range.low, range.high);
    defer forms.deinit();
    while (forms.next() catch null) |_| {}
    var entries = try space.FileEntries.init(allocator, std.testing.io, reader, .{ .start = 0, .end = reader.rowCount() });
    defer entries.deinit();
    while (entries.next() catch null) |_| {}
}

var fuzz_memory = std.heap.ArenaAllocator.init(std.heap.page_allocator);

fn fuzzSpace(_: void, smith: *std.testing.Smith) !void {
    defer _ = fuzz_memory.reset(.retain_capacity);
    const allocator = fuzz_memory.allocator();
    var parts: [4][fuzz.MAX_PART]u8 = undefined;
    const proteins = parts[0][0..smith.slice(&parts[0])];
    const picks = parts[1][0..smith.slice(&parts[1])];
    const extra = parts[2][0..smith.slice(&parts[2])];
    const choices = parts[3][0..smith.slice(&parts[3])];
    const choice = struct {
        fn at(bytes: []const u8, index: usize, count: usize) usize {
            return if (index < bytes.len) bytes[index] % count else 0;
        }
    }.at;

    var database: std.ArrayList(u8) = .empty;
    var residues: usize = 0;
    var records = std.mem.splitScalar(u8, proteins, '>');
    var number: usize = 0;
    while (records.next()) |record| : (number += 1) {
        try database.print(allocator, ">p{d}\n", .{number});
        for (record[0..@min(record.len, MAX_FUZZ_PROTEIN, MAX_FUZZ_RESIDUES - residues)]) |byte| try database.append(allocator, FUZZ_LETTERS[byte % FUZZ_LETTERS.len]);
        residues += @min(record.len, MAX_FUZZ_PROTEIN, MAX_FUZZ_RESIDUES - residues);
        try database.append(allocator, '\n');
    }

    var plan = mods.Plan{};
    var declarations: std.ArrayList(definition.Declaration) = .empty;
    for (POOL, 0..) |entry, index| {
        if (index / 8 >= picks.len or (picks[index / 8] >> @intCast(index % 8)) & 1 == 0) continue;
        plan.add(entry[0], entry[1]) catch continue;
        try declarations.append(allocator, .{ .kind = entry[0], .text = entry[1] });
    }
    const extra_kind: mods.Kind = if (choice(choices, 3, 2) == 0) .variable else .fixed;
    if (statedOf(extra) != null) {
        if (plan.add(extra_kind, extra)) {
            try declarations.append(allocator, .{ .kind = extra_kind, .text = extra });
        } else |_| {}
    }
    const profile = try rules.resolve(PROFILES[choice(choices, 0, PROFILES.len)]);
    const specificity: digest.Specificity = switch (choice(choices, 1, 3)) {
        0 => .full,
        1 => .semi,
        else => .none,
    };
    var fields = definition.Fields{
        .rule = profile,
        .specificity = specificity,
        .missed = if (specificity == .none) null else choice(choices, 2, 3),
        .modifications = declarations.items,
        .max_variable = if (plan.hasVariable()) 1 + choice(choices, 2, 2) else null,
        .decoys = .{ .method = if (decoy.cleavageOf(profile.rule) == null or choice(choices, 1, 2) == 1) .@"both-ends-reverse" else .@"enzyme-reverse" },
        .identity = if (choice(choices, 1, 2) == 0) .il else .exact,
    };
    const settings = definition.init(fields, null) catch blk: {
        if (declarations.items.len == 0 or declarations.items[declarations.items.len - 1].text.ptr != extra.ptr) return error.TestUnexpectedResult;
        declarations.items.len -= 1;
        fields.modifications = declarations.items;
        var without: usize = 0;
        for (declarations.items) |declared| without += @intFromBool(declared.kind == .variable);
        if (without == 0) fields.max_variable = null;
        break :blk try definition.init(fields, null);
    };
    const inputs = [_]Input{.{ .role = .target, .text = database.items }};
    try expectMatchesOracle(allocator, &settings, declarations.items, &inputs, try buildWith(allocator, allocator, &settings, &inputs, .memory));
}

const FUZZ_LETTERS = "MSTYKRPQNCEDGAILWHFVX";
const MAX_FUZZ_PROTEIN = 24;
const MAX_FUZZ_RESIDUES = 64;

test "[property] - [search space]: the fixture, alone and with every input role, equals a plain construction" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const targets = [_]Input{.{ .role = .target, .text = @embedFile("data/space.fa") }};
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &OXIDATION_AND_CARBAMIDOMETHYL, .max_variable = 2 }, null);
    try expectMatchesOracle(allocator, &settings, &OXIDATION_AND_CARBAMIDOMETHYL, &targets, try build(allocator, &settings, &targets));

    const roles = [_]Input{
        .{ .role = .target, .text = @embedFile("data/space.fa") },
        .{ .role = .contaminant, .text = @embedFile("data/digest.fa") },
        .{ .role = .decoy, .text = @embedFile("data/decoy-decoys.fa") },
    };
    const exact = try definition.init(.{ .rule = try rules.resolve("trypsin"), .decoys = .{ .method = .none }, .identity = .exact }, null);
    try expectMatchesOracle(allocator, &exact, &.{}, &roles, try build(allocator, &exact, &roles));
}

test "[property] - [search space]: peptides past 70 kDa equal a plain construction" {
    var prng = std.Random.DefaultPrng.init(0x70da);
    const random = prng.random();
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var text: std.ArrayList(u8) = .empty;
    for ([_]usize{ 700, 1200 }, 0..) |len, record| {
        try text.print(allocator, ">w{d}\n", .{record});
        for (0..len) |at| {
            const oxidizable = at == len / 4 or at == len / 2 or at == 3 * len / 4;
            try text.append(allocator, if (oxidizable) 'M' else "WYRKAGS"[random.uintLessThan(usize, 7)]);
        }
        try text.append(allocator, '\n');
    }
    const inputs = [_]Input{.{ .role = .target, .text = text.items }};
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .semi, .modifications = &OXIDATION, .max_variable = 1 }, null);
    const built = try build(allocator, &settings, &inputs);
    try std.testing.expect(built.rows[built.rows.len - 1].mass > 70_000 * mass.PER_DALTON);
    try expectMatchesOracle(allocator, &settings, &OXIDATION, &inputs, built);
}

test "[property] - [search space]: record order and input splits leave the entries unchanged" {
    var prng = std.Random.DefaultPrng.init(0x0bde);
    const random = prng.random();
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (random.boolean()) .semi else .full,
            .missed = random.uintLessThan(usize, 3),
            .modifications = &OXIDATION_AND_CARBAMIDOMETHYL,
            .max_variable = 2,
        }, null);
        const count = 2 + random.uintLessThan(usize, 10);
        const records = try allocator.alloc([]const u8, count);
        for (records, 0..) |*record, index| {
            var text: std.ArrayList(u8) = .empty;
            try text.print(allocator, ">r{d}\n", .{index});
            if (index > 0 and random.uintLessThan(u8, 4) == 0) {
                const earlier = records[random.uintLessThan(usize, index)];
                try text.appendSlice(allocator, earlier[std.mem.indexOfScalar(u8, earlier, '\n').? + 1 ..]);
            } else {
                for (0..random.uintLessThan(usize, 60)) |_| try text.append(allocator, "MSTKRPCAGLIDE"[random.uintLessThan(usize, 13)]);
                try text.append(allocator, '\n');
            }
            record.* = text.items;
        }
        const whole = try std.mem.concat(allocator, u8, records);
        const reference = try build(allocator, &settings, &.{.{ .role = .target, .text = whole }});

        const cut = 1 + random.uintLessThan(usize, count - 1);
        const split = [_]Input{
            .{ .role = .target, .text = try std.mem.concat(allocator, u8, records[0..cut]) },
            .{ .role = .target, .text = try std.mem.concat(allocator, u8, records[cut..]) },
        };
        try expectSameRows(reference.rows, (try build(allocator, &settings, &split)).rows, null, null);

        const order = try allocator.alloc(usize, count);
        for (order, 0..) |*slot, index| slot.* = index;
        random.shuffle(usize, order);
        const shuffled = try allocator.alloc([]const u8, count);
        for (shuffled, order) |*slot, from| slot.* = records[from];
        const reordered = try build(allocator, &settings, &.{.{ .role = .target, .text = try std.mem.concat(allocator, u8, shuffled) }});
        try expectSameRows(reference.rows, reordered.rows, order, allocator);
    }
}

fn expectSameRows(expected: []const Row, actual: []const Row, order: ?[]const usize, allocator: ?std.mem.Allocator) !void {
    try std.testing.expectEqual(expected.len, actual.len);
    for (expected, actual) |a, b| {
        try std.testing.expectEqual(a.id, b.id);
        try std.testing.expectEqual(a.role, b.role);
        try std.testing.expectEqualStrings(a.text, b.text);
        try std.testing.expectEqual(a.mass, b.mass);
        try std.testing.expectEqual(a.pair, b.pair);
        try std.testing.expectEqual(a.collision, b.collision);
        const mapping = order orelse {
            try std.testing.expectEqualSlices([3]usize, a.occurrences, b.occurrences);
            continue;
        };
        const mapped = try allocator.?.dupe([3]usize, b.occurrences);
        for (mapped) |*occurrence| occurrence[0] = mapping[occurrence[0]];
        std.mem.sort([3]usize, mapped, {}, occurrenceLessThan);
        try std.testing.expectEqualSlices([3]usize, a.occurrences, mapped);
    }
}

fn occurrenceLessThan(_: void, a: [3]usize, b: [3]usize) bool {
    return std.mem.order(usize, &a, &b) == .lt;
}

test "[integration] - [search space]: a second iteration gives the same entries and counts, which the plan's totals match" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &OXIDATION, .max_variable = 1 }, null);
    for ([_]Place{ .disk, .memory }) |place| {
        var directory = std.testing.tmpDir(.{});
        defer directory.cleanup();
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, try scratchPlace(arena.allocator(), &directory, place));
        defer scratch.deinit();
        var built = try space.Space.init(std.testing.allocator, &set, &scratch);
        defer built.deinit();
        try addText(&built, std.testing.allocator, @embedFile("data/space.fa"), .target);
        var totals: [2]space.Built = undefined;
        var entries: [2]usize = .{ 0, 0 };
        for (&totals, &entries) |*total, *count| {
            var each = try built.iterator();
            defer each.deinit();
            while (try each.next()) |_| count.* += 1;
            total.* = try each.finish();
        }
        try std.testing.expectEqual(entries[0], entries[1]);
        try std.testing.expectEqual(totals[0], totals[1]);
        try std.testing.expectEqual(@as(u64, entries[0]), totals[0].targets + totals[0].decoys);
        const planned = try built.plan();
        try std.testing.expectEqual(totals[0].occurrences, planned.occurrences);
        try std.testing.expectEqual(totals[0].peptidoforms, planned.peptidoforms);
    }
}

test "[failure] - [search space]: refuses definitions it cannot build and inputs after the plan" {
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const formic = try definition.init(.{ .rule = try rules.resolve("formic-acid") }, null);
    try std.testing.expectError(error.RuleWithoutCleavageSide, space.Space.init(std.testing.allocator, &formic, &scratch));
    const fixed_i = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+1]@I" }};
    const heavy_i = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &fixed_i }, null);
    try std.testing.expectError(error.IlMassMismatch, space.Space.init(std.testing.allocator, &heavy_i, &scratch));
    try std.testing.expectError(error.RuleWithoutCleavageSide, definition.init(.{ .rule = try rules.resolve("formic-acid"), .decoys = .{} }, null));
    try std.testing.expectError(error.IlMassMismatch, definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &fixed_i, .identity = .il }, null));
    var unsided = try definition.init(.{ .rule = try rules.resolve("formic-acid"), .modifications = &fixed_i, .decoys = .{ .method = .none }, .identity = .exact }, null);
    var buildable = try space.Space.init(std.testing.allocator, &unsided, &scratch);
    buildable.deinit();
    unsided.deinit();

    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var built = try space.Space.init(std.testing.allocator, &set, &scratch);
    defer built.deinit();
    var source = std.Io.Reader.fixed(">d\nAK\n");
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    try std.testing.expectError(error.DecoyInputWithDecoys, built.add(&reader, .decoy));
    _ = try built.plan();
    var late = std.Io.Reader.fixed(">t\nAK\n");
    var late_reader = fasta.Reader.init(std.testing.allocator, &late, 0, .strict);
    defer late_reader.deinit();
    try std.testing.expectError(error.AlreadyPlanned, built.add(&late_reader, .target));

    var iterated_scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer iterated_scratch.deinit();
    var iterated = try space.Space.init(std.testing.allocator, &set, &iterated_scratch);
    defer iterated.deinit();
    var iterated_source = std.Io.Reader.fixed(">t\nAK\n");
    var iterated_reader = fasta.Reader.init(std.testing.allocator, &iterated_source, 0, .strict);
    defer iterated_reader.deinit();
    try iterated.add(&iterated_reader, .target);
    var entries = try iterated.iterator();
    defer entries.deinit();
    var after_source = std.Io.Reader.fixed(">u\nAK\n");
    var after_reader = fasta.Reader.init(std.testing.allocator, &after_source, 0, .strict);
    defer after_reader.deinit();
    try std.testing.expectError(error.AlreadyPlanned, iterated.add(&after_reader, .target));
}

fn runCommand(allocator: std.mem.Allocator, args: []const []const u8) ![]const u8 {
    var failure: Failure = .{};
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    var cursor = cli.Args.init(args);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    try space_command.run(allocator, std.testing.io, &cursor, parent, &output.writer, &failure);
    return output.toOwnedSlice();
}

fn spaceOutput(allocator: std.mem.Allocator, inputs: []const streams.Input, set: *const Definition, decoys: ?definition.Decoys.Method, identity: ?overlap.Policy, format: space.Format, failure: *Failure) ![]u8 {
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const job_inputs = try streams.Inputs.init(inputs);
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    _ = try space.run(allocator, std.testing.io, .{ .inputs = &job_inputs, .definition = set, .decoys = decoys, .identity = identity, .format = format, .scratch = &scratch }, &output.writer, failure);
    return output.toOwnedSlice();
}

test "[integration] - [space job]: writes the reviewed rows, counts, and plan of a small database" {
    const allocator = std.testing.allocator;
    const input = [_]streams.Input{.{ .path = "tests/data/digest.fa", .role = .target }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var failure: Failure = .{};
    const rows = try spaceOutput(allocator, &input, &set, null, null, .tsv, &failure);
    defer allocator.free(rows);
    try std.testing.expectEqualStrings(
        "entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend\n" ++
            "0\ttarget\tRP\t271.164439549\t1\t\t2\t2\ttarget\t0\t2\tlowercase\t3\t5\n" ++
            "1\tdecoy\tRP\t271.164439549\t0\t1\t2\t2\ttarget\t0\t2\tlowercase\t3\t5\n" ++
            "2\ttarget\tMK\t277.146012778\t3\t\t1\t1\ttarget\t0\t0\talpha\t0\t2\n" ++
            "3\tdecoy\tMK\t277.146012778\t2\t1\t1\t1\ttarget\t0\t0\talpha\t0\t2\n" ++
            "4\ttarget\tAAK\t288.179755260\t5\t\t2\t2\ttarget\t0\t2\tlowercase\t0\t3\n" ++
            "5\tdecoy\tAAK\t288.179755260\t4\t1\t2\t2\ttarget\t0\t2\tlowercase\t0\t3\n" ++
            "6\ttarget\tWK\t332.184840641\t7\t\t1\t1\ttarget\t0\t0\talpha\t2\t4\n" ++
            "7\tdecoy\tWK\t332.184840641\t6\t1\t1\t1\ttarget\t0\t0\talpha\t2\t4\n" ++
            "8\ttarget\tRPAAK\t541.333630126\t9\t\t1\t1\ttarget\t0\t0\talpha\t4\t9\n" ++
            "9\tdecoy\tAAPRK\t541.333630126\t8\t0\t1\t1\ttarget\t0\t0\talpha\t4\t9\n",
        command.rowsOf(rows),
    );
    try std.testing.expect(std.mem.startsWith(u8, rows, "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"specificity\":\"full\",\"missed\":0,\"length\":{\"min\":1,\"max\":null},\"initiator_met\":false,\"ambiguity\":\"skip\",\"mass\":null,\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false," ++
        "\"decoys\":{\"method\":\"enzyme-reverse\",\"collisions\":\"flag\"},\"identity\":\"il\"}\nentry\t"));
    const counts = try spaceOutput(allocator, &input, &set, null, null, .count, &failure);
    defer allocator.free(counts);
    try std.testing.expectEqualStrings("records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\ttargets=5\tdecoys=5\tcollisions=4\n", counts);
    const planned = try spaceOutput(allocator, &input, &set, null, null, .plan, &failure);
    defer allocator.free(planned);
    try std.testing.expectEqualStrings("records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\n", planned);
}

test "[integration] - [space job]: a protein input given as target and contaminant lists both roles in every row's sources" {
    const allocator = std.testing.allocator;
    const input = [_]streams.Input{ .{ .path = "tests/data/digest.fa", .role = .target }, .{ .path = "tests/data/digest.fa", .role = .contaminant } };
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var failure: Failure = .{};
    const rows = try spaceOutput(allocator, &input, &set, null, null, .tsv, &failure);
    defer allocator.free(rows);
    var lines = std.mem.splitScalar(u8, command.rowsOf(rows), '\n');
    try std.testing.expectEqualStrings("entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend", lines.next().?);
    var count: usize = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        var fields = std.mem.splitScalar(u8, line, '\t');
        for (0..8) |_| _ = fields.next();
        try std.testing.expectEqualStrings("target,contaminant", fields.next().?);
        count += 1;
    }
    try std.testing.expectEqual(@as(usize, 10), count);
}

test "[integration] - [space job]: a definition file's settings give the output of the same options, its decoys and identity included" {
    const allocator = std.testing.allocator;
    const input = [_]streams.Input{.{ .path = "tests/data/space.fa", .role = .target }};
    const cases = [_]struct { fields: []const u8, decoys: ?definition.Decoys.Method = null, identity: ?overlap.Policy = null, decoys_stated: bool = false, identity_stated: bool = false }{
        .{ .fields = "\"decoys\":{\"method\":\"none\"},\"identity\":\"exact\"", .decoys = .none, .identity = .exact, .decoys_stated = true, .identity_stated = true },
        .{ .fields = "\"decoys\":{\"method\":\"enzyme-reverse\",\"collisions\":\"flag\"}", .identity = .exact, .decoys_stated = true },
        .{ .fields = "\"identity\":\"il\",\"decoys\":null", .decoys = .none, .identity_stated = true },
        .{ .fields = "\"initiator_met\":false" },
    };
    const option_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &OXIDATION, .max_variable = 1 }, null);
    var failure: Failure = .{};
    for (cases) |case| {
        const document = try std.fmt.allocPrint(allocator, "{{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"missed\":1,\"variable\":[\"[Oxidation]@M\"],\"max_variable\":1,{s}}}", .{case.fields});
        defer allocator.free(document);
        var file_set = try definition.parse(allocator, document, null);
        defer file_set.deinit();

        const from_file = try spaceOutput(allocator, &input, &file_set, if (case.decoys_stated) null else case.decoys, if (case.identity_stated) null else case.identity, .tsv, &failure);
        defer allocator.free(from_file);
        const from_options = try spaceOutput(allocator, &input, &option_set, case.decoys, case.identity, .tsv, &failure);
        defer allocator.free(from_options);
        try std.testing.expectEqualStrings(from_options, from_file);
        try std.testing.expect(std.mem.count(u8, from_file, "\n") > 10);

        if (case.decoys_stated) try std.testing.expectError(error.StatedInDefinition, spaceOutput(allocator, &input, &file_set, .none, null, .tsv, &failure));
        if (case.identity_stated) try std.testing.expectError(error.StatedInDefinition, spaceOutput(allocator, &input, &file_set, null, .exact, .tsv, &failure));
    }

    const digest_input = [_]streams.Input{.{ .path = "tests/data/digest.fa", .role = .target }};
    var from_file_set = try definition.parse(allocator, @embedFile("data/digest-definition.json"), null);
    defer from_file_set.deinit();
    const from_file = try spaceOutput(allocator, &digest_input, &from_file_set, null, null, .count, &failure);
    defer allocator.free(from_file);
    const semi_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .specificity = .semi, .missed = 2, .length = .{ .min = 7, .max = 50 }, .initiator_met = true }, null);
    const from_options = try spaceOutput(allocator, &digest_input, &semi_set, null, null, .count, &failure);
    defer allocator.free(from_options);
    try std.testing.expectEqualStrings(from_options, from_file);
}

test "[integration] - [space job]: the fixture's rows match their reviewed goldens" {
    const allocator = std.testing.allocator;
    var failure: Failure = .{};
    const oxidation_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &.{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" } }, .max_variable = 2 }, null);
    const roles = [_]streams.Input{ .{ .path = "tests/data/space.fa", .role = .target }, .{ .path = "tests/data/digest.fa", .role = .contaminant }, .{ .path = "tests/data/decoy-decoys.fa", .role = .decoy } };
    const roles_set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const cases = [_]struct { inputs: []const streams.Input, set: *const Definition, decoys: ?definition.Decoys.Method = null, identity: ?overlap.Policy = null, golden: []const u8, settings: []const u8 }{
        .{
            .inputs = &.{.{ .path = "tests/data/space.fa", .role = .target }},
            .set = &oxidation_set,
            .golden = @embedFile("golden/space/oxidation.tsv"),
            .settings = "\"fixed\":[\"[Carbamidomethyl]@C\"],\"variable\":[\"[Oxidation]@M\"],\"max_variable\":2,\"strict_sites\":false,\"decoys\":{\"method\":\"enzyme-reverse\",\"collisions\":\"flag\"},\"identity\":\"il\"}\nentry\t",
        },
        .{
            .inputs = &roles,
            .set = &roles_set,
            .decoys = .none,
            .identity = .exact,
            .golden = @embedFile("golden/space/roles.tsv"),
            .settings = "\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false,\"decoys\":{\"method\":\"none\",\"collisions\":\"flag\"},\"identity\":\"exact\"}\nentry\t",
        },
    };
    for (cases) |case| {
        const output = try spaceOutput(allocator, case.inputs, case.set, case.decoys, case.identity, .tsv, &failure);
        defer allocator.free(output);
        try std.testing.expectEqualStrings(case.golden, command.rowsOf(output));
        const line = output[0 .. output.len - command.rowsOf(output).len + "entry\t".len];
        try std.testing.expect(std.mem.startsWith(u8, line, "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\","));
        try std.testing.expect(std.mem.endsWith(u8, line, case.settings));
    }
}

fn runJob(allocator: std.mem.Allocator, request: space.Request, failure: *Failure) !struct { output: []u8, summary: space.Summary } {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    const summary = try space.run(allocator, std.testing.io, request, &output.writer, failure);
    return .{ .output = try output.toOwnedSlice(), .summary = summary };
}

test "[integration] - [space job]: each format through the call writes the command's output and returns its counts" {
    const allocator = std.testing.allocator;
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const job_inputs = try streams.Inputs.init(&.{.{ .path = "tests/data/digest.fa", .role = .target }});
    for ([_]space.Format{ .tsv, .count, .plan }) |format| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var failure: Failure = .{};
        const job = try runJob(allocator, .{ .inputs = &job_inputs, .definition = &set, .format = format, .scratch = &scratch }, &failure);
        defer allocator.free(job.output);
        const command_output = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", @tagName(format) });
        defer allocator.free(command_output);
        try std.testing.expectEqualStrings(command_output, job.output);
        switch (job.summary) {
            .plan => |planned| {
                try std.testing.expect(format == .plan);
                try std.testing.expectEqual([2]u64{ 4, 7 }, .{ planned.records, planned.peptidoforms });
            },
            .built => |totals| {
                try std.testing.expect(format != .plan);
                try std.testing.expectEqual([4]u64{ 4, 5, 5, 4 }, .{ totals.records, totals.targets, totals.decoys, totals.collisions });
            },
            .file => return error.TestUnexpectedResult,
        }
    }
}

test "[integration] - [space job]: the space file through the call is the command's file, and its summary gives the file's identity and counts" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const job_inputs = try streams.Inputs.init(&.{.{ .path = "tests/data/digest.fa", .role = .target }});
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var bytes: zpx_mzpithos.Bytes = .empty;
    defer bytes.deinit(allocator);
    var failure: Failure = .{};
    const job = try runJob(allocator, .{ .inputs = &job_inputs, .definition = &set, .format = .{ .mzpithos = .{ .memory = &bytes } }, .scratch = &scratch }, &failure);
    defer allocator.free(job.output);
    try std.testing.expectEqualStrings("", job.output);

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const dir = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(dir);
    const path = try std.fs.path.join(allocator, &.{ dir, "space.mzpithos" });
    defer allocator.free(path);
    const command_output = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", path });
    defer allocator.free(command_output);

    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.openPath(allocator, io, path, &diagnostic);
    defer reader.deinit();
    try std.testing.expectEqualSlices(u8, bytes.items, reader.frame.bytes);
    try std.testing.expectEqual(job.summary.file.identity, reader.frame.identity);
    try std.testing.expectEqual(job.summary.file.built, reader.counts);
    var count_line: std.Io.Writer.Allocating = .init(allocator);
    defer count_line.deinit();
    try reader.writeCountLine(&count_line.writer);
    const counted = count_line.written();
    const want_line = try std.fmt.allocPrint(allocator, "{s}\tidentity={x:0>16}\n", .{ counted[0 .. counted.len - 1], reader.identity() });
    defer allocator.free(want_line);
    try std.testing.expectEqualStrings(want_line, command_output);
}

test "[failure] - [space job]: a space file write that fails gives the system's cause" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const job_inputs = try streams.Inputs.init(&.{.{ .path = "tests/data/digest.fa", .role = .target }});
    const read_only = try std.Io.Dir.cwd().openFile(io, "tests/data/digest.fa", .{});
    defer read_only.close(io);
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    try std.testing.expectError(error.WriteFailed, space.run(allocator, io, .{ .inputs = &job_inputs, .definition = &set, .format = .{ .mzpithos = .{ .file = .{ .file = read_only, .io = io } } }, .scratch = &scratch }, &discard.writer, &failure));
    try std.testing.expectEqual(@as(?anyerror, error.NotOpenForWriting), failure.cause);
}

test "[failure] - [space job]: refuses stated settings, standard input twice, and a decoy input with decoys before reading" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    const plain = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const stated = try definition.init(.{ .rule = try rules.resolve("trypsin"), .decoys = .{ .method = .none }, .identity = .exact }, null);
    const one = try streams.Inputs.init(&.{.{ .path = "tests/data/digest.fa", .role = .target }});
    try std.testing.expectError(error.StatedInDefinition, space.run(allocator, io, .{ .inputs = &one, .definition = &stated, .decoys = .none, .scratch = &scratch }, &discard.writer, &failure));
    try std.testing.expectError(error.StatedInDefinition, space.run(allocator, io, .{ .inputs = &one, .definition = &stated, .identity = .il, .scratch = &scratch }, &discard.writer, &failure));
    const stdin = streams.Input{ .path = "-", .role = .target };
    const twice = try streams.Inputs.init(&.{ stdin, stdin });
    try std.testing.expectError(error.RepeatedStandardInput, space.run(allocator, io, .{ .inputs = &twice, .definition = &plain, .scratch = &scratch }, &discard.writer, &failure));
    const unread = try streams.Inputs.init(&.{ .{ .path = "tests/data/no-such-input.fa", .role = .target }, .{ .path = "tests/data/decoy-decoys.fa", .role = .decoy } });
    try std.testing.expectError(error.DecoyInputWithDecoys, space.run(allocator, io, .{ .inputs = &unread, .definition = &plain, .scratch = &scratch }, &discard.writer, &failure));
}

test "[failure] - [space job]: a scratch parent that cannot be opened is named with the system's cause" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (0..400) |index| try text.writer.print(">P{d}\n{s}\n", .{ index, "MAEGKLPR" ** 64 });
    try directory.dir.writeFile(io, .{ .sub_path = "large.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(io, "large.fa", allocator);
    defer allocator.free(path);
    const job_inputs = try streams.Inputs.init(&.{.{ .path = path, .role = .target }});
    var scratch = spill.Scratch.init(allocator, io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    try std.testing.expectError(error.ScratchFailed, space.run(allocator, io, .{ .inputs = &job_inputs, .definition = &set, .scratch = &scratch }, &discard.writer, &failure));
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", failure.path.?);
    try std.testing.expectEqual(error.FileNotFound, failure.cause.?);
}

test "[failure] - [space job]: a protein whose mass sum overflows names its record" {
    const heavy = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+500000000]@W" }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &heavy }, null);
    const input = [_]streams.Input{.{ .path = "tests/data/mass-overflow.fa", .role = .target }};
    var failure: Failure = .{};
    try std.testing.expectError(error.ProteinTooHeavy, spaceOutput(std.testing.allocator, &input, &set, null, null, .tsv, &failure));
    try std.testing.expectEqualStrings("tests/data/mass-overflow.fa", failure.path.?);
    try std.testing.expectEqual(@as(?u64, 1), failure.record);
}

test "[property] - [search space]: under reject, records holding ambiguity codes leave the entries they would add" {
    var prng = std.Random.DefaultPrng.init(0xa3b1);
    const random = prng.random();
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        var fields = definition.Fields{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (random.boolean()) .semi else .full,
            .missed = random.uintLessThan(usize, 3),
            .ambiguity = .reject,
        };
        const settings = try definition.init(fields, null);
        var text: std.ArrayList(u8) = .empty;
        var emptied: std.ArrayList(u8) = .empty;
        var rejected: usize = 0;
        var kept: std.ArrayList(usize) = .empty;
        for (0..1 + random.uintLessThan(usize, 12)) |index| {
            var sequence: [60]u8 = undefined;
            const len = random.uintLessThan(usize, sequence.len);
            for (sequence[0..len]) |*letter| letter.* = "MSTKRPCAGLIDEBJXZ"[random.uintLessThan(usize, if (random.uintLessThan(u8, 3) == 0) 17 else 13)];
            const holds = std.mem.indexOfAny(u8, sequence[0..len], "BJXZ") != null;
            rejected += @intFromBool(holds);
            if (!holds) try kept.append(allocator, index);
            try text.print(allocator, ">r{d}\n{s}\n", .{ index, sequence[0..len] });
            try emptied.print(allocator, ">r{d}\n{s}\n", .{ index, if (holds) "" else sequence[0..len] });
        }
        const built = try build(allocator, &settings, &.{.{ .role = .target, .text = text.items }});
        try std.testing.expectEqual(rejected, built.counts.rejected);
        fields.ambiguity = .skip;
        const skipping = try definition.init(fields, null);
        try expectSameRows((try build(allocator, &skipping, &.{.{ .role = .target, .text = emptied.items }})).rows, built.rows, kept.items, allocator);
    }
}

test "[integration] - [space job]: two target inputs give the entries of their concatenation, each occurrence naming its input" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try command.writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    const split_inputs = [_]streams.Input{ .{ .path = paths[0], .role = .target }, .{ .path = paths[1], .role = .target } };
    const whole_inputs = [_]streams.Input{.{ .path = paths[2], .role = .target }};
    var failure: Failure = .{};
    const split = try spaceOutput(allocator, &split_inputs, &set, null, null, .tsv, &failure);
    defer allocator.free(split);
    const whole = try spaceOutput(allocator, &whole_inputs, &set, null, null, .tsv, &failure);
    defer allocator.free(whole);

    try std.testing.expectEqualStrings(whole[0 .. whole.len - command.rowsOf(whole).len], split[0 .. split.len - command.rowsOf(split).len]);
    try std.testing.expect(whole[0] == '#');
    var split_lines = std.mem.splitScalar(u8, command.rowsOf(split), '\n');
    var whole_lines = std.mem.splitScalar(u8, command.rowsOf(whole), '\n');
    var rows: usize = 0;
    var second_input: usize = 0;
    while (whole_lines.next()) |whole_line| {
        const split_line = split_lines.next().?;
        var whole_fields: [14][]const u8 = undefined;
        var split_fields: [14][]const u8 = undefined;
        var whole_parts = std.mem.splitScalar(u8, whole_line, '\t');
        var split_parts = std.mem.splitScalar(u8, split_line, '\t');
        var count: usize = 0;
        while (whole_parts.next()) |field| : (count += 1) {
            whole_fields[count] = field;
            split_fields[count] = split_parts.next().?;
        }
        try std.testing.expect(split_parts.next() == null);
        if (count < 14 or rows == 0) {
            try std.testing.expectEqualStrings(whole_line, split_line);
            rows += 1;
            continue;
        }
        for (whole_fields[0..count], split_fields[0..count], 0..) |want, got, column| {
            if (column == 9 or column == 10) continue;
            try std.testing.expectEqualStrings(want, got);
        }
        try std.testing.expectEqualStrings("0", whole_fields[9]);
        const input = try std.fmt.parseInt(usize, split_fields[9], 10);
        const record = try std.fmt.parseInt(usize, split_fields[10], 10);
        try std.testing.expectEqual(try std.fmt.parseInt(usize, whole_fields[10], 10), record + 2 * input);
        second_input += input;
        rows += 1;
    }
    try std.testing.expect(split_lines.next() == null);
    try std.testing.expect(rows > 2 and second_input > 0);
}

fn runSpaceCommand(allocator: std.mem.Allocator, args: []const []const u8, failure: *Failure) !void {
    var output: std.Io.Writer.Allocating = .init(allocator);
    defer output.deinit();
    var cursor = cli.Args.init(args);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    try space_command.run(allocator, std.testing.io, &cursor, parent, &output.writer, failure);
}

test "[cli] - [space]: a space file replaces its path only when the build succeeds, and leaves no other file" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "bad.fa", .data = ">P1\nMK\n>P2\nMS1GK\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "space.mzpithos", .data = "kept\n" });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const bad = try std.fs.path.join(allocator, &.{ dir, "bad.fa" });
    defer allocator.free(bad);
    const kept = try std.fs.path.join(allocator, &.{ dir, "space.mzpithos" });
    defer allocator.free(kept);
    const absent = try std.fs.path.join(allocator, &.{ dir, "absent.mzpithos" });
    defer allocator.free(absent);
    for ([_][]const u8{ kept, absent }) |path| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const failed = try command.run(&.{ "space", bad, "--digest", "trypsin", "--format", "mzpithos", "--output", path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, failed.exit_code);
        try std.testing.expectEqualStrings("", failed.stdout);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "space.mzpithos", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    try command.expectNames(&directory.dir, &.{ "bad.fa", "space.mzpithos" });

    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const built = try command.run(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", kept }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, built.exit_code);
    try std.testing.expectEqualStrings("", built.stderr);
    var diagnostic: zpx_mzpithos.Diagnostic = .{};
    var reader = try space.FileReader.openPath(allocator, std.testing.io, kept, &diagnostic);
    defer reader.deinit();
    try std.testing.expectEqual(@as(u64, 4), reader.counts.records);
    var line_buffer: [256]u8 = undefined;
    const line = try std.fmt.bufPrint(&line_buffer, "records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\ttargets=5\tdecoys=5\tcollisions=4\tidentity={x:0>16}\n", .{reader.identity()});
    try std.testing.expectEqualStrings(line, built.stdout);
    try command.expectNames(&directory.dir, &.{ "bad.fa", "space.mzpithos" });
}
test "[cli] - [space]: a space file to a device or through a link is refused before the build, leaving both as they were" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "target.mzpithos", .data = "kept\n" });
    try directory.dir.symLink(std.testing.io, "target.mzpithos", "link.mzpithos", .{});
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const link = try std.fs.path.join(allocator, &.{ dir, "link.mzpithos" });
    defer allocator.free(link);
    for ([_][]const u8{ "/dev/null", link }) |path| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try command.run(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        var message_buffer: [256]u8 = undefined;
        const message = try std.fmt.bufPrint(&message_buffer, "zpx: usage error: --output needs a regular file or a path that names nothing yet; got {s} [usage.output]\n", .{path});
        try std.testing.expectEqualStrings(message, result.stderr);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "target.mzpithos", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    var buffer: [64]u8 = undefined;
    const target = buffer[0..try directory.dir.readLink(std.testing.io, "link.mzpithos", &buffer)];
    try std.testing.expectEqualStrings("target.mzpithos", target);
}
test "[cli] - [space]: writes counts, and reports usage errors with status 2" {
    var stdout_buffer: [512]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const counts = try command.run(&.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=50\toccurrences=9\tskipped=0\tpeptidoforms=9\ttargets=7\tdecoys=7\tcollisions=3\n", counts.stdout);
    try std.testing.expectEqualStrings("", counts.stderr);
    const by_input = try command.run(&.{ "space", "tests/data/space.fa", "--entrapment", "tests/data/digest.fa", "--entrapment", "tests/data/space.fa", "--specificity", "none", "--length", "3:4", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqualStrings(
        "records=10\tresidues=119\toccurrences=193\tskipped=0\tpeptidoforms=193\ttargets=79\tdecoys=79\tcollisions=8\n" ++
            "input=0\trole=target\tpeptides=52\tonly=0\tpath=tests/data/space.fa\n" ++
            "input=1\trole=entrapment\tpeptides=16\tonly=16\tpath=tests/data/digest.fa\n" ++
            "input=2\trole=entrapment\tpeptides=52\tonly=0\tpath=tests/data/space.fa\n" ++
            "role=target\tpeptides=52\tonly=0\n" ++
            "role=entrapment\tpeptides=68\tonly=16\n",
        by_input.stdout,
    );

    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--identity", "loose" }, .message = "zpx: --identity loose: settings error: expected exact or il [settings.choice]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy-decoys.fa" }, .message = "zpx: usage error: --decoy-input needs --decoys none [usage.not-applicable]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--fixed", "[+1]@L" }, .message = "zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "formic-acid" }, .message = "zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--definition", "tests/data/digest-definition.json", "--digest", "trypsin" }, .message = "zpx: usage error: --digest given with --definition; the file states the settings [usage.conflict]\n" },
    };
    for (cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }
}
test "[cli] - [space]: a plan counts a record holding an ambiguous residue as rejected under --ambiguity reject" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">P1\nBAAK\n>P2\nMKAA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try command.run(&.{ "space", input_path, "--digest", "trypsin", "--ambiguity", "reject", "--format", "plan" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("records=2\tresidues=8\toccurrences=2\tskipped=0\tpeptidoforms=2\trejected=1\n", result.stdout);
    try std.testing.expectEqualStrings("", result.stderr);
}
test "[cli] - [space]: the default output states the decoy method and identity, then the TSV header" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try command.run(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);

    var lines = std.mem.splitScalar(u8, result.stdout, '\n');
    const definition_line = lines.next().?;
    try std.testing.expect(std.mem.startsWith(u8, definition_line, "#{"));
    try std.testing.expect(std.mem.indexOf(u8, definition_line, "\"decoys\":{\"method\":\"enzyme-reverse\"") != null);
    try std.testing.expect(std.mem.indexOf(u8, definition_line, "\"identity\":\"il\"") != null);
    try std.testing.expectEqualStrings("entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend", lines.next().?);
}
test "[failure] - [space command]: rejects requests that do not fit the job" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoys", "shuffle" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--identity", "loose" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "fasta" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "tsv", "--format", "count" }, .err = error.RepeatedOption },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy.fa" }, .err = error.DecoyInputWithDecoys },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "formic-acid" }, .err = error.RuleWithoutCleavageSide },
        .{ .args = &.{ "-", "--digest", "trypsin", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "--digest", "trypsin" }, .err = error.MissingInput },
    };
    for (cases) |case| {
        var failure: Failure = .{};
        try std.testing.expectError(case.err, runSpaceCommand(allocator, case.args, &failure));
        if (case.err == error.InvalidChoice) try std.testing.expectEqualStrings(case.args[3], failure.option.?);
    }
}
