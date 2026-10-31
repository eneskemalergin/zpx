//! Tests the search space against a plain construction from the definitions, the slicing against a
//! single slice, and `zpx space` end to end.

const std = @import("std");

const cleavage = @import("cleavage");
const cli = @import("cli");
const command = @import("command");
const fasta = @import("fasta");
const identity = @import("identity");
const InputRole = @import("inputs").Role;
const Side = @import("inputs").Side;
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const space = @import("space");
const space_command = @import("space_command");
const transform = @import("transform");

/// One entry as text, so the oracle and the space compare without sharing code.
const Row = struct {
    id: u64,
    role: Side,
    text: []const u8,
    residues: []const u8,
    mass: u64,
    pair: ?u64,
    collision: bool,
    placement: space.Placement,
    /// (record, start, end) per occurrence, in store order.
    occurrences: []const [3]usize,
};

const Input = struct {
    role: InputRole,
    text: []const u8,
};

const Built = struct {
    rows: []Row,
    counts: space.Counts,
};

fn build(allocator: std.mem.Allocator, settings: space.Settings, inputs: []const Input) !Built {
    return buildSliced(allocator, settings, inputs, space.SLICE_CAPACITY);
}

/// Builds with slices of at most `capacity` span occurrences.
/// The space works in the testing allocator, which frees what it grows and drops and checks it
/// for leaks; the rows it hands out go to `allocator`.
fn buildSliced(allocator: std.mem.Allocator, settings: space.Settings, inputs: []const Input, capacity: usize) !Built {
    var built = try space.Space.init(std.testing.allocator, settings);
    defer built.deinit();
    built.capacity = capacity;
    for (inputs) |input| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, input.role);
    }
    var entries = try built.iterator();
    defer entries.deinit();
    var rows: std.ArrayList(Row) = .empty;
    while (try entries.next()) |entry| {
        var text: std.Io.Writer.Allocating = .init(allocator);
        try built.writePeptidoform(entry, &text.writer);
        const occurrences = try allocator.alloc([3]usize, entry.occurrences.len());
        var each = entry.occurrences.iterator();
        for (occurrences) |*slot| {
            const occurrence = each.next().?;
            slot.* = .{ occurrence.record, occurrence.start, occurrence.end };
        }
        try std.testing.expectEqual(null, each.next());
        try rows.append(allocator, .{
            .id = entry.id,
            .role = entry.role,
            .text = text.written(),
            .residues = try allocator.dupe(u8, entry.residues),
            .mass = entry.mass,
            .pair = entry.pair,
            .collision = entry.collision,
            .placement = entry.placement,
            .occurrences = occurrences,
        });
    }
    // The plan's own count, span by span with the placer, equals the build's.
    const built_counts = built.counts;
    const planned = try built.plan();
    try std.testing.expectEqual(built_counts.occurrences, planned.occurrences);
    try std.testing.expectEqual(built_counts.peptidoforms, planned.peptidoforms);
    return .{ .rows = rows.items, .counts = built_counts };
}

// --- The oracle ---

/// A protein as the oracle sees it: role and normalized residues.
const Protein = struct { role: InputRole, sequence: []const u8 };

const Expected = struct {
    role: Side,
    text: []const u8,
    residues: []const u8,
    mass: u64,
    occurrences: std.ArrayList([3]usize) = .empty,
    /// For a decoy: its target's text.
    target: ?[]const u8 = null,
};

/// Builds the expected space: every span by brute force, every peptidoform through `Placer` and its
/// own renderer, decoys by literal reversal of the rendered text, duplicates and collisions by
/// string maps.
fn oracle(allocator: std.mem.Allocator, settings: space.Settings, proteins: []const Protein) !struct { entries: std.StringArrayHashMapUnmanaged(Expected), forms: u64, collisions: u64 } {
    const plan = settings.modifications.?;
    const table = plan.residues();
    var entries: std.StringArrayHashMapUnmanaged(Expected) = .empty;
    var forms: u64 = 0;
    var placer = mods.Placer.init(allocator, plan);
    const window = settings.set.mass orelse mass.Window{};
    for (proteins, 0..) |protein, record| {
        const sequence = protein.sequence;
        if (sequence.len == 0) continue;
        const sites_buffer = try allocator.alloc(usize, sequence.len);
        const sites = sites_buffer[0..cleavage.findSites(settings.set.profile.rule, sequence, sites_buffer)];
        const initiator = settings.set.initiator_met and sequence.len >= 2 and sequence[0] == 'M';
        try placer.prepare(sequence);
        for (0..sequence.len) |start| {
            for (start + 1..sequence.len + 1) |end| {
                const len = end - start;
                if (len < settings.set.min_len or len > settings.set.max_len) continue;
                var inside: usize = 0;
                var at_start = start == 0 or (initiator and start == 1);
                var at_end = end == sequence.len;
                for (sites) |site| {
                    if (site > start and site < end) inside += 1;
                    if (site == start) at_start = true;
                    if (site == end) at_end = true;
                }
                const admitted = switch (settings.set.specificity) {
                    .full => at_start and at_end and inside <= settings.set.missed,
                    .semi => (at_start or at_end) and inside <= settings.set.missed,
                    .none => true,
                };
                if (!admitted) continue;
                var base: i128 = mass.WATER;
                var known = true;
                for (sequence[start..end]) |letter| {
                    if (table.of(letter) == 0) known = false;
                    base += table.of(letter);
                }
                if (!known) continue;
                try placer.select(.{
                    .start = start,
                    .end = end,
                    .protein_n = start == 0 or (initiator and start == 1),
                    .protein_c = end == sequence.len,
                });
                var visitor = Visitor{ .allocator = allocator, .base = base, .min = window.min, .max = window.max, .forms = .empty };
                try placer.forEach(&visitor);
                for (visitor.forms.items) |found| {
                    forms += 1;
                    const role: Side = if (protein.role == .decoy) .decoy else .target;
                    const key = try std.fmt.allocPrint(allocator, "{s}:{s}", .{ @tagName(role), found.text });
                    const slot = try entries.getOrPut(allocator, key);
                    if (!slot.found_existing) slot.value_ptr.* = .{ .role = role, .text = found.text, .residues = sequence[start..end], .mass = found.mass };
                    try slot.value_ptr.occurrences.append(allocator, .{ record, start, end });
                }
            }
        }
    }

    var collisions: u64 = 0;
    if (settings.decoys == .@"enzyme-reverse") {
        const side = transform.cleavageOf(settings.set.profile.rule).?.side;
        const targets = try allocator.dupe(Expected, entries.values());
        for (targets) |target| {
            const reversed = try reverseForm(allocator, target.text, side);
            const key = try std.fmt.allocPrint(allocator, "decoy:{s}", .{reversed.text});
            try entries.put(allocator, key, .{ .role = .decoy, .text = reversed.text, .residues = reversed.residues, .mass = target.mass, .occurrences = target.occurrences, .target = target.text });
        }
    }
    // A decoy collides when its residues, I read as L under the I/L policy, equal any target's.
    var target_residues: std.StringHashMapUnmanaged(void) = .empty;
    for (entries.values()) |entry| {
        if (entry.role == .target) try target_residues.put(allocator, try fold(allocator, entry.residues, settings.identity), {});
    }
    for (entries.values()) |entry| {
        if (entry.role == .decoy and target_residues.contains(try fold(allocator, entry.residues, settings.identity))) collisions += 1;
    }
    return .{ .entries = entries, .forms = forms, .collisions = collisions };
}

const Visitor = struct {
    allocator: std.mem.Allocator,
    base: i128,
    min: u64,
    max: u64,
    forms: std.ArrayList(struct { text: []const u8, mass: u64 }),

    pub fn form(self: *Visitor, placer: *mods.Placer, depth: usize, delta: mass.Delta) !void {
        const total = self.base + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        var text: std.Io.Writer.Allocating = .init(self.allocator);
        try placer.writeForm(depth, &text.writer);
        try self.forms.append(self.allocator, .{ .text = text.written(), .mass = @intCast(total) });
    }
};

fn fold(allocator: std.mem.Allocator, residues: []const u8, policy: identity.Policy) ![]const u8 {
    const copy = try allocator.dupe(u8, residues);
    if (policy == .il) for (copy) |*letter| {
        if (letter.* == 'I') letter.* = 'L';
    };
    return copy;
}

/// Reverses a rendered peptidoform, keeping the cleavage-side residue: each residue carries its
/// bracketed modification; the terminal groups stay.
fn reverseForm(allocator: std.mem.Allocator, text: []const u8, side: rules.Direction) !struct { text: []const u8, residues: []const u8 } {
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
    // The pieces are scratch, freed here; only the decoy's text and residues stay in `allocator`.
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
    switch (side) {
        .after => {
            var index = all.len - 1;
            while (index > 0) {
                index -= 1;
                order.appendAssumeCapacity(all[index]);
            }
            order.appendAssumeCapacity(all[all.len - 1]);
        },
        .before => {
            order.appendAssumeCapacity(all[0]);
            var index = all.len;
            while (index > 1) {
                index -= 1;
                order.appendAssumeCapacity(all[index]);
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

fn proteinsOf(allocator: std.mem.Allocator, inputs: []const Input) ![]Protein {
    var proteins: std.ArrayList(Protein) = .empty;
    for (inputs) |input| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        while (try reader.next()) |record| try proteins.append(allocator, .{ .role = input.role, .sequence = try allocator.dupe(u8, record.sequence) });
    }
    return proteins.items;
}

fn expectMatchesOracle(allocator: std.mem.Allocator, settings: space.Settings, inputs: []const Input, built: Built) !void {
    const proteins = try proteinsOf(allocator, inputs);
    const expected = try oracle(allocator, settings, proteins);
    const rows = built.rows;
    try std.testing.expectEqual(expected.entries.count(), rows.len);
    try std.testing.expectEqual(expected.forms, built.counts.peptidoforms);
    try std.testing.expectEqual(expected.collisions, built.counts.collisions);
    const table = settings.modifications.?.residues();
    var previous: ?struct { base: u64, role: Side, residues: []const u8, placement: space.Placement } = null;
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
        // Order: peptide mass, then targets before decoys, then residues (I read as L, then bytes).
        var base: u64 = mass.WATER;
        for (row.residues) |letter| base += table.of(letter);
        if (previous) |before| {
            try std.testing.expect(before.base <= base);
            if (before.base == base) {
                try std.testing.expect(@intFromEnum(before.role) <= @intFromEnum(row.role));
                if (before.role == row.role) {
                    const residues = orderPeptides(before.residues, row.residues);
                    try std.testing.expect(residues != .gt);
                    // Equal peptides: placements strictly increase, slot by slot, then id, a
                    // placement before any that extends it.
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

fn placementLess(a: space.Placement, b: space.Placement) bool {
    for (0..@min(a.len, b.len)) |index| {
        if (a.slots[index] != b.slots[index]) return a.slots[index] < b.slots[index];
        if (a.ids[index] != b.ids[index]) return a.ids[index] < b.ids[index];
    }
    return a.len < b.len;
}

const pool = [_]struct { mods.Kind, []const u8 }{
    .{ .variable, "[Oxidation]@M" },
    .{ .variable, "[Phospho]@S,T,Y^2" },
    .{ .variable, "[Acetyl]@Protein-N-term,K" },
    .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
    .{ .variable, "[Deamidated]@N,Q^1" },
    .{ .variable, "[Amidated]@C-term" },
    .{ .variable, "[Methylthio]@C" },
    .{ .fixed, "[Carbamidomethyl]@C" },
    .{ .fixed, "[TMT6plex]@N-term" },
    .{ .fixed, "[Dimethyl]@C-term:R" },
    .{ .fixed, "[Formyl]@Protein-N-term:M" },
};

const profiles = [_][]const u8{ "trypsin", "lys-c", "asp-n-before-d", "no-cleavage", "trypsin-no-proline" };

test "[property] - [search space]: entries, masses, occurrences, decoys, and collisions equal a plain construction" {
    var prng = std.Random.DefaultPrng.init(0x5ace);
    const random = prng.random();
    const alphabet = "MSTYKRPQNCEDGAIL";
    for (0..400) |trial| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();

        var plan = mods.Plan{};
        for (pool) |entry| {
            if (random.uintLessThan(u8, 3) != 0) continue;
            plan.add(entry[0], entry[1]) catch continue;
        }
        if (plan.hasVariable()) try plan.setMaxVariable(random.uintLessThan(usize, 4));

        // Targets, sometimes with a contaminant and an entrapment input; a decoy input only
        // without generated decoys.
        const decoy_input = trial % 7 == 0;
        var inputs: std.ArrayList(Input) = .empty;
        for (0..1 + random.uintLessThan(usize, 3)) |index| {
            var text: std.ArrayList(u8) = .empty;
            for (0..1 + random.uintLessThan(usize, 3)) |record| {
                try text.print(allocator, ">p{d}_{d}\n", .{ index, record });
                const len = random.uintLessThan(usize, 13);
                for (0..len) |_| {
                    // Now and then an X, which has no mass.
                    const letter = if (random.uintLessThan(u8, 40) == 0) 'X' else alphabet[random.uintLessThan(usize, alphabet.len)];
                    try text.append(allocator, letter);
                }
                // A shared peptide now and then.
                if (random.boolean()) try text.appendSlice(allocator, "AIKSLR");
                try text.append(allocator, '\n');
            }
            const role: InputRole = if (index == 0) .target else if (decoy_input and index == 1) .decoy else if (random.boolean()) .contaminant else .entrapment;
            try inputs.append(allocator, .{ .role = role, .text = text.items });
        }

        const specificity: cleavage.Specificity = switch (random.uintLessThan(u8, 3)) {
            0 => .full,
            1 => .semi,
            else => .none,
        };
        const min_len = 1 + random.uintLessThan(usize, 3);
        var settings = space.Settings{
            .set = .{
                .profile = try rules.resolve(profiles[random.uintLessThan(usize, profiles.len)]),
                .specificity = specificity,
                .missed = random.uintLessThan(usize, 3),
                .min_len = min_len,
                .max_len = if (random.boolean()) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 8),
                .initiator_met = random.boolean(),
            },
            .modifications = &plan,
            .decoys = if (decoy_input) .none else .@"enzyme-reverse",
            .identity = if (random.boolean()) .il else .exact,
        };
        if (random.uintLessThan(u8, 3) == 0) {
            const low = (300 + random.uintLessThan(u64, 900)) * mass.PER_DALTON;
            settings.set.mass = .{ .min = low, .max = low + random.uintLessThan(u64, 1500) * mass.PER_DALTON };
        }
        // Now and then in slices of a few spans, which divides crowded bins.
        const capacity = if (random.boolean()) space.SLICE_CAPACITY else 2 + random.uintLessThan(usize, 6);
        const built = buildSliced(allocator, settings, inputs.items, capacity) catch |err| switch (err) {
            error.PeptideMassTooCrowded => try build(allocator, settings, inputs.items),
            else => return err,
        };
        try expectMatchesOracle(allocator, settings, inputs.items, built);
    }
}

test "[property] - [search space]: the golden fixture, alone and with every input role, equals a plain construction" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.setMaxVariable(2);
    const targets = [_]Input{.{ .role = .target, .text = @embedFile("data/space.fa") }};
    const settings = space.Settings{ .set = .{ .profile = try rules.resolve("trypsin") }, .modifications = &plan };
    try expectMatchesOracle(allocator, settings, &targets, try build(allocator, settings, &targets));

    var none = mods.Plan{};
    const roles = [_]Input{
        .{ .role = .target, .text = @embedFile("data/space.fa") },
        .{ .role = .contaminant, .text = @embedFile("data/digest.fa") },
        .{ .role = .decoy, .text = @embedFile("data/decoy-decoys.fa") },
    };
    const exact = space.Settings{ .set = .{ .profile = try rules.resolve("trypsin") }, .modifications = &none, .decoys = .none, .identity = .exact };
    try expectMatchesOracle(allocator, exact, &roles, try build(allocator, exact, &roles));
}

test "[property] - [search space]: peptides past 70 kDa, in wide mass bins, equal a plain construction" {
    var prng = std.Random.DefaultPrng.init(0x70da);
    const random = prng.random();
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.setMaxVariable(1);
    // Two proteins of 700 and 1,200 residues: their prefixes and suffixes reach about 150 kDa.
    // Three M each keep every span to a few forms; every form's text is held, so M at the rate
    // of the other residues would hold gigabytes.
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
    const settings = space.Settings{ .set = .{ .profile = try rules.resolve("no-cleavage"), .specificity = .semi }, .modifications = &plan };
    try expectMatchesOracle(allocator, settings, &inputs, try build(allocator, settings, &inputs));
    try expectMatchesOracle(allocator, settings, &inputs, try buildSliced(allocator, settings, &inputs, 7));
}

test "[property] - [search space]: every slice size gives the same entries" {
    var prng = std.Random.DefaultPrng.init(0xb0d9);
    const random = prng.random();
    var sliced_runs: usize = 0;
    for (0..12) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        var plan = mods.Plan{};
        try plan.add(.variable, "[Oxidation]@M");
        try plan.add(.variable, "[Phospho]@S,T,Y");
        try plan.add(.fixed, "[Carbamidomethyl]@C");
        try plan.setMaxVariable(2);
        var text: std.ArrayList(u8) = .empty;
        for (0..6) |record| {
            try text.print(allocator, ">r{d}\n", .{record});
            for (0..40 + random.uintLessThan(usize, 40)) |_| try text.append(allocator, "MSTYKRPCAGLIE"[random.uintLessThan(usize, 13)]);
            try text.append(allocator, '\n');
        }
        const inputs = [_]Input{.{ .role = .target, .text = text.items }};
        const settings = space.Settings{
            .set = .{
                .profile = try rules.resolve("trypsin"),
                .specificity = if (random.boolean()) .semi else .full,
                .missed = 2,
            },
            .modifications = &plan,
        };
        const whole = try build(allocator, settings, &inputs);
        // Slices of about a half, a quarter, and a sixteenth of the spans, then a few spans each,
        // which divides crowded bins down to single masses.
        const spans = whole.counts.occurrences;
        for ([_]u64{ spans / 2, spans / 4, spans / 16, 8, 3 }) |requested| {
            const capacity = @max(requested, 1);
            const sliced = buildSliced(allocator, settings, &inputs, @intCast(capacity)) catch |err| switch (err) {
                error.PeptideMassTooCrowded => continue,
                else => return err,
            };
            // A slice smaller than the space can never hold it whole.
            if (capacity < spans) try std.testing.expect(sliced.counts.slices > 1);
            sliced_runs += @intFromBool(sliced.counts.slices > 1);
            try std.testing.expectEqual(whole.rows.len, sliced.rows.len);
            for (whole.rows, sliced.rows) |a, b| {
                try std.testing.expectEqualStrings(a.text, b.text);
                try std.testing.expectEqual(a.role, b.role);
                try std.testing.expectEqual(a.mass, b.mass);
                try std.testing.expectEqual(a.pair, b.pair);
                try std.testing.expectEqual(a.collision, b.collision);
                try std.testing.expectEqualSlices([3]usize, a.occurrences, b.occurrences);
            }
            try std.testing.expectEqual(whole.counts.targets, sliced.counts.targets);
            try std.testing.expectEqual(whole.counts.collisions, sliced.counts.collisions);
        }
    }
    try std.testing.expect(sliced_runs > 0);
}

test "[property] - [search space]: record order and input splits leave the entries unchanged" {
    var prng = std.Random.DefaultPrng.init(0x0bde);
    const random = prng.random();
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        var plan = mods.Plan{};
        try plan.add(.variable, "[Oxidation]@M");
        try plan.add(.fixed, "[Carbamidomethyl]@C");
        try plan.setMaxVariable(2);
        const settings = space.Settings{
            .set = .{
                .profile = try rules.resolve("trypsin"),
                .specificity = if (random.boolean()) .semi else .full,
                .missed = random.uintLessThan(usize, 3),
            },
            .modifications = &plan,
        };
        // Records with unique identifiers; some repeat a sequence, so peptides are shared.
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
        const reference = try build(allocator, settings, &.{.{ .role = .target, .text = whole }});

        // The same records split over inputs: every row, record numbers included, is the same.
        const cut = 1 + random.uintLessThan(usize, count - 1);
        const split = [_]Input{
            .{ .role = .target, .text = try std.mem.concat(allocator, u8, records[0..cut]) },
            .{ .role = .target, .text = try std.mem.concat(allocator, u8, records[cut..]) },
        };
        try expectSameRows(reference.rows, (try build(allocator, settings, &split)).rows, null, null);

        // The records shuffled: the same entries, their occurrences renumbered.
        const order = try allocator.alloc(usize, count);
        for (order, 0..) |*slot, index| slot.* = index;
        random.shuffle(usize, order);
        const shuffled = try allocator.alloc([]const u8, count);
        for (shuffled, order) |*slot, from| slot.* = records[from];
        const reordered = try build(allocator, settings, &.{.{ .role = .target, .text = try std.mem.concat(allocator, u8, shuffled) }});
        try expectSameRows(reference.rows, reordered.rows, order, allocator);
    }
}

/// Rows equal entry by entry. With `order` (new record index to old), occurrences are compared
/// as sets after mapping their records back.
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

test "[integration] - [search space]: a second iteration gives the same entries and counts" {
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.setMaxVariable(1);
    var built = try space.Space.init(std.testing.allocator, .{ .set = .{ .profile = try rules.resolve("trypsin") }, .modifications = &plan });
    defer built.deinit();
    var source = std.Io.Reader.fixed(@embedFile("data/space.fa"));
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, .target);
    var totals: [2]space.Counts = undefined;
    var entries: [2]usize = .{ 0, 0 };
    for (&totals, &entries) |*total, *count| {
        var each = try built.iterator();
        defer each.deinit();
        while (try each.next()) |_| count.* += 1;
        total.* = built.counts;
    }
    try std.testing.expectEqual(entries[0], entries[1]);
    try std.testing.expectEqual(totals[0], totals[1]);
    try std.testing.expectEqual(@as(u64, entries[0]), totals[0].targets + totals[0].decoys);
    // The plan's own count, span by span with the placer, equals the build's.
    const planned = try built.plan();
    try std.testing.expectEqual(totals[0].occurrences, planned.occurrences);
    try std.testing.expectEqual(totals[0].peptidoforms, planned.peptidoforms);
}

test "[failure] - [search space]: refuses definitions it cannot build, inputs after the plan, and a mass too crowded for a slice" {
    var plan = mods.Plan{};
    const formic = space.Settings{ .set = .{ .profile = try rules.resolve("formic-acid") }, .modifications = &plan };
    try std.testing.expectError(error.RuleWithoutCleavageSide, space.Space.init(std.testing.allocator, formic));
    var fixed_i = mods.Plan{};
    try fixed_i.add(.fixed, "[+1]@I");
    try std.testing.expectError(error.IlMassMismatch, space.Space.init(std.testing.allocator, .{ .set = .{ .profile = try rules.resolve("trypsin") }, .modifications = &fixed_i }));

    var built = try space.Space.init(std.testing.allocator, .{ .set = .{ .profile = try rules.resolve("trypsin") }, .modifications = &plan });
    defer built.deinit();
    var source = std.Io.Reader.fixed(">d\nAK\n");
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    try std.testing.expectError(error.DecoyInputWithDecoys, built.add(&reader, .decoy));
    // Inputs come before the plan.
    _ = try built.plan();
    var late = std.Io.Reader.fixed(">t\nAK\n");
    var late_reader = fasta.Reader.init(std.testing.allocator, &late, 0, .strict);
    defer late_reader.deinit();
    try std.testing.expectError(error.AlreadyPlanned, built.add(&late_reader, .target));

    // One exact peptide mass, A, occurring more often than a slice holds.
    var tight = try space.Space.init(std.testing.allocator, .{ .set = .{ .profile = try rules.resolve("no-cleavage"), .specificity = .none }, .modifications = &plan });
    defer tight.deinit();
    tight.capacity = 10;
    var many = std.Io.Reader.fixed(">r\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n");
    var many_reader = fasta.Reader.init(std.testing.allocator, &many, 0, .strict);
    defer many_reader.deinit();
    try tight.add(&many_reader, .target);
    try std.testing.expectError(error.PeptideMassTooCrowded, tight.plan());
    try std.testing.expectEqual(@as(u64, 64), tight.overfull.spans);
}

fn runCommand(allocator: std.mem.Allocator, args: []const []const u8) ![]const u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    var cursor = cli.Args.init(args);
    try space_command.run(allocator, std.testing.io, &cursor, &output.writer, null);
    return output.toOwnedSlice();
}

test "[integration] - [space command]: writes the reviewed rows, counts, and plan of a small database" {
    const allocator = std.testing.allocator;
    const rows = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin" });
    defer allocator.free(rows);
    // Sites: MKWKRPAAK cuts after K at 2 and 4 (R before P is blocked); each AAKRP cuts at 3.
    // Decoys keep the C-terminal residue and reverse the rest; only RPAAK changes.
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
        rows,
    );
    const counts = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "count" });
    defer allocator.free(counts);
    try std.testing.expectEqualStrings("records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\tslices=1\tlargest=7\ttargets=5\tdecoys=5\tcollisions=4\n", counts);
    const planned = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "plan" });
    defer allocator.free(planned);
    try std.testing.expectEqualStrings("records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\tslices=1\tlargest=7\n", planned);
    // A definition file gives the same space as its options.
    const from_file = try runCommand(allocator, &.{ "tests/data/digest.fa", "--definition", "tests/data/digest-definition.json", "--format", "count" });
    defer allocator.free(from_file);
    const from_options = try runCommand(allocator, &.{ "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "semi", "--missed", "2", "--length", "7:50", "--initiator-met", "--format", "count" });
    defer allocator.free(from_options);
    try std.testing.expectEqualStrings(from_options, from_file);
}

test "[integration] - [space command]: the golden fixture's rows match their reviewed goldens" {
    // One peptide in two proteins (AMMLK, SAMPLER), I and L forms (SAMPIER, SAMPLER), decoys
    // equal to targets exactly (DLLGR, GLLDR) and only under I = L (GLIDR), two modification
    // sites (AMMLK), and a fixed modification (GICR).
    const allocator = std.testing.allocator;
    const cases = [_]struct { args: []const []const u8, golden: []const u8 }{
        .{
            .args = &.{ "tests/data/space.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "2", "--fixed", "[Carbamidomethyl]@C" },
            .golden = @embedFile("golden/space/oxidation.tsv"),
        },
        .{
            .args = &.{ "tests/data/space.fa", "--digest", "trypsin", "--contaminants", "tests/data/digest.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--decoys", "none", "--identity", "exact" },
            .golden = @embedFile("golden/space/roles.tsv"),
        },
    };
    for (cases) |case| {
        const output = try runCommand(allocator, case.args);
        defer allocator.free(output);
        try std.testing.expectEqualStrings(case.golden, output);
    }
}

test "[failure] - [space command]: rejects requests that do not fit the job" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoys", "shuffle" }, .err = error.InvalidMethod },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--identity", "loose" }, .err = error.InvalidIdentity },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "fasta" }, .err = error.InvalidFormat },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "tsv", "--format", "count" }, .err = error.RepeatedOption },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy.fa" }, .err = error.DecoyInputWithDecoys },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "formic-acid" }, .err = error.RuleWithoutCleavageSide },
        .{ .args = &.{ "-", "--digest", "trypsin", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "--digest", "trypsin" }, .err = error.MissingInput },
    };
    for (cases) |case| try std.testing.expectError(case.err, runCommand(allocator, case.args));
}

test "[failure] - [space command]: a protein whose mass sum overflows names its record" {
    // A fixed modification of 10^9 Da on W makes the second protein weigh more than 2^64 nDa.
    var args = cli.Args.init(&.{ "tests/data/mass-overflow.fa", "--digest", "trypsin", "--fixed", "[+1000000000]@W" });
    var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer output.deinit();
    var diagnostic: command.Diagnostic = .{};
    try std.testing.expectError(error.InputTooLarge, space_command.run(std.testing.allocator, std.testing.io, &args, &output.writer, &diagnostic));
    try std.testing.expectEqualStrings("tests/data/mass-overflow.fa", diagnostic.source.?);
    try std.testing.expectEqual(@as(?usize, 1), diagnostic.record);
}

test "[property] - [search space]: under reject, records holding ambiguity codes leave the entries they would add" {
    var prng = std.Random.DefaultPrng.init(0xa3b1);
    const random = prng.random();
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();
        var settings = space.Settings{
            .set = .{
                .profile = try rules.resolve("trypsin"),
                .specificity = if (random.boolean()) .semi else .full,
                .missed = random.uintLessThan(usize, 3),
                .ambiguity = .reject,
            },
        };
        // The same records, with each one holding B, J, X, or Z emptied instead.
        var text: std.ArrayList(u8) = .empty;
        var emptied: std.ArrayList(u8) = .empty;
        var rejected: usize = 0;
        // The store keeps only the other records: store index to record number.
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
        const built = try build(allocator, settings, &.{.{ .role = .target, .text = text.items }});
        try std.testing.expectEqual(rejected, built.counts.rejected);
        settings.set.ambiguity = .skip;
        try expectSameRows((try build(allocator, settings, &.{.{ .role = .target, .text = emptied.items }})).rows, built.rows, kept.items, allocator);
    }
}

/// Writes two target files and their concatenation to `directory`; returns their paths, owned by
/// `allocator`: the first, the second, and the concatenation.
fn writeSplitTargets(allocator: std.mem.Allocator, directory: std.Io.Dir) ![3][:0]u8 {
    const first = ">p1 first\nMKWKRPAAKDEFK\n>p2\nAAKRPGGKLMR\n";
    const second = ">p3\nGGKLMRSTVWK\n>p4 last\nMKWKRPAAKDEFK\n";
    try directory.writeFile(std.testing.io, .{ .sub_path = "first.fa", .data = first });
    try directory.writeFile(std.testing.io, .{ .sub_path = "second.fa", .data = second });
    try directory.writeFile(std.testing.io, .{ .sub_path = "both.fa", .data = first ++ second });
    var paths: [3][:0]u8 = undefined;
    for (&paths, [_][]const u8{ "first.fa", "second.fa", "both.fa" }) |*path, name| path.* = try directory.realPathFileAlloc(std.testing.io, name, allocator);
    return paths;
}

test "[integration] - [space command]: two target inputs give the entries of their concatenation, each occurrence naming its input" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    const split = try runCommand(allocator, &.{ paths[0], paths[1], "--digest", "trypsin", "--missed", "1" });
    defer allocator.free(split);
    const whole = try runCommand(allocator, &.{ paths[2], "--digest", "trypsin", "--missed", "1" });
    defer allocator.free(whole);

    // Columns: entry, role, peptidoform, mass, pair, collision, records, occurrences, sources,
    // then the first occurrence's input, record, identifier, start, end. The first file holds two
    // records, so input 1's record r is the concatenation's record r + 2.
    var split_lines = std.mem.splitScalar(u8, split, '\n');
    var whole_lines = std.mem.splitScalar(u8, whole, '\n');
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
