//! Tests modified digestion end to end through `digest.run`: the forms and count formats against an
//! enumeration written from hand-stated declarations (`oracle.zig`), the definition file's
//! modification fields, and one run of `zpx digest` that matches the library call and a reviewed
//! golden. It also holds the public modification API: declarations, plans, placements, counts,
//! peptidoform rendering, and the Unimod table.

const std = @import("std");

const mods = @import("zpx").mods;
const cli = @import("main").cli;
const definition = @import("zpx").definition;
const digest = @import("zpx").digest;
const fasta = @import("zpx").fasta;
const fuzz = @import("fuzz");
const command = @import("command");
const Failure = @import("zpx").failure.Failure;
const mass = @import("zpx").mass;
const digest_command = @import("main").digest_command;
const mods_command = @import("main").mods_command;
const oracle = @import("oracle");
const rules = @import("zpx").rules;
const space = @import("zpx").space;
const spill = @import("zpx").spill;

fn runCommand(allocator: std.mem.Allocator, args: []const []const u8) ![]const u8 {
    var failure: Failure = .{};
    var output: std.Io.Writer.Allocating = .init(allocator);
    var cursor = cli.Args.init(args);
    errdefer output.deinit();
    _ = try digest_command.run(allocator, std.testing.io, &cursor, &output.writer, &failure);
    return output.toOwnedSlice();
}

fn digestJob(allocator: std.mem.Allocator, input: []const u8, set: *const definition.Definition, format: digest.Format) ![]const u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    var failure: Failure = .{};
    _ = try digest.run(allocator, std.testing.io, .{ .input = input, .definition = set, .format = format }, &output.writer, &failure);
    return output.toOwnedSlice();
}

fn addText(built: *space.Space, allocator: std.mem.Allocator, text: []const u8, role: fasta.Role) !void {
    var source = std.Io.Reader.fixed(text);
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, role);
}

const Recorder = struct {
    allocator: std.mem.Allocator,
    base: mass.Mass,
    forms: std.ArrayList(oracle.Form) = .empty,
    placements: std.ArrayList(mods.Placement) = .empty,

    pub fn form(self: *Recorder, placer: *mods.Placer, delta: mass.Delta) !void {
        var text = try std.Io.Writer.Allocating.initCapacity(self.allocator, 128);
        try placer.writeForm(&text.writer);
        try self.forms.append(self.allocator, .{ .text = text.written(), .mass = @as(i128, self.base) + delta, .key = &.{} });
        try self.placements.append(self.allocator, placer.placement().*);
    }
};

const Row = struct { kind: mods.Kind, source: []const u8, declaration: oracle.Declaration };

const PLACEMENT_POOL = [_]Row{
    .{ .kind = .variable, .source = "[Oxidation]@M", .declaration = .{ .text = "Oxidation", .delta = 15_994_914_619, .sites = &.{.{ .residue = 'M', .position = .anywhere }} } },
    .{ .kind = .variable, .source = "[Phospho]@S,T,Y^2", .declaration = .{ .text = "Phospho", .delta = 79_966_330_887, .sites = &.{ .{ .residue = 'S', .position = .anywhere }, .{ .residue = 'T', .position = .anywhere }, .{ .residue = 'Y', .position = .anywhere } }, .cap = 2 } },
    .{ .kind = .variable, .source = "[Acetyl]@Protein-N-term,K", .declaration = .{ .text = "Acetyl", .delta = 42_010_564_683, .sites = &.{ .{ .position = .protein_n_term }, .{ .residue = 'K', .position = .anywhere } } } },
    .{ .kind = .variable, .source = "[Gln->pyro-Glu]@N-term:Q", .declaration = .{ .text = "Gln->pyro-Glu", .delta = -17_026_549_100, .sites = &.{.{ .residue = 'Q', .position = .n_term }} } },
    .{ .kind = .variable, .source = "[Deamidated]@N,Q^1", .declaration = .{ .text = "Deamidated", .delta = 984_015_583, .sites = &.{ .{ .residue = 'N', .position = .anywhere }, .{ .residue = 'Q', .position = .anywhere } }, .cap = 1 } },
    .{ .kind = .variable, .source = "[Amidated]@C-term", .declaration = .{ .text = "Amidated", .delta = -984_015_583, .sites = &.{.{ .position = .c_term }} } },
    .{ .kind = .variable, .source = "[Methyl]@Protein-C-term:K,C-term,E", .declaration = .{ .text = "Methyl", .delta = 14_015_650_064, .sites = &.{ .{ .residue = 'K', .position = .protein_c_term }, .{ .position = .c_term }, .{ .residue = 'E', .position = .anywhere } } } },
    .{ .kind = .variable, .source = "[Formyl]@K,S", .declaration = .{ .text = "Formyl", .delta = 27_994_914_619, .sites = &.{ .{ .residue = 'K', .position = .anywhere }, .{ .residue = 'S', .position = .anywhere } } } },
    .{ .kind = .variable, .source = "[Methylthio]@C", .declaration = .{ .text = "Methylthio", .delta = 45_987_721_237, .sites = &.{.{ .residue = 'C', .position = .anywhere }} } },
    .{ .kind = .variable, .source = "[Propionyl]@N-term", .declaration = .{ .text = "Propionyl", .delta = 56_026_214_747, .sites = &.{.{ .position = .n_term }} } },
    .{ .kind = .fixed, .source = "[Carbamidomethyl]@C", .declaration = .{ .text = "Carbamidomethyl", .delta = 57_021_463_719, .sites = &.{.{ .residue = 'C', .position = .anywhere }} } },
    .{ .kind = .fixed, .source = "[TMT6plex]@N-term", .declaration = .{ .text = "TMT6plex", .delta = 229_162_932_120, .sites = &.{.{ .position = .n_term }} } },
    .{ .kind = .fixed, .source = "[Formula:H-1N-1O]@Protein-C-term", .declaration = .{ .text = "Formula:H-1N-1O", .delta = 984_015_583, .sites = &.{.{ .position = .protein_c_term }} } },
    .{ .kind = .fixed, .source = "[Dimethyl]@C-term:R", .declaration = .{ .text = "Dimethyl", .delta = 28_031_300_128, .sites = &.{.{ .residue = 'R', .position = .c_term }} } },
};

const DIGEST_POOL = [_]Row{
    .{ .kind = .variable, .source = "[Oxidation]@M", .declaration = .{ .text = "Oxidation", .delta = 15_994_914_619, .sites = &.{.{ .residue = 'M', .position = .anywhere }} } },
    .{ .kind = .variable, .source = "[Phospho]@S,T,Y^2", .declaration = .{ .text = "Phospho", .delta = 79_966_330_887, .sites = &.{ .{ .residue = 'S', .position = .anywhere }, .{ .residue = 'T', .position = .anywhere }, .{ .residue = 'Y', .position = .anywhere } }, .cap = 2 } },
    .{ .kind = .variable, .source = "[Acetyl]@Protein-N-term", .declaration = .{ .text = "Acetyl", .delta = 42_010_564_683, .sites = &.{.{ .position = .protein_n_term }} } },
    .{ .kind = .variable, .source = "[Gln->pyro-Glu]@N-term:Q", .declaration = .{ .text = "Gln->pyro-Glu", .delta = -17_026_549_100, .sites = &.{.{ .residue = 'Q', .position = .n_term }} } },
    .{ .kind = .variable, .source = "[Deamidated]@N,Q^1", .declaration = .{ .text = "Deamidated", .delta = 984_015_583, .sites = &.{ .{ .residue = 'N', .position = .anywhere }, .{ .residue = 'Q', .position = .anywhere } }, .cap = 1 } },
    .{ .kind = .variable, .source = "[Amidated]@Protein-C-term", .declaration = .{ .text = "Amidated", .delta = -984_015_583, .sites = &.{.{ .position = .protein_c_term }} } },
    .{ .kind = .variable, .source = "[Formyl]@K,S", .declaration = .{ .text = "Formyl", .delta = 27_994_914_619, .sites = &.{ .{ .residue = 'K', .position = .anywhere }, .{ .residue = 'S', .position = .anywhere } } } },
    .{ .kind = .variable, .source = "[Propionyl]@K", .declaration = .{ .text = "Propionyl", .delta = 56_026_214_747, .sites = &.{.{ .residue = 'K', .position = .anywhere }} } },
    .{ .kind = .variable, .source = "[-150]@C-term", .declaration = .{ .text = "-150", .delta = -150_000_000_000, .sites = &.{.{ .position = .c_term }} } },
    .{ .kind = .fixed, .source = "[Carbamidomethyl]@C", .declaration = .{ .text = "Carbamidomethyl", .delta = 57_021_463_719, .sites = &.{.{ .residue = 'C', .position = .anywhere }} } },
    .{ .kind = .fixed, .source = "[TMT6plex]@K,N-term", .declaration = .{ .text = "TMT6plex", .delta = 229_162_932_120, .sites = &.{ .{ .residue = 'K', .position = .anywhere }, .{ .position = .n_term } } } },
    .{ .kind = .fixed, .source = "[Formula:C2H2O]@Protein-N-term:M", .declaration = .{ .text = "Formula:C2H2O", .delta = 42_010_564_683, .sites = &.{.{ .residue = 'M', .position = .protein_n_term }} } },
    .{ .kind = .fixed, .source = "[Dimethyl]@N-term:Q,C-term,C-term:R", .declaration = .{ .text = "Dimethyl", .delta = 28_031_300_128, .sites = &.{ .{ .residue = 'Q', .position = .n_term }, .{ .position = .c_term }, .{ .residue = 'R', .position = .c_term } } } },
};

// --- Tests ---

test "[property] - [placements]: forms, placements, masses, the mass at each slot, and counts equal a per-slot enumeration, and prefix counts check plans that keep their mass" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const standard = mass.Residues.standard();
    var seed: u64 = 0x9e3779b97f4a7c15;
    var trials: usize = 0;
    while (trials < 300) : (trials += 1) {
        defer _ = arena.reset(.retain_capacity);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        var plan = mods.Plan{};
        var fixed: std.ArrayList(oracle.Declaration) = .empty;
        var variable: std.ArrayList(oracle.Declaration) = .empty;
        for (PLACEMENT_POOL, 0..) |entry, index| {
            if ((seed >> @intCast(index * 3 % 61)) & 1 == 0) continue;
            plan.add(entry.kind, entry.source) catch continue;
            switch (entry.kind) {
                .fixed => try fixed.append(allocator, entry.declaration),
                .variable => try variable.append(allocator, entry.declaration),
            }
        }
        try plan.finish(if (plan.hasVariable()) (seed >> 40) % 6 else null, false);
        var ends_fixed = false;
        for (fixed.items) |declaration| {
            for (declaration.sites) |site| ends_fixed = ends_fixed or site.position != .anywhere;
        }
        const alphabet = "MSTYKQNCEPRGA";
        var protein: [12]u8 = undefined;
        const protein_len = 1 + (seed >> 20) % protein.len;
        var state = seed;
        for (protein[0..protein_len]) |*letter| {
            state = state *% 6364136223846793005 +% 1442695040888963407;
            letter.* = alphabet[(state >> 33) % alphabet.len];
        }
        var placer = mods.Placer.init(allocator, &plan);
        try placer.prepare(protein[0..protein_len]);
        var alone = mods.Placer.init(allocator, &plan);
        const residues = try plan.residueMasses();
        const set = definition.Definition{ .rule = try rules.resolve("trypsin"), .modifications = plan, .residue_masses = residues };
        var slot_masses: [protein.len + 2]mass.Delta = undefined;
        var counter = mods.Counter.init(allocator, &plan, 1);
        if (counter) |*prefix_sums| try prefix_sums.prepare(protein[0..protein_len]);
        for (0..protein_len) |start| {
            for (start + 1..protein_len + 1) |end| {
                const span = mods.ProteinSpan{ .start = start, .end = end, .protein_n = start == 0, .protein_c = end == protein_len };
                const peptide = protein[start..end];
                try placer.select(span);
                var base: mass.Mass = mass.WATER;
                for (peptide) |letter| base += residues.of(letter);
                var recorder = Recorder{ .allocator = allocator, .base = base };
                try placer.forEach(&recorder);
                try alone.selectPeptide(peptide, span.protein_n, span.protein_c);
                var alone_recorder = Recorder{ .allocator = allocator, .base = base };
                try alone.forEach(&alone_recorder);
                try std.testing.expectEqual(recorder.forms.items.len, alone_recorder.forms.items.len);
                for (recorder.forms.items, alone_recorder.forms.items, recorder.placements.items, alone_recorder.placements.items) |a, b, pa, pb| {
                    try std.testing.expectEqualStrings(a.text, b.text);
                    try std.testing.expectEqual(a.mass, b.mass);
                    try std.testing.expectEqual(.eq, mods.Placement.order(&pa, &pb));
                }
                const expected = try oracle.forms(allocator, &standard, fixed.items, variable.items, plan.max_variable, peptide, span.protein_n, span.protein_c);
                try std.testing.expectEqual(expected.len, recorder.forms.items.len);
                if (plan.capped) {
                    try std.testing.expect(counter == null);
                } else if (counter) |*prefix_sums| {
                    const counted = try prefix_sums.countSpan(span);
                    try std.testing.expectEqual(@as(u64, expected.len), counted.peptidoforms);
                    try std.testing.expectEqual(placer.modifiable(), counted.modifiable);
                }
                for (expected, recorder.forms.items, recorder.placements.items, 0..) |want, got, placement, index| {
                    try std.testing.expectEqualStrings(want.text, got.text);
                    try std.testing.expectEqual(want.mass, got.mass);
                    var marks: usize = 0;
                    for (placement.slots[0..placement.len], placement.ids[0..placement.len]) |slot, id| {
                        if (@intFromEnum(id) >= mods.MAX_DECLARATIONS) continue;
                        try std.testing.expectEqual(want.key[marks], slot * 64 + @intFromEnum(id));
                        marks += 1;
                    }
                    try std.testing.expectEqual(want.key.len, marks);
                    try std.testing.expectEqualSlices(mass.Delta, want.slots, set.slotMasses(peptide, &placement, &slot_masses));
                    if ((!ends_fixed or placer.inCanonicalOrder()) and index > 0) try std.testing.expectEqual(.lt, mods.Placement.order(&recorder.placements.items[index - 1], &placement));
                }
                const low: mass.Mass = (state >> 7) % 2_000 * mass.PER_DALTON;
                const high = low + (state >> 19) % 1_500 * mass.PER_DALTON;
                var within: u64 = 0;
                for (expected) |want| within += @intFromBool(want.mass > 0 and want.mass >= low and want.mass <= high);
                try std.testing.expectEqual(within, try placer.countWithin(base, low, high));
            }
        }
    }
}

test "[failure] - [placements]: a count past 2^64 fails with counter overflow, one below it is exact, and a longer span is refused" {
    const allocator = std.testing.allocator;
    const choices = [_][]const u8{ "[+1]@A", "[+2]@A", "[+3]@A", "[+4]@A", "[+5]@A" };
    const protein = try allocator.alloc(u8, 100_000);
    defer allocator.free(protein);
    @memset(protein, 'A');
    const cases = [_]struct { usize, usize, bool }{
        .{ 4, 4096, false }, .{ 5, 4096, false }, .{ 4, 4096, true },                  .{ 5, 4096, true },
        .{ 1, 5000, false }, .{ 3, 5000, true },  .{ 1, mods.MAX_PEPTIDE_LEN, false }, .{ 2, mods.MAX_PEPTIDE_LEN, true },
    };
    for (cases) |case| {
        const per_residue, const len, const terminal = case;
        var plan = mods.Plan{};
        for (choices[0..per_residue]) |text| try plan.add(.variable, text);
        if (terminal) try plan.add(.variable, "[+7]@N-term");
        try plan.finish(5, false);
        var ways = [_]u128{ 1, 0, 0, 0, 0, 0 };
        for (0..len + @intFromBool(terminal)) |index| {
            const options: u128 = if (index < len) per_residue else 1;
            var k: usize = 5;
            while (k > 0) : (k -= 1) ways[k] += ways[k - 1] * options;
        }
        var expected: u128 = 0;
        for (ways) |value| expected += value;
        const span = mods.ProteinSpan{ .start = 0, .end = len, .protein_n = true, .protein_c = true };

        var counter = mods.Counter.init(allocator, &plan, 1).?;
        defer counter.deinit();
        try counter.prepare(protein[0..len]);
        if (std.math.cast(u64, expected)) |forms| {
            try std.testing.expectEqual(forms, (try counter.countSpan(span)).peptidoforms);
        } else try std.testing.expectError(error.CounterOverflow, counter.countSpan(span));

        if (per_residue != 1) continue;
        var placer = mods.Placer.init(allocator, &plan);
        defer placer.deinit();
        try placer.prepare(protein[0..len]);
        try placer.select(span);
        if (std.math.cast(u64, expected)) |forms| {
            try std.testing.expectEqual(forms, try placer.countWithin(mass.WATER, 1, std.math.maxInt(mass.Mass)));
        } else try std.testing.expectError(error.CounterOverflow, placer.countWithin(mass.WATER, 1, std.math.maxInt(mass.Mass)));
    }
    var plan = mods.Plan{};
    try plan.add(.variable, "[+1]@A");
    try plan.finish(1, false);
    const span = mods.ProteinSpan{ .start = 0, .end = mods.MAX_PEPTIDE_LEN + 1, .protein_n = true, .protein_c = true };
    var counter = mods.Counter.init(allocator, &plan, 1).?;
    defer counter.deinit();
    try counter.prepare(protein[0..span.end]);
    try std.testing.expectError(error.PeptideTooLong, counter.countSpan(span));
    var placer = mods.Placer.init(allocator, &plan);
    defer placer.deinit();
    try placer.prepare(protein[0..span.end]);
    try std.testing.expectError(error.PeptideTooLong, placer.select(span));
    try std.testing.expectError(error.PeptideTooLong, placer.selectPeptide(protein[0..span.end], true, true));
}

test "[property] - [forms]: rows and counts equal the spans' reference peptidoforms within the window" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const standard = mass.Residues.standard();

    var prng = std.Random.DefaultPrng.init(17);
    const random = prng.random();
    for (0..60) |_| {
        var text: std.ArrayList(u8) = .empty;
        const records = random.intRangeAtMost(usize, 1, 4);
        for (0..records) |index| {
            try text.print(allocator, ">p{d}\n", .{index});
            const len = random.intRangeAtMost(usize, 1, 30);
            for (0..len) |position| {
                const letters = "MKRSTYQNCAPGEX";
                const pick = if (position == 0 and random.boolean()) 'M' else letters[random.uintLessThan(usize, letters.len - @intFromBool(random.uintLessThan(u8, 8) != 0))];
                try text.append(allocator, pick);
            }
            try text.append(allocator, '\n');
        }
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = text.items });
        const path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", allocator);

        var declarations: std.ArrayList(definition.Declaration) = .empty;
        const initiator = random.boolean();
        var fixed: std.ArrayList(oracle.Declaration) = .empty;
        var variable: std.ArrayList(oracle.Declaration) = .empty;
        var plan = mods.Plan{};
        for (DIGEST_POOL) |entry| {
            if (random.uintLessThan(u8, 3) == 0) continue;
            plan.add(entry.kind, entry.source) catch continue;
            try declarations.append(allocator, .{ .kind = entry.kind, .text = entry.source });
            try (if (entry.kind == .fixed) &fixed else &variable).append(allocator, entry.declaration);
        }
        const limit = random.uintLessThan(usize, 6);
        const max_variable: ?usize = if (variable.items.len > 0) limit else null;
        try plan.finish(max_variable, false);
        var window = mass.Window{};
        var mass_window: ?mass.Window = null;
        if (random.boolean()) {
            window.min = random.intRangeAtMost(u64, 0, 1500) * mass.PER_DALTON;
            window.max = window.min + random.intRangeAtMost(u64, 0, 1500) * mass.PER_DALTON;
            mass_window = window;
        }
        const span_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 2, .initiator_met = initiator }, null);
        const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 2, .initiator_met = initiator, .mass = mass_window, .modifications = declarations.items, .max_variable = max_variable }, null);

        const spans_tsv = try digestJob(allocator, path, &span_set, .tsv);
        const sequences = blk: {
            var list: std.ArrayList([]const u8) = .empty;
            var lines = std.mem.splitScalar(u8, text.items, '\n');
            while (lines.next()) |line| {
                if (line.len > 0 and line[0] != '>') try list.append(allocator, line);
            }
            break :blk list.items;
        };

        var expected: std.Io.Writer.Allocating = .init(allocator);
        var expected_forms: usize = 0;
        var expected_occurrences: usize = 0;
        var rows = std.mem.splitScalar(u8, command.rowsOf(spans_tsv), '\n');
        _ = rows.next();
        while (rows.next()) |row| {
            if (row.len == 0) continue;
            var fields = std.mem.splitScalar(u8, row, '\t');
            const record = try std.fmt.parseInt(usize, fields.next().?, 10);
            const identifier = fields.next().?;
            const start = try std.fmt.parseInt(usize, fields.next().?, 10);
            const end = try std.fmt.parseInt(usize, fields.next().?, 10);
            const missed = fields.next().?;
            const sequence = sequences[record];
            const peptide = sequence[start..end];
            if (std.mem.indexOfScalar(u8, peptide, 'X') != null) continue;
            const protein_n = start == 0 or (initiator and start == 1 and sequence[0] == 'M');
            const forms = try oracle.forms(allocator, &standard, fixed.items, variable.items, plan.max_variable, peptide, protein_n, end == sequence.len);
            var kept: usize = 0;
            for (forms) |form| {
                if (form.mass <= 0 or form.mass < window.min or (window.max != null and form.mass > window.max.?)) continue;
                kept += 1;
                try expected.writer.print("{d}\t{s}\t{d}\t{d}\t{s}\t{s}\t", .{ record, identifier, start, end, missed, form.text });
                try mass.formatDaltons(@intCast(form.mass), &expected.writer);
                try expected.writer.writeByte('\n');
            }
            expected_forms += kept;
            expected_occurrences += @intFromBool(kept > 0);
        }
        const raw = try digestJob(allocator, path, &set, .forms);
        const got = command.rowsOf(raw);
        const header = "record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n";
        if (expected_forms == 0) {
            try std.testing.expectEqualStrings("", raw);
        } else {
            try std.testing.expect(std.mem.startsWith(u8, got, header));
            try std.testing.expectEqualStrings(expected.written(), got[header.len..]);
        }

        const count_line = try digestJob(allocator, path, &set, .count);
        if (!plan.onlyResidueFixed()) {
            const occurrences_field = try std.fmt.allocPrint(allocator, "\toccurrences={d}\tskipped=", .{expected_occurrences});
            try std.testing.expect(std.mem.indexOf(u8, count_line, occurrences_field) != null);
            const peptidoforms = try std.fmt.allocPrint(allocator, "\tpeptidoforms={d}\t", .{expected_forms});
            try std.testing.expect(std.mem.indexOf(u8, count_line, peptidoforms) != null);
        } else {
            try std.testing.expect(std.mem.indexOf(u8, count_line, "\tpeptidoforms=") == null);
        }
    }
}

test "[edge] - [forms]: a declaration on several end positions keeps its forms in a mass window" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">q\nQAK\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", allocator);
    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+100]@N-term,N-term:Q,C-term,C-term:K" }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .mass = .{ .min = 740 * mass.PER_DALTON, .max = 750 * mass.PER_DALTON }, .modifications = &fixed }, null);
    const forms = try digestJob(allocator, path, &set, .forms);
    try std.testing.expectEqualStrings("record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n0\tq\t0\t3\t0\t[+100]-Q[+100]AK[+100]-[+100]\t745.201218979\n", command.rowsOf(forms));
    const count = try digestJob(allocator, path, &set, .count);
    try std.testing.expect(std.mem.indexOf(u8, count, "\tpeptidoforms=1\t") != null);
}

test "[integration] - [forms]: a definition file declares the same modifications as the options" {
    const document =
        \\{"schema":"zpx.definition.v2","rule":"trypsin","missed":1,"mass":{"min":200,"max":2000},
        \\ "fixed":["[Carbamidomethyl]@C"],"variable":["[Oxidation]@M","[Acetyl]@Protein-N-term"],"max_variable":2}
    ;
    var from_file_set = try definition.parse(std.testing.allocator, document, null);
    defer from_file_set.deinit();
    const from_file = try digestJob(std.testing.allocator, "tests/data/mods.fa", &from_file_set, .forms);
    defer std.testing.allocator.free(from_file);

    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }};
    const variable = [_]definition.Declaration{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" } };
    const from_options_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .mass = .{ .min = 200 * mass.PER_DALTON, .max = 2000 * mass.PER_DALTON }, .modifications = &(fixed ++ variable), .max_variable = 2 }, null);
    const from_options = try digestJob(std.testing.allocator, "tests/data/mods.fa", &from_options_set, .forms);
    defer std.testing.allocator.free(from_options);
    try std.testing.expectEqualStrings(from_options, from_file);
    try std.testing.expect(from_file.len > 0);
}

test "[failure] - [definition file]: a definition file names the field of each invalid modification" {
    const prefix = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",";
    const cases = [_]struct { document: []const u8, field: []const u8, message: []const u8 }{
        .{ .document = prefix ++ "\"fixed\":\"[Carbamidomethyl]@C\"}", .field = "fixed", .message = "expected an array of [TERM]@POSITIONS strings" },
        .{ .document = prefix ++ "\"fixed\":[1]}", .field = "fixed", .message = "expected an array of [TERM]@POSITIONS strings" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidised]@M\"]}", .field = "fixed[0]", .message = "names no Unimod record" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidation]@m\"]}", .field = "fixed[0]", .message = "expected [TERM]@POSITIONS: a Unimod name or accession, a formula, or a signed mass, then residues or termini" },
        .{ .document = prefix ++ "\"fixed\":[\"[Carbamidomethyl]@C\",\"[Acetyl]@C\"]}", .field = "fixed[1]", .message = "two fixed modifications on one position" },
        .{ .document = prefix ++ "\"fixed\":[\"[-200]@M\"]}", .field = "fixed[0]", .message = "leaves a residue weighing zero or less" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\"]}", .field = "max_variable", .message = "required with variable modifications" },
        .{ .document = prefix ++ "\"max_variable\":1}", .field = "max_variable", .message = "requires variable modifications" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\"],\"max_variable\":6}", .field = "max_variable", .message = "expected 0 to 5" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidation]@M^1\"]}", .field = "fixed[0]", .message = "a fixed modification takes no cap" },
        .{ .document = prefix ++ "\"variable\":[\"[Phospho]@G\"],\"max_variable\":1,\"strict_sites\":true}", .field = "variable[0]", .message = "a modification is declared outside its Unimod sites" },
        .{ .document = prefix ++ "\"strict_sites\":1}", .field = "strict_sites", .message = "expected true or false" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\",\"[Oxidation]@M\"],\"max_variable\":1}", .field = "variable[1]", .message = "declared twice; one declaration lists every site, as in [Phospho]@S,T,Y" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M^1\",\"[Oxidation]@W^1\"],\"max_variable\":2}", .field = "variable[1]", .message = "declared twice; one declaration lists every site, as in [Phospho]@S,T,Y" },
        .{ .document = prefix ++ "\"fixed_mods\":{\"C\":57.021464}}", .field = "fixed_mods", .message = "unknown field" },
        .{ .document = "{\"schema\":\"zpx.definition.v1\",\"rule\":\"trypsin\",\"fixed\":[]}", .field = "schema", .message = "zpx.definition.v1 is not read; write zpx.definition.v3" },
    };
    for (cases) |case| {
        var detail: definition.Diagnostic = .{};
        try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, case.document, &detail));
        try std.testing.expectEqualStrings(case.field, detail.field.?.slice());
        try std.testing.expectEqualStrings(case.message, detail.message.?);
        try oracle.expectFieldPosition(case.document, &detail);
    }
}

test "[integration] - [forms]: the fixture's peptidoforms equal their reviewed golden and the library run" {
    const forms = try runCommand(std.testing.allocator, &.{
        "tests/data/mods.fa", "--digest",            "trypsin",                 "--missed",      "1",
        "--fixed",            "[Carbamidomethyl]@C", "--variable",              "[Oxidation]@M", "--variable",
        "[Phospho]@S,T,Y",    "--variable",          "[Acetyl]@Protein-N-term", "--variable",    "[Gln->pyro-Glu]@N-term:Q",
        "--max-variable",     "2",                   "--format",                "forms",
    });
    defer std.testing.allocator.free(forms);
    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }};
    const variable = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" },
        .{ .kind = .variable, .text = "[Gln->pyro-Glu]@N-term:Q" },
    };
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &(fixed ++ variable), .max_variable = 2 }, null);
    const library = try digestJob(std.testing.allocator, "tests/data/mods.fa", &set, .forms);
    defer std.testing.allocator.free(library);
    try std.testing.expectEqualStrings(forms, library);
    try std.testing.expectEqualStrings(@embedFile("golden/mods/forms.tsv"), command.rowsOf(forms));
    try std.testing.expect(std.mem.startsWith(u8, forms, "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":null},\"initiator_met\":false,\"ambiguity\":\"skip\",\"mass\":null," ++
        "\"fixed\":[\"[Carbamidomethyl]@C\"],\"variable\":[\"[Oxidation]@M\",\"[Phospho]@S,T,Y\",\"[Acetyl]@Protein-N-term\",\"[Gln->pyro-Glu]@N-term:Q\"],\"max_variable\":2,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t"));
}

fn explainText(allocator: std.mem.Allocator, text: []const u8) ![]u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    try mods.writeExplanation(&output.writer, text);
    return output.toOwnedSlice();
}

fn matchesOf(allocator: std.mem.Allocator, delta: []const u8, tolerance: mass.Mass, pairs: bool) ![]u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    try mods.writeMatches(allocator, &output.writer, try mass.parseSignedDaltons(delta), tolerance, pairs);
    return output.toOwnedSlice();
}

test "[unit] - [mods table]: starts at accession 1 and has one row per record, with deltas and sites" {
    const allocator = std.testing.allocator;
    var table: std.Io.Writer.Allocating = .init(allocator);
    defer table.deinit();
    try mods.writeTable(&table.writer);
    const list = table.written();
    try std.testing.expect(std.mem.startsWith(u8, list, "accession\tname\tdelta\tunimod_delta\tformula\tunimod_sites\n" ++
        "1\tAcetyl\t42.010564683\t42.010565\tH2C2O\tT,Protein-N-term,S,C,N-term,K,Y,H,R\n" ++
        "2\tAmidated\t-0.984015583\t-0.984016\tHNO-1\tC-term,Protein-C-term\n"));
    try std.testing.expectEqual(@as(usize, 1561), std.mem.count(u8, list, "\n"));
}

test "[unit] - [mods explanation]: states a declaration's term, delta, positions, cap, and whether Unimod lists its sites" {
    const allocator = std.testing.allocator;
    const explained = try explainText(allocator, "[TMTpro]@K,N-term^1");
    defer allocator.free(explained);
    try std.testing.expectEqualStrings(
        \\term: TMTpro
        \\accession: 2016
        \\name: TMTpro
        \\delta: 304.207145303
        \\unimod_delta: 304.207146
        \\formula: H25C8[13C7]N[15N2]O3
        \\unimod_sites: T,S,H,Protein-N-term,N-term,K,Y
        \\positions: K,N-term
        \\cap: 1
        \\within_unimod_sites: true
        \\
    , explained);
    const outside = try explainText(allocator, "[Oxidation]@G");
    defer allocator.free(outside);
    try std.testing.expect(std.mem.endsWith(u8, outside, "positions: G\nwithin_unimod_sites: false\n"));
    const custom = try explainText(allocator, "-18.010565");
    defer allocator.free(custom);
    try std.testing.expectEqualStrings("term: -18.010565\ndelta: -18.010565000\n", custom);
}

test "[unit] - [mass lookup]: matches a delta to records and pairs within the tolerance, ties by accession" {
    const allocator = std.testing.allocator;
    const single = try matchesOf(allocator, "79.966331", try mass.parseDaltons("0.000001"), false);
    defer allocator.free(single);
    try std.testing.expectEqualStrings("error\tdelta\taccessions\tnames\n-0.000000113\t79.966330887\t21\tPhospho\n", single);
    const tied = try matchesOf(allocator, "-0.984015583", 0, false);
    defer allocator.free(tied);
    try std.testing.expectEqualStrings("error\tdelta\taccessions\tnames\n" ++
        "0.000000000\t-0.984015583\t2\tAmidated\n" ++
        "0.000000000\t-0.984015583\t555\tAsp->Asn\n" ++
        "0.000000000\t-0.984015583\t561\tGlu->Gln\n" ++
        "0.000000000\t-0.984015583\t2141\tc-type-ion\n", tied);
    const pairs = try matchesOf(allocator, "95.961245506", 0, true);
    defer allocator.free(pairs);
    try std.testing.expect(std.mem.indexOf(u8, pairs, "0.000000000\t95.961245506\t21+35\tPhospho+Oxidation\n") != null);
    const self_pair = try matchesOf(allocator, "31.989829238", 0, true);
    defer allocator.free(self_pair);
    try std.testing.expect(std.mem.indexOf(u8, self_pair, "0.000000000\t31.989829238\t35+35\tOxidation+Oxidation\n") != null);
    const none = try matchesOf(allocator, "100000", mods.DEFAULT_TOLERANCE, false);
    defer allocator.free(none);
    try std.testing.expectEqualStrings("error\tdelta\taccessions\tnames\n", none);
}

test "[cli] - [mods --explain]: a formula is explained by the formula it gives" {
    var stdout_buffer: [512]u8 = undefined;
    var stderr_buffer: [128]u8 = undefined;
    const result = try command.run(&.{ "mods", "--explain", "[Formula:C2H3NO]@C" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expectEqualStrings("term: Formula:C2H3NO\ndelta: 57.021463719\nformula: C2H3NO\npositions: C\n", result.stdout);
}

test "[fuzz] - [declarations]: any text is accepted or refused, and each span's placements count what the counter counts when it is exact" {
    try fuzz.run(fuzzDeclarations, &.{
        &.{ "[Carbamidomethyl]@C", "[Oxidation]@M", "MCKMCR" },
        &.{ "[Formula:H-1N-1O]@Protein-C-term", "[Phospho]@S,T,Y^2", "STYKSPR" },
        &.{ "[+42.010565]@N-term:G", "[UNIMOD:7]@N,Q^1,C-term", "GNQAQN" },
    });
}

const MAX_FUZZ_PROTEIN = 12;

const Counted = struct {
    forms: u64 = 0,

    pub fn form(self: *Counted, _: *mods.Placer, _: mass.Delta) error{}!void {
        self.forms += 1;
    }
};

fn fuzzDeclarations(_: void, smith: *std.testing.Smith) !void {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var plan = mods.Plan{};
    var texts: [2][fuzz.MAX_PART]u8 = undefined;
    for ([_]mods.Kind{ .fixed, .variable }, &texts) |kind, *buffer| {
        const text = buffer[0..smith.slice(buffer)];
        plan.add(kind, text) catch continue;
    }
    plan.finish(if (plan.hasVariable()) 2 else null, false) catch return;

    var letters: [MAX_FUZZ_PROTEIN]u8 = undefined;
    const protein = letters[0..smith.slice(&letters)];
    for (protein) |*letter| letter.* = "ACDEFGHIKLMNPQRSTVWY"[letter.* % 20];
    var counter = mods.Counter.init(allocator, &plan, 1);
    if (counter) |*exact| try exact.prepare(protein);
    var placer = mods.Placer.init(allocator, &plan);
    defer placer.deinit();
    try placer.prepare(protein);
    for (0..protein.len) |start| {
        for (start + 1..protein.len + 1) |end| {
            const span = mods.ProteinSpan{ .start = start, .end = end, .protein_n = start == 0, .protein_c = end == protein.len };
            try placer.select(span);
            var counted = Counted{};
            try placer.forEach(&counted);
            if (counter) |*exact| try std.testing.expectEqual(@as(u64, counted.forms), (try exact.countSpan(span)).peptidoforms);
        }
    }
}

test "[unit] - [declarations]: ProForma 2.1 global-modification forms, and failures" {
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Oxidation]@M");
        const oxidation = plan.modification(mods.Id.variable(0));
        try std.testing.expectEqualStrings("Oxidation", oxidation.term);
        try std.testing.expectEqual(@as(u16, 35), oxidation.record.?.accession());
        try std.testing.expectEqual(null, oxidation.cap);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Phospho]@S,T,Y^2");
        try std.testing.expectEqual(@as(?u8, 2), plan.modification(mods.Id.variable(0)).cap);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Oxidation]@M^5");
        try std.testing.expectEqual(@as(?u8, 5), plan.modification(mods.Id.variable(0)).cap);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[UNIMOD:2016]@K,N-term");
        try std.testing.expectEqual(@as(mass.Delta, 304_207_145_303), plan.modification(mods.Id.variable(0)).delta);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Formula:C2H3NO]@C");
        try std.testing.expectEqual(@as(mass.Delta, 57_021_463_719), plan.modification(mods.Id.variable(0)).delta);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Formula:[13C2][12C-2]H2N]@K");
        try std.testing.expectEqual(@as(mass.Delta, 18_025_433_739), plan.modification(mods.Id.variable(0)).delta);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[-18.010565]@C-term");
        try std.testing.expectEqual(@as(mass.Delta, -18_010_565_000), plan.modification(mods.Id.variable(0)).delta);
    }
    {
        var plan = mods.Plan{};
        try plan.add(.variable, "[Xlink:DTSSP[88]]@K");
        try std.testing.expectEqualStrings("Xlink:DTSSP[88]", plan.modification(mods.Id.variable(0)).term);
    }

    const unknown = [_][]const u8{ "[Oxidised]@M", "[UNIMOD:14]@M", "[UNIMOD:99999]@M" };
    for (unknown) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.UnknownModification, plan.add(.variable, text));
    }
    const invalid = [_][]const u8{
        "",                  "Oxidation@M",        "[Oxidation]",     "[Oxidation]@",       "[Oxidation]M",
        "[Oxidation]@m",     "[Oxidation]@X",      "[Oxidation]@B",   "[Oxidation]@MM",     "[+1.2.3]@M",
        "[Oxidation]@M,",    "[]@M",               "[+1e3]@M",        "[Oxidation]@n-term", "[Acetyl]@N-term:",
        "[Acetyl]@N-term:X", "[Acetyl]@Protein-N", "[Oxidation@M",    "[[Oxidation]@M",     "[+]@M",
        "[+.5]@M",           "[Oxidation]@M^",     "[Oxidation]@M^x", "[Oxidation]@M^+1",   "[Oxidation]@^1",
        "[Oxidation]@M^1^1", "[Oxidation]@M^0_2",  "[+1.]@M",
    };
    for (invalid) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.InvalidModification, plan.add(.variable, text));
    }
    for ([_][]const u8{ "[UNIMOD:x]@M", "[UNIMOD:3_5]@M", "[UNIMOD:+35]@M", "[UNIMOD:]@M" }) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.InvalidAccession, plan.add(.variable, text));
    }
    {
        var plan = mods.Plan{};
        try std.testing.expectError(error.InvalidComposition, plan.add(.variable, "[Formula:Xx]@M"));
    }
    for ([_][]const u8{ "[Oxidation]@M,M", "[Acetyl]@N-term,K,N-term" }) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.RepeatedPosition, plan.add(.variable, text));
    }
    for ([_][]const u8{ "[Oxidation]@M^0", "[Oxidation]@M^6", "[Oxidation]@M^255" }) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.InvalidCap, plan.add(.variable, text));
    }
    for ([_][]const u8{ "[+1.0000000001]@M", "[-0.0000000000]@M" }) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.InvalidDelta, plan.add(.variable, text));
    }
    for ([_][]const u8{ "[+576460753]@M", "[-9999999999]@M", "[+99999999999999999999.5]@M" }) |text| {
        var plan = mods.Plan{};
        try std.testing.expectError(error.DeltaTooLarge, plan.add(.variable, text));
    }
}

fn tabulatedDeltas(allocator: std.mem.Allocator) !std.ArrayList(mass.Delta) {
    var deltas: std.ArrayList(mass.Delta) = .empty;
    errdefer deltas.deinit(allocator);
    for (0..std.math.maxInt(u16) + 1) |accession| {
        if (mods.byAccession(@intCast(accession))) |record| try deltas.append(allocator, record.delta());
    }
    return deltas;
}

fn pairsWithin(deltas: []const mass.Delta, target: mass.Delta, tolerance: u64) usize {
    var expected: usize = 0;
    for (deltas, 0..) |first, i| {
        const rest = @as(i128, first) - target;
        if (@abs(rest) <= tolerance) expected += 1;
        for (deltas[i..]) |second| {
            if (@abs(rest + second) <= tolerance) expected += 1;
        }
    }
    return expected;
}

test "[property] - [unimod]: mass matches equal a scan of every record and every pair" {
    const allocator = std.testing.allocator;
    var deltas = try tabulatedDeltas(allocator);
    defer deltas.deinit(allocator);
    var seed: u64 = 7;
    for (0..12) |trial| {
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const a = (seed >> 11) % deltas.items.len;
        const b = (seed >> 29) % deltas.items.len;
        const target: mass.Delta = switch (trial % 3) {
            0 => deltas.items[a] + @as(mass.Delta, @intCast((seed >> 50) % 2000)) - 1000,
            1 => deltas.items[a] + deltas.items[b],
            else => @as(mass.Delta, @intCast((seed >> 20) % 400_000_000_000)) - 100_000_000_000,
        };
        const tolerance: u64 = (seed >> 40) % 20_000_000;
        var found = try mods.MassMatches.find(allocator, target, tolerance, true);
        defer found.deinit(allocator);
        try std.testing.expectEqual(pairsWithin(deltas.items, target, tolerance), found.matches.items.len);
        for (found.matches.items, 0..) |match, at| {
            const sum = @as(i128, match.first.delta()) + (if (match.second) |s| s.delta() else 0);
            try std.testing.expectEqual(sum - target, match.error_nda);
            if (at > 0) try std.testing.expect(@abs(found.matches.items[at - 1].error_nda) <= @abs(match.error_nda));
        }
    }
    var both = try mods.MassMatches.find(allocator, 95_961_245_506, 1000, true);
    defer both.deinit(allocator);
    var named = false;
    for (both.matches.items) |match| {
        if (match.second) |second| {
            if (match.first.accession() == 21 and second.accession() == 35) named = true;
        }
    }
    try std.testing.expect(named);
}

test "[edge] - [unimod]: a tolerance past 2^63 - 1 nDa searches as that tolerance" {
    const allocator = std.testing.allocator;
    var deltas = try tabulatedDeltas(allocator);
    defer deltas.deinit(allocator);
    for ([_]mass.Delta{ std.math.minInt(mass.Delta), std.math.maxInt(mass.Delta) }) |target| {
        var found = try mods.MassMatches.find(allocator, target, std.math.maxInt(u64), true);
        defer found.deinit(allocator);
        try std.testing.expectEqual(pairsWithin(deltas.items, target, std.math.maxInt(mass.Delta)), found.matches.items.len);
        for (found.matches.items) |match| {
            const sum = @as(i128, match.first.delta()) + (if (match.second) |s| s.delta() else 0);
            try std.testing.expectEqual(sum - target, match.error_nda);
        }
    }
}

test "[edge] - [plans]: a modification's delta is refused past a sixteenth of the delta range, so no placement's sum overflows" {
    const largest = (std.math.maxInt(mass.Delta) / 16) / mass.PER_DALTON;
    var plan = mods.Plan{};
    var text: [64]u8 = undefined;
    try plan.add(.variable, try std.fmt.bufPrint(&text, "[+{d}]@M", .{largest}));
    try plan.add(.variable, try std.fmt.bufPrint(&text, "[-{d}]@W", .{largest}));
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.variable, try std.fmt.bufPrint(&text, "[+{d}]@S", .{largest + 1})));
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.fixed, try std.fmt.bufPrint(&text, "[-{d}]@C", .{largest + 1})));
    var formula: [64]u8 = undefined;
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.variable, try std.fmt.bufPrint(&formula, "[Formula:C{d}]@S", .{largest / 12 + 1})));
    var nanodalton = mods.Plan{};
    try nanodalton.add(.variable, "[+576460752.303423487]@M");
    var past = mods.Plan{};
    try std.testing.expectError(error.DeltaTooLarge, past.add(.variable, "[+576460752.303423488]@M"));
}

test "[failure] - [counting]: the prefix-sum counter is made only for plans it counts exactly" {
    var plain = mods.Plan{};
    try plain.add(.variable, "[Oxidation]@M^2");
    try plain.finish(2, false);
    try std.testing.expect(mods.Counter.init(std.testing.allocator, &plain, 1) != null);
    var capped = mods.Plan{};
    try capped.add(.variable, "[Oxidation]@M^1");
    try capped.finish(2, false);
    try std.testing.expect(mods.Counter.init(std.testing.allocator, &capped, 1) == null);
    var light = mods.Plan{};
    try light.add(.variable, "[-500]@N-term");
    try light.finish(1, false);
    try std.testing.expect(mods.Counter.init(std.testing.allocator, &light, 1) == null);
    try std.testing.expect(mods.Counter.init(std.testing.allocator, &light, 10) != null);
}

test "[edge] - [plans]: a declaration that fills the plan's text exactly is kept, and one byte more is refused as text" {
    var fill: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&fill);
    try writer.writeAll("[Formula:C1");
    while (writer.buffered().len + "H1]@S".len <= fill.len) try writer.writeAll("H1");
    try writer.writeAll("]@S");
    try std.testing.expectEqual(fill.len, writer.buffered().len);
    var plan = mods.Plan{};
    try plan.add(.variable, writer.buffered());
    try std.testing.expectError(error.ModificationTextTooLong, plan.add(.variable, "[+1]@M"));
    try std.testing.expectEqual(@as(u8, 1), plan.variable_count);
}

test "[unit] - [plans]: queries give each id's term, delta, cap, and record" {
    var plan = mods.Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try plan.add(.variable, "[Oxidation]@M^1");
    try plan.add(.variable, "[Acetyl]@Protein-N-term,K");
    try plan.finish(2, false);
    const oxidation = plan.modification(.variable(0));
    try std.testing.expectEqualStrings("Oxidation", oxidation.term);
    try std.testing.expectEqual(mods.byName("Oxidation").?.delta(), oxidation.delta);
    try std.testing.expectEqual(@as(?u8, 1), oxidation.cap);
    try std.testing.expectEqual(mods.byName("Oxidation").?, oxidation.record.?);
    try std.testing.expectEqualStrings("TMT6plex", plan.modification(.fixed(1)).term);
    try std.testing.expectEqual(null, plan.modification(.fixed(0)).cap);
    const ends = plan.usesProteinEnds();
    try std.testing.expect(ends.n and !ends.c);
    var amidated = mods.Plan{};
    try amidated.add(.variable, "[Amidated]@Protein-C-term:K");
    try amidated.finish(1, false);
    try std.testing.expect(!amidated.usesProteinEnds().n and amidated.usesProteinEnds().c);
}

test "[failure] - [placements]: a visitor's error leaves the next walk's caps intact" {
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M^1");
    try plan.add(.variable, "[Phospho]@S");
    try plan.finish(2, false);
    var placer = mods.Placer.init(std.testing.allocator, &plan);
    defer placer.deinit();
    try placer.prepare("MMSS");
    try placer.select(.{ .start = 0, .end = 4, .protein_n = true, .protein_c = true });
    const Stop = struct {
        left: usize,
        pub fn form(self: *@This(), _: *mods.Placer, _: mass.Delta) error{Stop}!void {
            if (self.left == 0) return error.Stop;
            self.left -= 1;
        }
    };
    var stop = Stop{ .left = 2 };
    try std.testing.expectError(error.Stop, placer.forEach(&stop));
    const Count = struct {
        forms: usize = 0,
        pub fn form(self: *@This(), _: *mods.Placer, _: mass.Delta) error{}!void {
            self.forms += 1;
        }
    };
    var counted = Count{};
    try placer.forEach(&counted);
    try std.testing.expectEqual(10, counted.forms);
}

test "[failure] - [plans]: one modification is declared once per kind, under any name and on any positions" {
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M^1");
    for ([_][]const u8{ "[UNIMOD:35]@M", "[Oxidation]@N-term:M^1", "[Oxidation]@W^1", "[U:oxidation]@W" }) |text| {
        try std.testing.expectError(error.RepeatedModification, plan.add(.variable, text));
    }
    try plan.add(.variable, "[Acetyl]@N-term");
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Acetyl]@Protein-N-term"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Acetyl]@C-term"));
    try plan.add(.variable, "[+15.994915]@M");
    try plan.add(.variable, "[Formula:O]@M");
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.variable, "[Carbamidomethyl]@N-term");
    try std.testing.expectError(error.RepeatedModification, plan.add(.fixed, "[UNIMOD:4]@K"));
    try std.testing.expectEqual(@as(u8, 5), plan.variable_count);
}

test "[failure] - [plans]: a modification declared variable is refused as fixed on a residue or terminus both take, and accepted elsewhere" {
    for ([_]struct { variable: []const u8, fixed: []const u8, shared: bool }{
        .{ .variable = "[Oxidation]@M", .fixed = "[UNIMOD:35]@M", .shared = true },
        .{ .variable = "[Oxidation]@N-term:M", .fixed = "[Oxidation]@W,M", .shared = true },
        .{ .variable = "[Acetyl]@Protein-N-term", .fixed = "[Acetyl]@N-term", .shared = true },
        .{ .variable = "[Amidated]@C-term", .fixed = "[Amidated]@Protein-C-term", .shared = true },
        .{ .variable = "[Oxidation]@M", .fixed = "[Oxidation]@W", .shared = false },
        .{ .variable = "[Acetyl]@N-term", .fixed = "[Acetyl]@K", .shared = false },
        .{ .variable = "[Methyl]@C-term", .fixed = "[Methyl]@N-term", .shared = false },
    }) |case| {
        errdefer std.debug.print("{s} variable, {s} fixed\n", .{ case.variable, case.fixed });
        var plan = mods.Plan{};
        try plan.add(.variable, case.variable);
        const added = plan.add(.fixed, case.fixed);
        if (case.shared) try std.testing.expectError(error.RepeatedModification, added) else try added;
    }
}

test "[failure] - [plans]: conflicting, repeated, and capped fixed modifications are refused" {
    var plan = mods.Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Formula:C2H3NO]@C"));
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@N-term:C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C"));
    try std.testing.expectError(error.CappedFixedModification, plan.add(.fixed, "[Oxidation]@M^1"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[UNIMOD:4]@C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C-term:C"));
    try plan.add(.variable, "[Oxidation]@C,M");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@Protein-N-term"));
    try plan.add(.variable, "[Acetyl]@Protein-N-term^1");
    try std.testing.expectEqual(@as(u8, 2), plan.fixed_count);
    try std.testing.expectEqual(@as(u8, 2), plan.variable_count);
    try std.testing.expect(!plan.onlyResidueFixed());
    var residue_only = mods.Plan{};
    try residue_only.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expect(residue_only.onlyResidueFixed());
    var heavy = mods.Plan{};
    try heavy.add(.fixed, "[-100]@G");
    try std.testing.expectError(error.ResidueWithoutMass, heavy.checkResidues());
    try std.testing.expectEqualStrings("[-100]@G", heavy.residueWithoutMass().?);
    try std.testing.expectError(error.ResidueWithoutMass, heavy.residueMasses());
    var to_zero = mods.Plan{};
    try to_zero.add(.fixed, "[-57.021463719]@G");
    try std.testing.expectError(error.ResidueWithoutMass, to_zero.checkResidues());
    var to_one = mods.Plan{};
    try to_one.add(.fixed, "[-57.021463718]@G");
    try to_one.checkResidues();
    try std.testing.expectEqual(@as(mass.Mass, 1), (try to_one.residueMasses()).of('G'));
    var terminal = mods.Plan{};
    try terminal.add(.fixed, "[-200]@N-term:G");
    try std.testing.expectEqualStrings("[-200]@N-term:G", terminal.residueWithoutMass().?);
    var both_ends = mods.Plan{};
    try std.testing.expectError(error.ConflictingFixedModifications, both_ends.add(.fixed, "[-40]@N-term:G,C-term:G"));
    var ends = mods.Plan{};
    try ends.add(.fixed, "[-40]@N-term:G");
    try std.testing.expectError(error.RepeatedModification, ends.add(.fixed, "[-40]@C-term:G"));
    try std.testing.expectError(error.ConflictingFixedModifications, ends.add(.fixed, "[-41]@C-term:G"));
}

test "[edge] - [plans]: a variable limit caps the plan only while a declared cap is below it, and the limit stays in range" {
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@C,M");
    try plan.add(.variable, "[Acetyl]@Protein-N-term^1");
    try std.testing.expectError(error.InvalidVariableLimit, plan.finish(6, false));
    try plan.finish(1, false);
    try std.testing.expect(!plan.capped);
    var wider = mods.Plan{};
    try wider.add(.variable, "[Oxidation]@C,M");
    try wider.add(.variable, "[Acetyl]@Protein-N-term^1");
    try wider.finish(2, false);
    try std.testing.expect(wider.capped);
}

test "[edge] - [placements]: counting within a window includes forms exactly at its bounds" {
    var plan = mods.Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.finish(1, false);
    var placer = mods.Placer.init(std.testing.allocator, &plan);
    defer placer.deinit();
    try placer.prepare("MK");
    try placer.select(.{ .start = 0, .end = 2, .protein_n = true, .protein_c = true });
    const base = mass.WATER + mass.Residues.standard().of('M') + mass.Residues.standard().of('K');
    const oxidized = base + @as(mass.Mass, @intCast(mods.byName("Oxidation").?.delta()));
    try std.testing.expectEqual(@as(u64, 1), try placer.countWithin(base, oxidized, oxidized + 1));
    try std.testing.expectEqual(@as(u64, 1), try placer.countWithin(base, base - 1, base));
    try std.testing.expectEqual(@as(u64, 2), try placer.countWithin(base, base, oxidized));
    try std.testing.expectEqual(@as(u64, 0), try placer.countWithin(base, oxidized + 1, oxidized + 2));
    try std.testing.expectEqual(@as(u64, 0), try placer.countWithin(base, 0, base - 1));
}

test "[unit] - [mods job]: the default tolerance is 0.01 Da, inclusive" {
    try std.testing.expectEqual(try mass.parseDaltons("0.01"), mods.DEFAULT_TOLERANCE);
    const oxidation = mods.byName("Oxidation").?.delta();
    for ([_]mass.Delta{ 0, 1 }, [_]bool{ true, false }) |beyond, found| {
        var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
        defer output.deinit();
        try mods.writeMatches(std.testing.allocator, &output.writer, oxidation + mods.DEFAULT_TOLERANCE + beyond, mods.DEFAULT_TOLERANCE, false);
        try std.testing.expectEqual(found, std.mem.indexOf(u8, output.written(), "\t35\tOxidation\n") != null);
    }
}

fn unimodText(allocator: std.mem.Allocator, plan: *const mods.Plan, residues: []const u8, placement: *const mods.Placement) ![]const u8 {
    const tags = try allocator.alloc([]const u8, residues.len + 2);
    @memset(tags, "");
    var marks: mods.Marks = .init(plan, residues, placement);
    while (marks.next()) |mark| {
        const held = plan.modification(mark.id);
        tags[mark.slot] = if (held.record) |record| try std.fmt.allocPrint(allocator, "[UNIMOD:{d}]", .{record.accession()}) else try std.fmt.allocPrint(allocator, "[{s}]", .{held.term});
        const read = try mods.resolve(tags[mark.slot][1 .. tags[mark.slot].len - 1]);
        try std.testing.expectEqual(held.delta, read.delta);
        try std.testing.expectEqual(held.record, read.record);
    }
    var text: std.ArrayList(u8) = .empty;
    if (tags[0].len > 0) try text.print(allocator, "{s}-", .{tags[0]});
    for (residues, tags[1..][0..residues.len]) |letter, tag| try text.print(allocator, "{c}{s}", .{ letter, tag });
    if (tags[residues.len + 1].len > 0) try text.print(allocator, "-{s}", .{tags[residues.len + 1]});
    return text.items;
}

test "[property] - [peptidoform]: renders into a slice the bytes it writes to a writer, and by accession the same marks" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x7e47);
    const random = prng.random();
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
        .{ .kind = .variable, .text = "[Methylthio]@C" },
        .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" },
        .{ .kind = .variable, .text = "[Amidated]@C-term" },
        .{ .kind = .variable, .text = "[Formula:C2H2O]@K" },
        .{ .kind = .fixed, .text = "[+0.984]@N-term" },
        .{ .kind = .fixed, .text = "[UNIMOD:34]@R" },
    };
    const plan_limit = 3;
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    for (0..4) |record| {
        try text.print(allocator, ">r{d}\n", .{record});
        for (0..20 + random.uintLessThan(usize, 40)) |_| try text.append(allocator, "MSTYKRPCAGLIE"[random.uintLessThan(usize, 13)]);
        try text.append(allocator, '\n');
    }
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .specificity = .semi, .missed = 1, .modifications = &plan, .max_variable = plan_limit }, null);
    var built = try space.Space.init(allocator, &settings, &scratch);
    defer built.deinit();
    try addText(&built, allocator, text.items, .target);
    var entries = try built.iterator();
    defer entries.deinit();
    var rendered: std.ArrayList(u8) = .empty;
    defer rendered.deinit(allocator);
    var marked: std.Io.Writer.Allocating = .init(allocator);
    defer marked.deinit();
    while (try entries.next()) |entry| {
        try rendered.resize(allocator, mods.peptidoformBound(built.modifications, entry.residues.len));
        const len = mods.renderPeptidoform(built.modifications, entry.residues, &entry.placement, rendered.items);
        marked.clearRetainingCapacity();
        try mods.writePeptidoform(built.modifications, entry.residues, &entry.placement, &marked.writer);
        try std.testing.expectEqualStrings(marked.written(), rendered.items[0..len]);
        marked.clearRetainingCapacity();
        try mods.writeUnimodPeptidoform(built.modifications, entry.residues, &entry.placement, &marked.writer);
        try std.testing.expectEqualStrings(try unimodText(arena.allocator(), built.modifications, entry.residues, &entry.placement), marked.written());
        _ = arena.reset(.retain_capacity);
    }
}

test "[cli] - [mods]: explains a modification, and reports usage errors with status 2" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const explained = try command.run(&.{ "mods", "--explain", "UNIMOD:21" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, explained.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, explained.stdout, "term: UNIMOD:21\naccession: 21\nname: Phospho\ndelta: 79.966330887\n"));
    try std.testing.expectEqualStrings("", explained.stderr);
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "mods", "--mass", "1", "--combinations", "3" }, .message = "zpx: --combinations 3: settings error: expected 1 or 2 [settings.choice]\n" },
        .{ .args = &.{ "mods", "--explain", "Oxidised" }, .message = "zpx: --explain Oxidised: settings error: no Unimod record has this name [settings.unknown-modification]\n" },
    };
    for (cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }
}
test "[failure] - [mods command]: rejects missing, conflicting, and invalid requests" {
    var failure: Failure = .{};
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingMode },
        .{ .args = &.{ "--list", "--mass", "1" }, .err = error.ConflictingModes },
        .{ .args = &.{ "--list", "--tolerance", "1" }, .err = error.MassOptionsWithoutMass },
        .{ .args = &.{ "--mass", "1e3" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--tolerance", "-1" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--combinations", "3" }, .err = error.InvalidChoice },
        .{ .args = &.{ "--mass", "1", "--combinations", "1", "--combinations", "2" }, .err = error.RepeatedOption },
        .{ .args = &.{ "--explain", "Oxidised" }, .err = error.UnknownModification },
        .{ .args = &.{ "--explain", "[Oxidation]@Z" }, .err = error.InvalidModification },
        .{ .args = &.{"--explain"}, .err = error.MissingOptionValue },
        .{ .args = &.{ "--list", "extra" }, .err = error.UnexpectedArgument },
        .{ .args = &.{"--unknown"}, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
        defer output.deinit();
        var cursor = cli.Args.init(case.args);
        try std.testing.expectError(case.err, mods_command.run(std.testing.allocator, std.testing.io, &cursor, &output.writer, &failure));
    }
}
