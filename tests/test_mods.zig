//! Tests modified digestion end to end: `zpx digest --format forms` and `count` against an
//! enumeration written from the declarations alone, the definition file's modification fields,
//! and the command's reviewed goldens.

const std = @import("std");

const mods = @import("zpx").mods;
const cli = @import("main").cli;
const command = @import("main").command;
const definition = @import("zpx").definition;
const digest = @import("zpx").digest;
const digest_command = @import("main").digest_command;
const fasta = @import("zpx").fasta;
const fuzz = @import("fuzz");
const mass = @import("zpx").mass;
const mods_command = @import("main").mods_command;
const rules = @import("zpx").rules;

fn rowsOf(output: []const u8) []const u8 {
    if (output.len == 0 or output[0] != '#') return output;
    return output[std.mem.indexOfScalar(u8, output, '\n').? + 1 ..];
}

const Reference = struct {
    const Form = struct { text: []const u8, mass: i128, key: []const u32 };

    fn matches(target: mods.Site, slot: usize, peptide: []const u8, protein_n: bool, protein_c: bool) bool {
        const len = peptide.len;
        if (slot == 0) return target.residue == null and (target.position == .n_term or (target.position == .protein_n_term and protein_n));
        if (slot == len + 1) return target.residue == null and (target.position == .c_term or (target.position == .protein_c_term and protein_c));
        if (target.residue != peptide[slot - 1]) return false;
        return switch (target.position) {
            .anywhere => true,
            .n_term => slot == 1,
            .protein_n_term => slot == 1 and protein_n,
            .c_term => slot == len,
            .protein_c_term => slot == len and protein_c,
        };
    }

    fn forms(
        allocator: std.mem.Allocator,
        fixed: []const mods.Declaration,
        variable: []const mods.Declaration,
        limit: usize,
        peptide: []const u8,
        protein_n: bool,
        protein_c: bool,
    ) ![]Form {
        const slots = peptide.len + 2;
        const fixed_at = try allocator.alloc(?usize, slots);
        const options = try allocator.alloc(std.ArrayList(usize), slots);
        for (0..slots) |slot| {
            fixed_at[slot] = null;
            options[slot] = .empty;
            for (fixed, 0..) |declaration, id| {
                for (declaration.sites()) |target| {
                    if (matches(target, slot, peptide, protein_n, protein_c)) fixed_at[slot] = id;
                }
            }
            for (variable, 0..) |declaration, id| {
                for (declaration.sites()) |target| {
                    if (matches(target, slot, peptide, protein_n, protein_c)) {
                        try options[slot].append(allocator, id);
                        break;
                    }
                }
            }
        }
        var result: std.ArrayList(Form) = .empty;
        const choice = try allocator.alloc(?usize, slots);
        @memset(choice, null);
        try enumerate(allocator, &result, fixed, variable, limit, peptide, fixed_at, options, choice, 0, 0);
        var kept: usize = 0;
        for (result.items) |form| {
            var counts: [mods.MAX_DECLARATIONS]usize = @splat(0);
            for (form.key) |key| counts[key % 64] += 1;
            const within = for (variable, 0..) |declaration, id| {
                if (declaration.cap) |cap| if (counts[id] > cap) break false;
            } else true;
            if (within) {
                result.items[kept] = form;
                kept += 1;
            }
        }
        result.items.len = kept;
        std.mem.sort(Form, result.items, {}, struct {
            fn less(_: void, a: Form, b: Form) bool {
                return std.mem.order(u32, a.key, b.key) == .lt;
            }
        }.less);
        return result.items;
    }

    fn enumerate(
        allocator: std.mem.Allocator,
        result: *std.ArrayList(Form),
        fixed: []const mods.Declaration,
        variable: []const mods.Declaration,
        limit: usize,
        peptide: []const u8,
        fixed_at: []const ?usize,
        options: []const std.ArrayList(usize),
        choice: []?usize,
        slot: usize,
        used: usize,
    ) !void {
        if (slot == choice.len) {
            var text: std.ArrayList(u8) = .empty;
            var key: std.ArrayList(u32) = .empty;
            var total: i128 = mass.WATER;
            for (peptide) |letter| total += mass.Residues.standard().of(letter);
            for (0..choice.len) |at| {
                const term: ?[]const u8 = if (choice[at]) |id| blk: {
                    total += variable[id].term.delta;
                    try key.append(allocator, @intCast(at * 64 + id));
                    break :blk variable[id].term.text;
                } else if (fixed_at[at]) |id| blk: {
                    total += fixed[id].term.delta;
                    break :blk fixed[id].term.text;
                } else null;
                if (at == 0) {
                    if (term) |t| try text.print(allocator, "[{s}]-", .{t});
                } else if (at == choice.len - 1) {
                    if (term) |t| try text.print(allocator, "-[{s}]", .{t});
                } else {
                    try text.append(allocator, peptide[at - 1]);
                    if (term) |t| try text.print(allocator, "[{s}]", .{t});
                }
            }
            try result.append(allocator, .{ .text = text.items, .mass = total, .key = key.items });
            return;
        }
        try enumerate(allocator, result, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used);
        if (used == limit) return;
        for (options[slot].items) |id| {
            choice[slot] = id;
            try enumerate(allocator, result, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used + 1);
            choice[slot] = null;
        }
    }
};

fn runCommand(allocator: std.mem.Allocator, args: []const []const u8) ![]const u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    var cursor = cli.Args.init(args);
    errdefer output.deinit();
    _ = try digest_command.run(allocator, std.testing.io, &cursor, &output.writer, null);
    return output.toOwnedSlice();
}

const Recorder = struct {
    allocator: std.mem.Allocator,
    base: mass.Mass,
    forms: std.ArrayList(Reference.Form) = .empty,
    placements: std.ArrayList(mods.Placement) = .empty,

    pub fn form(self: *Recorder, placer: *mods.Placer, delta: mass.Delta) !void {
        var text: std.Io.Writer.Allocating = .init(self.allocator);
        try placer.writeForm(&text.writer);
        try self.forms.append(self.allocator, .{ .text = text.written(), .mass = @as(i128, self.base) + delta, .key = &.{} });
        try self.placements.append(self.allocator, placer.placement().*);
    }
};

// --- Tests ---

test "[property] - [placements]: forms, placements, their order, masses, and counts equal a per-slot enumeration" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const pool = [_]struct { mods.Kind, []const u8 }{
        .{ .variable, "[Oxidation]@M" },
        .{ .variable, "[Phospho]@S,T,Y^2" },
        .{ .variable, "[Acetyl]@Protein-N-term,K" },
        .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
        .{ .variable, "[Deamidated]@N,Q^1" },
        .{ .variable, "[Amidated]@C-term" },
        .{ .variable, "[Methyl]@Protein-C-term:K,C-term,E" },
        .{ .variable, "[Formyl]@K,S" },
        .{ .variable, "[Methylthio]@C" },
        .{ .variable, "[Propionyl]@N-term" },
        .{ .fixed, "[Carbamidomethyl]@C" },
        .{ .fixed, "[TMT6plex]@N-term" },
        .{ .fixed, "[Formula:H-1N-1O]@Protein-C-term" },
        .{ .fixed, "[Dimethyl]@C-term:R" },
    };
    var seed: u64 = 0x9e3779b97f4a7c15;
    var trials: usize = 0;
    while (trials < 3000) : (trials += 1) {
        defer _ = arena.reset(.retain_capacity);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        var plan = mods.Plan{};
        var fixed: std.ArrayList(mods.Declaration) = .empty;
        var variable: std.ArrayList(mods.Declaration) = .empty;
        for (pool, 0..) |entry, index| {
            if ((seed >> @intCast(index * 3 % 61)) & 1 == 0) continue;
            plan.add(entry[0], entry[1]) catch continue;
            const declaration = try mods.parseDeclaration(entry[1]);
            switch (entry[0]) {
                .fixed => try fixed.append(allocator, declaration),
                .variable => try variable.append(allocator, declaration),
            }
        }
        try plan.finish(if (plan.hasVariable()) (seed >> 40) % 6 else null, false);
        var ends_fixed = false;
        for (fixed.items) |declaration| {
            for (declaration.sites()) |site| ends_fixed = ends_fixed or site.position != .anywhere;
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
        for (0..protein_len) |start| {
            for (start + 1..protein_len + 1) |end| {
                const span = mods.SpanContext{ .start = start, .end = end, .protein_n = start == 0, .protein_c = end == protein_len };
                const peptide = protein[start..end];
                try placer.select(span);
                var base: mass.Mass = mass.WATER;
                for (peptide) |letter| base += (try plan.residues()).of(letter);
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
                const expected = try Reference.forms(allocator, fixed.items, variable.items, plan.max_variable, peptide, span.protein_n, span.protein_c);
                try std.testing.expectEqual(expected.len, recorder.forms.items.len);
                if (mods.Counter.init(allocator, &plan, 1)) |prefix_sums| {
                    var counter = prefix_sums;
                    try counter.prepare(protein[0..protein_len]);
                    try std.testing.expectEqual(@as(u64, expected.len), (try counter.countSpan(span)).forms);
                    try std.testing.expectEqual(placer.modifiable(), (try counter.countSpan(span)).modifiable);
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

test "[edge] - [placements]: a count past 2^64 fails with counter overflow, one below it is exact, and a longer span is refused" {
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
        const span = mods.SpanContext{ .start = 0, .end = len, .protein_n = true, .protein_c = true };

        var counter = mods.Counter.init(allocator, &plan, 1).?;
        defer counter.deinit();
        try counter.prepare(protein[0..len]);
        if (std.math.cast(u64, expected)) |forms| {
            try std.testing.expectEqual(forms, (try counter.countSpan(span)).forms);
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
    const span = mods.SpanContext{ .start = 0, .end = mods.MAX_PEPTIDE_LEN + 1, .protein_n = true, .protein_c = true };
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

    const pool = [_]struct { mods.Kind, []const u8 }{
        .{ .variable, "[Oxidation]@M" },
        .{ .variable, "[Phospho]@S,T,Y^2" },
        .{ .variable, "[Acetyl]@Protein-N-term" },
        .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
        .{ .variable, "[Deamidated]@N,Q^1" },
        .{ .variable, "[Amidated]@Protein-C-term" },
        .{ .variable, "[Formyl]@K,S" },
        .{ .variable, "[Propionyl]@K" },
        .{ .variable, "[-150]@C-term" },
        .{ .fixed, "[Carbamidomethyl]@C" },
        .{ .fixed, "[TMT6plex]@K,N-term" },
        .{ .fixed, "[Formula:C2H2O]@Protein-N-term:M" },
        .{ .fixed, "[Dimethyl]@N-term:Q,C-term,C-term:R" },
    };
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

        var args: std.ArrayList([]const u8) = .empty;
        try args.appendSlice(allocator, &.{ path, "--digest", "trypsin", "--missed", "2" });
        const initiator = random.boolean();
        if (initiator) try args.append(allocator, "--initiator-met");
        const span_arg_count = args.items.len;
        var fixed: std.ArrayList(mods.Declaration) = .empty;
        var variable: std.ArrayList(mods.Declaration) = .empty;
        var plan = mods.Plan{};
        for (pool) |entry| {
            if (random.uintLessThan(u8, 3) == 0) continue;
            plan.add(entry[0], entry[1]) catch continue;
            try args.appendSlice(allocator, &.{ if (entry[0] == .fixed) "--fixed" else "--variable", entry[1] });
            try (if (entry[0] == .fixed) &fixed else &variable).append(allocator, try mods.parseDeclaration(entry[1]));
        }
        const limit = random.uintLessThan(usize, 6);
        if (variable.items.len > 0) try args.appendSlice(allocator, &.{ "--max-variable", try std.fmt.allocPrint(allocator, "{d}", .{limit}) });
        const effective_limit = if (variable.items.len > 0) limit else 0;
        var window = mass.Window{};
        if (random.boolean()) {
            window.min = random.intRangeAtMost(u64, 0, 1500) * mass.PER_DALTON;
            window.max = window.min + random.intRangeAtMost(u64, 0, 1500) * mass.PER_DALTON;
            try args.appendSlice(allocator, &.{ "--mass", try std.fmt.allocPrint(allocator, "{d}:{d}", .{ window.min / mass.PER_DALTON, window.max.? / mass.PER_DALTON }) });
        }

        const spans_tsv = try runCommand(allocator, args.items[0..span_arg_count]);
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
        var rows = std.mem.splitScalar(u8, rowsOf(spans_tsv), '\n');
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
            const forms = try Reference.forms(allocator, fixed.items, variable.items, effective_limit, peptide, protein_n, end == sequence.len);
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
        try args.appendSlice(allocator, &.{ "--format", "forms" });
        const got = rowsOf(try runCommand(allocator, args.items));
        const header = "record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n";
        if (expected_forms == 0) {
            try std.testing.expectEqualStrings("", got);
        } else {
            try std.testing.expect(std.mem.startsWith(u8, got, header));
            try std.testing.expectEqualStrings(expected.written(), got[header.len..]);
        }

        args.items[args.items.len - 1] = "count";
        const count_line = try runCommand(allocator, args.items);
        if (!plan.onlyResidueFixed()) {
            const occurrences_field = try std.fmt.allocPrint(allocator, "\toccurrences={d}\tskipped=", .{expected_occurrences});
            try std.testing.expect(std.mem.indexOf(u8, count_line, occurrences_field) != null);
            const peptidoforms = try std.fmt.allocPrint(allocator, "\tpeptidoforms={d}\t", .{expected_forms});
            try std.testing.expect(std.mem.indexOf(u8, count_line, peptidoforms) != null);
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
    const declaration = "[+100]@N-term,N-term:Q,C-term,C-term:K";
    const forms = try runCommand(allocator, &.{ path, "--digest", "trypsin", "--fixed", declaration, "--mass", "740:750", "--format", "forms" });
    try std.testing.expectEqualStrings("record\tidentifier\tstart\tend\tmissed\tpeptidoform\tmass\n0\tq\t0\t3\t0\t[+100]-Q[+100]AK[+100]-[+100]\t745.201218979\n", rowsOf(forms));
    const count = try runCommand(allocator, &.{ path, "--digest", "trypsin", "--fixed", declaration, "--mass", "740:750", "--format", "count" });
    try std.testing.expect(std.mem.indexOf(u8, count, "\tpeptidoforms=1\t") != null);
}

test "[integration] - [forms]: a definition file declares the same modifications as the options" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "forms.json",
        .data =
        \\{"schema":"zpx.definition.v2","rule":"trypsin","missed":1,"mass":{"min":200,"max":2000},
        \\ "fixed":["[Carbamidomethyl]@C"],"variable":["[Oxidation]@M","[Acetyl]@Protein-N-term"],"max_variable":2}
        ,
    });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "forms.json", std.testing.allocator);
    defer std.testing.allocator.free(path);
    const from_file = try runCommand(std.testing.allocator, &.{ "tests/data/mods.fa", "--definition", path, "--format", "forms" });
    defer std.testing.allocator.free(from_file);
    const from_options = try runCommand(std.testing.allocator, &.{
        "tests/data/mods.fa", "--digest",            "trypsin",    "--missed",      "1",          "--mass",                  "200:2000",
        "--fixed",            "[Carbamidomethyl]@C", "--variable", "[Oxidation]@M", "--variable", "[Acetyl]@Protein-N-term", "--max-variable",
        "2",                  "--format",            "forms",
    });
    defer std.testing.allocator.free(from_options);
    try std.testing.expectEqualStrings(from_options, from_file);
    try std.testing.expect(from_file.len > 0);
}

test "[failure] - [forms]: a definition file names the field of each invalid modification" {
    const prefix = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",";
    const cases = [_]struct { document: []const u8, field: []const u8, message: []const u8 }{
        .{ .document = prefix ++ "\"fixed\":\"[Carbamidomethyl]@C\"}", .field = "fixed", .message = "expected an array of [TERM]@POSITIONS strings" },
        .{ .document = prefix ++ "\"fixed\":[1]}", .field = "fixed", .message = "expected an array of [TERM]@POSITIONS strings" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidised]@M\"]}", .field = "fixed", .message = "names no Unimod record" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidation]@m\"]}", .field = "fixed", .message = "expected [TERM]@POSITIONS: a Unimod name or accession, a formula, or a signed mass, then residues or termini" },
        .{ .document = prefix ++ "\"fixed\":[\"[Carbamidomethyl]@C\",\"[Acetyl]@C\"]}", .field = "fixed", .message = "two fixed modifications on one position" },
        .{ .document = prefix ++ "\"fixed\":[\"[-200]@M\"]}", .field = "fixed", .message = "leaves a residue weighing zero or less" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\"]}", .field = "max_variable", .message = "required with variable modifications" },
        .{ .document = prefix ++ "\"max_variable\":1}", .field = "max_variable", .message = "requires variable modifications" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\"],\"max_variable\":6}", .field = "max_variable", .message = "expected 0 to 5" },
        .{ .document = prefix ++ "\"fixed\":[\"[Oxidation]@M^1\"]}", .field = "fixed", .message = "a fixed modification takes no cap" },
        .{ .document = prefix ++ "\"variable\":[\"[Phospho]@G\"],\"max_variable\":1,\"strict_sites\":true}", .field = "strict_sites", .message = "a modification is declared outside its Unimod sites" },
        .{ .document = prefix ++ "\"strict_sites\":1}", .field = "strict_sites", .message = "expected true or false" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M\",\"[Oxidation]@M\"],\"max_variable\":1}", .field = "variable", .message = "declared twice" },
        .{ .document = prefix ++ "\"variable\":[\"[Oxidation]@M^1\",\"[Oxidation]@W^1\"],\"max_variable\":2}", .field = "variable", .message = "declared twice" },
        .{ .document = prefix ++ "\"fixed_mods\":{\"C\":57.021464}}", .field = "fixed_mods", .message = "unknown field" },
        .{ .document = "{\"schema\":\"zpx.definition.v1\",\"rule\":\"trypsin\",\"fixed\":[]}", .field = "schema", .message = "zpx.definition.v1 is no longer read; write zpx.definition.v3" },
    };
    for (cases) |case| {
        var detail: definition.Diagnostic = .{};
        try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, case.document, &detail));
        try std.testing.expectEqualStrings(case.field, detail.field().?);
        try std.testing.expectEqualStrings(case.message, detail.message.?);
    }
}

test "[integration] - [forms]: the fixture's peptidoforms and counts equal their reviewed goldens" {
    const forms = try runCommand(std.testing.allocator, &.{
        "tests/data/mods.fa", "--digest",            "trypsin",                 "--missed",      "1",
        "--fixed",            "[Carbamidomethyl]@C", "--variable",              "[Oxidation]@M", "--variable",
        "[Phospho]@S,T,Y",    "--variable",          "[Acetyl]@Protein-N-term", "--variable",    "[Gln->pyro-Glu]@N-term:Q",
        "--max-variable",     "2",                   "--format",                "forms",
    });
    defer std.testing.allocator.free(forms);
    try std.testing.expectEqualStrings(@embedFile("golden/mods/forms.tsv"), rowsOf(forms));
    try std.testing.expect(std.mem.startsWith(u8, forms, "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":null},\"initiator_met\":false,\"ambiguity\":\"skip\",\"mass\":null," ++
        "\"fixed\":[\"[Carbamidomethyl]@C\"],\"variable\":[\"[Oxidation]@M\",\"[Phospho]@S,T,Y\",\"[Acetyl]@Protein-N-term\",\"[Gln->pyro-Glu]@N-term:Q\"],\"max_variable\":2,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t"));
}

fn runMods(allocator: std.mem.Allocator, args: []const []const u8) ![]u8 {
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    var cursor = cli.Args.init(args);
    try mods_command.run(allocator, std.testing.io, &cursor, &output.writer, null);
    return output.toOwnedSlice();
}

test "[integration] - [mods command]: the table, an explanation, and a mass lookup" {
    const allocator = std.testing.allocator;
    const list = try runMods(allocator, &.{"--list"});
    defer allocator.free(list);
    try std.testing.expect(std.mem.startsWith(u8, list, "accession\tname\tdelta\tunimod_delta\tformula\tunimod_sites\n" ++
        "1\tAcetyl\t42.010564683\t42.010565\tH2C2O\tT,Protein-N-term,S,C,N-term,K,Y,H,R\n" ++
        "2\tAmidated\t-0.984015583\t-0.984016\tHNO-1\tC-term,Protein-C-term\n"));
    try std.testing.expectEqual(@as(usize, 1561), std.mem.count(u8, list, "\n"));

    const explained = try runMods(allocator, &.{ "--explain", "[TMTpro]@K,N-term^1" });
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
    const custom = try runMods(allocator, &.{ "--explain", "-18.010565" });
    defer allocator.free(custom);
    try std.testing.expectEqualStrings("term: -18.010565\ndelta: -18.010565000\n", custom);

    const single = try runMods(allocator, &.{ "--mass", "79.966331", "--tolerance", "0.000001" });
    defer allocator.free(single);
    try std.testing.expectEqualStrings("error\tdelta\taccessions\tnames\n-0.000000113\t79.966330887\t21\tPhospho\n", single);
    const pairs = try runMods(allocator, &.{ "--mass", "95.961245506", "--tolerance", "0", "--combinations", "2" });
    defer allocator.free(pairs);
    try std.testing.expect(std.mem.indexOf(u8, pairs, "0.000000000\t95.961245506\t21+35\tPhospho+Oxidation\n") != null);
    const none = try runMods(allocator, &.{ "--mass", "100000" });
    defer allocator.free(none);
    try std.testing.expectEqualStrings("error\tdelta\taccessions\tnames\n", none);
}

test "[failure] - [mods command]: rejects missing, conflicting, and invalid requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingMode },
        .{ .args = &.{ "--list", "--mass", "1" }, .err = error.ConflictingModes },
        .{ .args = &.{ "--list", "--tolerance", "1" }, .err = error.MassOptionsWithoutMass },
        .{ .args = &.{ "--mass", "1e3" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--tolerance", "-1" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--combinations", "3" }, .err = error.InvalidCombinations },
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
        try std.testing.expectError(case.err, mods_command.run(std.testing.allocator, std.testing.io, &cursor, &output.writer, null));
    }
}

test "[fuzz] - [declarations]: any text is a declaration placed as the reference places it, or a named refusal" {
    try fuzz.run(fuzzDeclarations, &.{
        &.{ "[Carbamidomethyl]@C", "[Oxidation]@M", "MCKMCR" },
        &.{ "[Formula:H-1N-1O]@Protein-C-term", "[Phospho]@S,T,Y^2", "STYKSPR" },
        &.{ "[+42.010565]@N-term:G", "[UNIMOD:7]@N,Q^1,C-term", "GNQAQN" },
    });
}

const MAX_FUZZ_PROTEIN = 12;

fn fuzzDeclarations(_: void, smith: *std.testing.Smith) !void {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var plan = mods.Plan{};
    var fixed: std.ArrayList(mods.Declaration) = .empty;
    var variable: std.ArrayList(mods.Declaration) = .empty;
    var texts: [2][fuzz.MAX_PART]u8 = undefined;
    for ([_]mods.Kind{ .fixed, .variable }, &texts) |kind, *buffer| {
        const text = buffer[0..smith.slice(buffer)];
        const declaration = mods.parseDeclaration(text) catch |err| switch (err) {
            error.InvalidModification, error.UnknownModification => continue,
        };
        plan.add(kind, text) catch |err| switch (err) {
            error.InvalidModification, error.UnknownModification => return error.TestUnexpectedResult,
            else => continue,
        };
        try (if (kind == .fixed) &fixed else &variable).append(allocator, declaration);
    }
    plan.finish(if (plan.hasVariable()) 2 else null, false) catch return;

    var letters: [MAX_FUZZ_PROTEIN]u8 = undefined;
    const protein = letters[0..smith.slice(&letters)];
    for (protein) |*letter| letter.* = "ACDEFGHIKLMNPQRSTVWY"[letter.* % 20];
    var placer = mods.Placer.init(allocator, &plan);
    try placer.prepare(protein);
    for (0..protein.len) |start| {
        for (start + 1..protein.len + 1) |end| {
            const span = mods.SpanContext{ .start = start, .end = end, .protein_n = start == 0, .protein_c = end == protein.len };
            try placer.select(span);
            var base: mass.Mass = mass.WATER;
            for (protein[start..end]) |letter| base += (try plan.residues()).of(letter);
            var recorder = Recorder{ .allocator = allocator, .base = base };
            try placer.forEach(&recorder);
            const expected = try Reference.forms(allocator, fixed.items, variable.items, plan.max_variable, protein[start..end], span.protein_n, span.protein_c);
            try std.testing.expectEqual(expected.len, recorder.forms.items.len);
            for (expected, recorder.forms.items) |want, got| {
                try std.testing.expectEqualStrings(want.text, got.text);
                try std.testing.expectEqual(want.mass, got.mass);
            }
        }
    }
}
