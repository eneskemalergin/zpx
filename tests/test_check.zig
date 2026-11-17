//! Tests the check job against naive recounts, and the command against reviewed goldens.

const std = @import("std");

const check = @import("check");
const check_command = @import("check_command");
const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const definition = @import("definition");
const digest = @import("digest");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const random = @import("random");
const rules = @import("rules");
const spill = @import("spill");

const Record = struct { identifier: []const u8, sequence: []const u8, role: inputs.Role };

fn naiveCount(items: []const []const u8, item: []const u8) usize {
    var count: usize = 0;
    for (items) |other| count += @intFromBool(std.mem.eql(u8, other, item));
    return count;
}

/// Distinct items minus duplicates: the number equal to an earlier one.
fn naiveDuplicates(items: []const []const u8) usize {
    var duplicates: usize = 0;
    for (items, 0..) |item, index| {
        for (items[0..index]) |earlier| {
            if (std.mem.eql(u8, earlier, item)) {
                duplicates += 1;
                break;
            }
        }
    }
    return duplicates;
}

test "[property] - [check]: every count equals a naive recount of the records" {
    const allocator = std.testing.allocator;
    var generator = random.Generator.init(5);
    const profile = try rules.resolve("trypsin-low");
    const set = try definition.init(.{ .rule = profile, .missed = 1, .length = .{ .min = 2, .max = 10 } }, null);
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
        // Records over few letters and few names, so duplicates, tags, and shared peptides occur.
        var records: std.ArrayList(Record) = .empty;
        const count: usize = @intCast(1 + generator.below(25));
        for (0..count) |_| {
            const len: usize = @intCast(generator.below(30));
            const sequence = try scratch.alloc(u8, len);
            for (sequence) |*byte| byte.* = "AKRPGBXU"[@intCast(generator.below(8))];
            const identifier = try std.fmt.allocPrint(scratch, "{s}p{d}{s}", .{
                ([_][]const u8{ "", "", "rev_", "DECOY_" })[@intCast(generator.below(4))],
                generator.below(8),
                ([_][]const u8{ "", "", "_REVERSED" })[@intCast(generator.below(3))],
            });
            const role: inputs.Role = @enumFromInt(generator.below(4));
            try records.append(scratch, .{ .identifier = identifier, .sequence = sequence, .role = role });
        }
        var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer spill_area.deinit();
        var analysis = overlap.Analysis.init(allocator, &set, &spill_area, .{});
        defer analysis.deinit();
        var checker = try check.Checker.init(allocator, &.{}, "rev_", &analysis, &spill_area);
        defer checker.deinit();
        var input_counts: [4]check.InputCounts = undefined;
        for (std.enums.values(inputs.Role), 0..) |role, index| {
            var text: std.ArrayList(u8) = .empty;
            for (records.items) |record| {
                if (record.role != role) continue;
                try text.print(scratch, ">{s}\n{s}\n", .{ record.identifier, record.sequence });
            }
            var source = std.Io.Reader.fixed(text.items);
            var reader = fasta.Reader.init(allocator, &source, @intCast(index), .{ .lenient = &checker.issues });
            defer reader.deinit();
            input_counts[index] = .{ .path = "test", .role = role };
            try checker.readInput(&reader, &input_counts[index]);
        }
        var report = try checker.finish(&input_counts);
        defer report.deinit(allocator);

        // Records are read role by role, so recount in that order.
        var ordered: std.ArrayList(Record) = .empty;
        for (std.enums.values(inputs.Role)) |role| {
            for (records.items) |record| {
                if (record.role == role) try ordered.append(scratch, record);
            }
        }
        var names: std.ArrayList([]const u8) = .empty;
        var sequences: std.ArrayList([]const u8) = .empty;
        var letters: [26]u64 = @splat(0);
        var with_x: usize = 0;
        var rev_tagged: usize = 0;
        var reversed_tagged: usize = 0;
        for (ordered.items) |record| {
            try names.append(scratch, record.identifier);
            try sequences.append(scratch, record.sequence);
            for (record.sequence) |byte| letters[byte - 'A'] += 1;
            with_x += @intFromBool(std.mem.indexOfScalar(u8, record.sequence, 'X') != null);
            rev_tagged += @intFromBool(std.mem.startsWith(u8, record.identifier, "rev_"));
            reversed_tagged += @intFromBool(std.mem.endsWith(u8, record.identifier, "_REVERSED"));
        }
        try std.testing.expectEqualSlices(u64, &letters, &checker.residues);
        try std.testing.expectEqual(with_x, checker.records_with[std.mem.indexOfScalar(u8, check.RARE_LETTERS, 'X').?]);
        try std.testing.expectEqual(rev_tagged, checker.tag_records[0]);
        try std.testing.expectEqual(reversed_tagged, checker.tag_records[8]);
        try std.testing.expectEqual(naiveDuplicates(names.items), report.duplicates.identifiers);
        try std.testing.expectEqual(naiveDuplicates(sequences.items), report.duplicates.sequences);
        for (report.duplicates.identifier_examples) |example| try std.testing.expectEqual(naiveCount(names.items, example.identifier), example.records);
        for (report.duplicates.sequence_examples) |example| {
            // The label is an identifier of a record holding the duplicated sequence.
            const record = for (ordered.items) |item| {
                if (std.mem.eql(u8, item.identifier, example.identifier)) break item;
            } else unreachable;
            try std.testing.expectEqual(naiveCount(sequences.items, record.sequence), example.records);
        }

        // Peptides per group: decoy inputs and records carrying the declared tag, `rev_`, are on the
        // decoy side; the other tags found (`DECOY_`, `_REVERSED`) move nothing.
        var spans = digest.Spans.init(allocator, &set, .all);
        defer spans.deinit();
        for (0..4) |group| {
            var occurrences: usize = 0;
            var peptides: std.ArrayList([]const u8) = .empty;
            var owners: std.ArrayList(usize) = .empty;
            for (ordered.items, 0..) |record, owner| {
                const declared = std.mem.startsWith(u8, record.identifier, "rev_");
                const record_group: usize = if (declared or record.role == .decoy) 3 else @intFromEnum(record.role);
                if (record_group != group) continue;
                try spans.prepare(record.sequence);
                var cursor = try spans.cursor();
                while (cursor.next()) |window| {
                    occurrences += 1;
                    try peptides.append(scratch, record.sequence[window.start..window.end]);
                    try owners.append(scratch, owner);
                }
            }
            var distinct: usize = 0;
            var shared: usize = 0;
            for (peptides.items, 0..) |peptide, index| {
                if (naiveCount(peptides.items[0..index], peptide) > 0) continue;
                distinct += 1;
                for (peptides.items, owners.items) |other, owner| {
                    if (std.mem.eql(u8, other, peptide) and owner != owners.items[index]) {
                        shared += 1;
                        break;
                    }
                }
            }
            const found = report.peptides.?;
            try std.testing.expectEqual(occurrences, byRole(found.occurrences)[group]);
            try std.testing.expectEqual(shared, byRole(found.shared)[group]);
            try std.testing.expectEqual(distinct, byRole(found.distinct)[group]);
            try std.testing.expectEqual(distinct - shared, byRole(found.unique)[group]);
        }
    }
}

/// Every count `check` reports for `records`, read role by role in the order given.
const Summary = struct {
    residues: [26]u64,
    records_with: [check.RARE_LETTERS.len]u64,
    tag_records: [check.MAX_TAGS]usize,
    duplicate_identifiers: usize,
    duplicate_sequences: usize,
    identifier_examples: usize,
    sequence_examples: usize,
    peptides: overlap.Peptides,
};

fn byRole(counts: overlap.ByRole) [4]usize {
    return .{ counts.target, counts.contaminant, counts.entrapment, counts.decoy };
}

fn summarize(allocator: std.mem.Allocator, set: *const definition.Definition, records: []const Record) !Summary {
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var analysis = overlap.Analysis.init(allocator, set, &spill_area, .{});
    defer analysis.deinit();
    var checker = try check.Checker.init(allocator, &.{}, "rev_", &analysis, &spill_area);
    defer checker.deinit();
    var input_counts: [4]check.InputCounts = undefined;
    for (std.enums.values(inputs.Role), 0..) |role, index| {
        var text: std.ArrayList(u8) = .empty;
        defer text.deinit(allocator);
        for (records) |record| {
            if (record.role == role) try text.print(allocator, ">{s}\n{s}\n", .{ record.identifier, record.sequence });
        }
        var source = std.Io.Reader.fixed(text.items);
        var reader = fasta.Reader.init(allocator, &source, @intCast(index), .{ .lenient = &checker.issues });
        defer reader.deinit();
        input_counts[index] = .{ .path = "test", .role = role };
        try checker.readInput(&reader, &input_counts[index]);
    }
    var report = try checker.finish(&input_counts);
    defer report.deinit(allocator);
    return .{
        .residues = checker.residues,
        .records_with = checker.records_with,
        .tag_records = checker.tag_records,
        .duplicate_identifiers = report.duplicates.identifiers,
        .duplicate_sequences = report.duplicates.sequences,
        .identifier_examples = report.duplicates.identifier_examples.len,
        .sequence_examples = report.duplicates.sequence_examples.len,
        .peptides = report.peptides.?,
    };
}

test "[property] - [check]: record order leaves every count unchanged" {
    const allocator = std.testing.allocator;
    var generator = random.Generator.init(11);
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-low"), .missed = 1, .length = .{ .min = 2, .max = 10 } }, null);
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
        const count: usize = @intCast(1 + generator.below(25));
        const records = try scratch.alloc(Record, count);
        for (records) |*record| {
            const sequence = try scratch.alloc(u8, @intCast(generator.below(30)));
            for (sequence) |*byte| byte.* = "AKRPGILBX"[@intCast(generator.below(9))];
            const identifier = try std.fmt.allocPrint(scratch, "{s}p{d}", .{ ([_][]const u8{ "", "", "rev_" })[@intCast(generator.below(3))], generator.below(8) });
            record.* = .{ .identifier = identifier, .sequence = sequence, .role = @enumFromInt(generator.below(4)) };
        }
        const before = try summarize(allocator, &set, records);
        // Fisher-Yates over the records: every role's records move among themselves and the others.
        var index = records.len;
        while (index > 1) {
            index -= 1;
            std.mem.swap(Record, &records[index], &records[@intCast(generator.below(index + 1))]);
        }
        try std.testing.expectEqual(before, try summarize(allocator, &set, records));
    }
}

fn runCheck(args: []const []const u8, buffer: []u8) !struct { valid: bool, output: []const u8 } {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var diagnostic: command.Diagnostic = .{};
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    const valid = try check_command.run(std.testing.allocator, std.testing.io, &cursor, parent, &writer, &diagnostic);
    return .{ .valid = valid, .output = writer.buffered() };
}

test "[integration] - [check command]: clean and malformed databases match their reviewed goldens" {
    var buffer: [16384]u8 = undefined;
    const clean = try runCheck(&.{ "tests/data/decoy.fa", "--contaminants", "tests/data/decoy-contaminants.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--definition", "tests/data/decoy-overlap.json" }, &buffer);
    try std.testing.expect(clean.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/clean.json"), clean.output);

    const malformed = try runCheck(&.{ "tests/data/check-malformed.fa", "--tag", "good" }, &buffer);
    try std.testing.expect(!malformed.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/malformed.json"), malformed.output);
}

/// The report's top-level `peptides` section, from its key to its closing brace.
fn peptideSection(report: []const u8) []const u8 {
    const start = std.mem.indexOf(u8, report, "\n  \"peptides\": {").?;
    const end = std.mem.indexOfPos(u8, report, start, "\n  }").?;
    return report[start .. end + 4];
}

test "[integration] - [check]: a decoy database gives the peptide section of its decoy report, byte for byte" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-low"), .missed = 1, .length = .{ .min = 3, .max = 30 } }, null);
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var failure: inputs.Failure = .{};

    var written: std.Io.Writer.Allocating = .init(allocator);
    defer written.deinit();
    var decoy_report: std.Io.Writer.Allocating = .init(allocator);
    defer decoy_report.deinit();
    {
        var analysis = overlap.Analysis.init(allocator, &set, &scratch, .{ .duplicates = true });
        defer analysis.deinit();
        const job_inputs = try inputs.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
        const result = try decoy.run(allocator, io, .{ .options = .{}, .inputs = &job_inputs, .analysis = &analysis, .scratch = &scratch }, &written.writer, &failure);
        try decoy.writeReport(&decoy_report.writer, job_inputs.items(), .{}, .interleaved, null, null, result);
    }
    try directory.dir.writeFile(io, .{ .sub_path = "database.fa", .data = written.written() });
    const path = try directory.dir.realPathFileAlloc(io, "database.fa", allocator);
    defer allocator.free(path);

    var check_report: std.Io.Writer.Allocating = .init(allocator);
    defer check_report.deinit();
    var analysis = overlap.Analysis.init(allocator, &set, &scratch, .{});
    defer analysis.deinit();
    _ = try check.run(allocator, io, &(try inputs.Inputs.init(&.{.{ .path = path, .role = .target }})), &.{}, "rev_", &analysis, &scratch, &check_report.writer, &failure);
    try std.testing.expectEqualStrings(peptideSection(decoy_report.written()), peptideSection(check_report.written()));
}

test "[integration] - [check command]: the report names the declared tag, each input's byte-order mark, and bad description bytes" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "marked.fa", .data = "\xEF\xBB\xBF>a one\x01two\nACDKAAK\n>rev_b\nKAADKCA\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "marked.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try runCheck(&.{ path, "tests/data/decoy.fa", "--definition", "tests/data/decoy-overlap.json", "--decoy-tag", "rev_" }, &buffer);
    try std.testing.expect(!found.valid);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const report = parsed.value.object;
    try std.testing.expectEqualStrings("zpx.check-report.v4", report.get("schema").?.string);
    // The definition the peptides are counted under, every field written out.
    const stated = report.get("definition").?.object;
    try std.testing.expectEqualStrings("zpx.definition.v3", stated.get("schema").?.string);
    try std.testing.expectEqualStrings("trypsin-low", stated.get("rule").?.string);
    try std.testing.expectEqual(@as(i64, 1), stated.get("missed").?.integer);
    try std.testing.expectEqual(@as(i64, 30), stated.get("length").?.object.get("max").?.integer);
    try std.testing.expect(stated.get("mass").? == .null and stated.get("decoys").? == .null and stated.get("identity").? == .null);
    try std.testing.expectEqual(@as(usize, 14), stated.count());
    try std.testing.expectEqualStrings("rev_", report.get("settings").?.object.get("decoy_tag").?.string);
    const listed = report.get("inputs").?.array.items;
    try std.testing.expect(listed[0].object.get("byte_order_mark").?.bool);
    try std.testing.expect(!listed[1].object.get("byte_order_mark").?.bool);
    try std.testing.expectEqual(@as(i64, 1), report.get("malformed").?.object.get("count").?.object.get("invalid_description_byte").?.integer);
    // The declared tag moves rev_b to the decoy side.
    try std.testing.expect(report.get("peptides").?.object.get("distinct").?.object.get("decoy").?.integer > 0);
}

test "[integration] - [check command]: a definition's fixed modifications move peptides into its mass window" {
    // ACK weighs 320.15 Da, and 377.17 Da with carbamidomethyl on C; the window starts at 350.
    var buffer: [16384]u8 = undefined;
    const found = try runCheck(&.{ "tests/data/check-fixed.fa", "--definition", "tests/data/check-fixed.json" }, &buffer);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const occurrences = parsed.value.object.get("peptides").?.object.get("occurrences").?;
    try std.testing.expectEqual(@as(i64, 1), occurrences.object.get("target").?.integer);
}

test "[unit] - [check]: notes each input that starts with a byte-order mark, and reads it as without one" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var checker = try check.Checker.init(allocator, &.{}, null, null, &spill_area);
    defer checker.deinit();
    var input_counts: [2]check.InputCounts = undefined;
    for ([_][]const u8{ "\xEF\xBB\xBF>a\nACDK\n", ">b\nRR\n" }, 0..) |text, index| {
        var source = std.Io.Reader.fixed(text);
        var reader = fasta.Reader.init(allocator, &source, @intCast(index), .{ .lenient = &checker.issues });
        defer reader.deinit();
        input_counts[index] = .{ .path = "test", .role = .target };
        try checker.readInput(&reader, &input_counts[index]);
    }
    try std.testing.expect(input_counts[0].byte_order_mark);
    try std.testing.expect(!input_counts[1].byte_order_mark);
    try std.testing.expectEqual(@as(usize, 1), input_counts[0].records);
    try std.testing.expectEqual(@as(usize, 4), input_counts[0].residues);
    try std.testing.expectEqual(@as(usize, 0), checker.issues.total());
}

test "[failure] - [check]: refuses an invalid extra tag and standard input twice" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: inputs.Failure = .{};
    const input = inputs.Input{ .path = "tests/data/decoy.fa", .role = .target };
    // An empty prefix would make every record a tagged one, extra or declared.
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{input})), &.{}, "", null, &spill_area, &writer, &failure));
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{input})), &.{""}, null, null, &spill_area, &writer, &failure));
    const stdin = inputs.Input{ .path = "-", .role = .target };
    try std.testing.expectError(error.RepeatedStandardInput, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{ stdin, stdin })), &.{}, null, null, &spill_area, &writer, &failure));
}

test "[failure] - [check command]: rejects incomplete and repeated requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingInput },
        .{ .args = &.{ "-", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "a.fa", "--definition", "x", "--definition", "y" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--tag", "a b" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--decoy-tag", "rev_" }, .err = error.DecoyTagWithoutDefinition },
        .{ .args = &.{ "a.fa", "--definition", "x", "--decoy-tag", "a\tb" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--definition", "x", "--decoy-tag", "rev_", "--decoy-tag", "rev_" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--mass", "1:2" }, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var buffer: [256]u8 = undefined;
        try std.testing.expectError(case.err, runCheck(case.args, &buffer));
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

test "[integration] - [check command]: two target inputs give what their concatenation gives, each listed in the report" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    var split_buffer: [16384]u8 = undefined;
    var whole_buffer: [16384]u8 = undefined;
    const split = try runCheck(&.{ paths[0], paths[1], "--definition", "tests/data/decoy-overlap.json" }, &split_buffer);
    const whole = try runCheck(&.{ paths[2], "--definition", "tests/data/decoy-overlap.json" }, &whole_buffer);
    try std.testing.expect(split.valid and whole.valid);
    try std.testing.expectEqual(@as(usize, 2), std.mem.count(u8, split.output, "\"role\": \"target\""));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, whole.output, "\"role\": \"target\""));
    const split_roles = std.mem.indexOf(u8, split.output, "\"roles\"").?;
    const whole_roles = std.mem.indexOf(u8, whole.output, "\"roles\"").?;
    try std.testing.expectEqualStrings(whole.output[whole_roles..], split.output[split_roles..]);
}

/// The `duplicates` counts of a check report.
fn duplicateCounts(report: []const u8) !struct { identifiers: u64, sequences: u64 } {
    const Parsed = struct { duplicates: struct { identifiers: u64, sequences: u64 } };
    const parsed = try std.json.parseFromSlice(Parsed, std.testing.allocator, report, .{ .ignore_unknown_fields = true });
    defer parsed.deinit();
    return .{ .identifiers = parsed.value.duplicates.identifiers, .sequences = parsed.value.duplicates.sequences };
}

test "[property] - [check]: two reads of path inputs count the duplicates a naive recount finds" {
    const allocator = std.testing.allocator;
    var generator = random.Generator.init(11);
    for (0..12) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
        var directory = std.testing.tmpDir(.{});
        defer directory.cleanup();
        // Records over few letters and names repeat; a padding record between some of them puts
        // the next candidate past the second read's buffer, so it seeks as well as parses on.
        const files: usize = @intCast(1 + generator.below(3));
        var names: std.ArrayList([]const u8) = .empty;
        var sequences: std.ArrayList([]const u8) = .empty;
        var args: std.ArrayList([]const u8) = .empty;
        var padding: usize = 0;
        for (0..files) |file| {
            var text: std.ArrayList(u8) = .empty;
            for (0..@as(usize, @intCast(1 + generator.below(40)))) |_| {
                if (generator.below(6) == 0) {
                    const filler = try scratch.alloc(u8, 70_000 + padding);
                    @memset(filler, 'W');
                    const name = try std.fmt.allocPrint(scratch, "pad{d}", .{padding});
                    padding += 1;
                    try text.print(scratch, ">{s}\n{s}\n", .{ name, filler });
                    try names.append(scratch, name);
                    try sequences.append(scratch, filler);
                }
                const len: usize = @intCast(1 + generator.below(6));
                const sequence = try scratch.alloc(u8, len);
                for (sequence) |*byte| byte.* = "AKR"[@intCast(generator.below(3))];
                const name = try std.fmt.allocPrint(scratch, "p{d}", .{generator.below(30)});
                try text.print(scratch, ">{s} description\n{s}\n", .{ name, sequence });
                try names.append(scratch, name);
                try sequences.append(scratch, sequence);
            }
            const file_name = try std.fmt.allocPrint(scratch, "part{d}.fa", .{file});
            try directory.dir.writeFile(std.testing.io, .{ .sub_path = file_name, .data = text.items });
            try args.append(scratch, try directory.dir.realPathFileAlloc(std.testing.io, file_name, scratch));
        }
        const buffer = try scratch.alloc(u8, 1 << 16);
        const result = try runCheck(args.items, buffer);
        const counts = try duplicateCounts(result.output);
        try std.testing.expectEqual(@as(u64, naiveDuplicates(names.items)), counts.identifiers);
        try std.testing.expectEqual(@as(u64, naiveDuplicates(sequences.items)), counts.sequences);
    }
}

test "[failure] - [check]: an input changed between the two reads fails the check" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "db.fa", .data = ">a\nMKRA\n>b\nMKRA\n>c\nGGGG\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "db.fa", allocator);
    defer allocator.free(path);
    var job_inputs: inputs.Inputs = .{};
    try job_inputs.add(.{ .path = path, .role = .target });

    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var checker = try check.Checker.init(allocator, &.{}, null, null, &spill_area);
    defer checker.deinit();
    checker.hashed = check.Hashed.init(allocator, &spill_area);
    var failure: inputs.Failure = .{};
    {
        var opened = try inputs.open(allocator, std.testing.io, &job_inputs, 0, .{ .lenient = &checker.issues }, &failure);
        defer opened.deinit();
        var counts: check.InputCounts = .{ .path = path, .role = .target };
        try checker.readInput(&opened.reader, &counts);
    }
    // Same lengths and offsets, a different duplicated sequence.
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "db.fa", .data = ">a\nMKRA\n>b\nMKRW\n>c\nGGGG\n" });
    var candidates = spill.PairSorter.init(allocator, &spill_area);
    defer candidates.deinit();
    try checker.hashed.?.collect(&candidates);
    try std.testing.expectError(error.InputChangedDuringCheck, check.confirmCandidates(allocator, std.testing.io, &job_inputs, &checker, &candidates, null, &failure));
}

test "[property] - [check]: standard input's copy reads twice like a path, counting the duplicates a naive recount finds" {
    const allocator = std.testing.allocator;
    var generator = random.Generator.init(23);
    for (0..10) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch_memory = arena.allocator();
        var names: std.ArrayList([]const u8) = .empty;
        var sequences: std.ArrayList([]const u8) = .empty;
        var text: std.ArrayList(u8) = .empty;
        for (0..@as(usize, @intCast(1 + generator.below(60)))) |index| {
            if (generator.below(8) == 0) {
                const filler = try scratch_memory.alloc(u8, 70_000 + index);
                @memset(filler, 'W');
                const name = try std.fmt.allocPrint(scratch_memory, "pad{d}", .{index});
                try text.print(scratch_memory, ">{s}\n{s}\n", .{ name, filler });
                try names.append(scratch_memory, name);
                try sequences.append(scratch_memory, filler);
            }
            const sequence = try scratch_memory.alloc(u8, @intCast(1 + generator.below(5)));
            for (sequence) |*byte| byte.* = "AKR"[@intCast(generator.below(3))];
            const name = try std.fmt.allocPrint(scratch_memory, "p{d}", .{generator.below(20)});
            try text.print(scratch_memory, ">{s}\n{s}\n", .{ name, sequence });
            try names.append(scratch_memory, name);
            try sequences.append(scratch_memory, sequence);
        }
        var job_inputs: inputs.Inputs = .{};
        try job_inputs.add(.{ .path = "-", .role = .target });
        var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer spill_area.deinit();
        var copy = try spill.Log.init(allocator, &spill_area, 4096);
        defer copy.deinit();
        var source = std.Io.Reader.fixed(text.items);
        try check.copyInput(&source, &copy);

        var checker = try check.Checker.init(allocator, &.{}, null, null, &spill_area);
        defer checker.deinit();
        checker.hashed = check.Hashed.init(allocator, &spill_area);
        var buffer: [4096]u8 = undefined;
        {
            var log_reader = try copy.reader(&buffer);
            defer log_reader.deinit();
            var reader = fasta.Reader.init(allocator, log_reader.interface(), 0, .{ .lenient = &checker.issues });
            defer reader.deinit();
            var counts: check.InputCounts = .{ .path = "-", .role = .target };
            try checker.readInput(&reader, &counts);
        }
        var candidates = spill.PairSorter.init(allocator, &spill_area);
        defer candidates.deinit();
        try checker.hashed.?.collect(&candidates);
        var failure: inputs.Failure = .{};
        try check.confirmCandidates(allocator, std.testing.io, &job_inputs, &checker, &candidates, &copy, &failure);
        var report = try checker.finish(&.{.{ .path = "-", .role = .target }});
        defer report.deinit(allocator);
        try std.testing.expectEqual(@as(u64, naiveDuplicates(names.items)), report.duplicates.identifiers);
        try std.testing.expectEqual(@as(u64, naiveDuplicates(sequences.items)), report.duplicates.sequences);
    }
}

test "[failure] - [command]: a scratch directory's path in a diagnostic outlives the scratch" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    var diagnostic: command.Diagnostic = .{};
    var made: [std.fs.max_path_bytes]u8 = undefined;
    var made_len: usize = 0;
    {
        var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = spill.Sorter.init(std.testing.allocator, &scratch);
        defer sorter.deinit();
        sorter.capacity = 1;
        try sorter.add(&.{"a"}, &.{});
        try sorter.add(&.{"b"}, &.{});
        @memcpy(made[0..scratch.path.len], scratch.path);
        made_len = scratch.path.len;
        command.describeScratch(&scratch, &diagnostic);
    }
    try std.testing.expect(std.mem.startsWith(u8, made[0..made_len], parent));
    try std.testing.expectEqualStrings(made[0..made_len], diagnostic.source.?);
}
