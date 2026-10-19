//! Tests the check job against naive recounts, and the command against reviewed goldens.

const std = @import("std");

const check = @import("check");
const check_command = @import("check_command");
const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const digest = @import("digest");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const fuzz = @import("fuzz");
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
    const set: digest.SpanSet = .{ .profile = profile, .missed = 1, .min_len = 2, .max_len = 10 };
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
        var analysis = try overlap.Analysis.init(allocator, set, .standard(), &spill_area, .{ .records = true });
        defer analysis.deinit();
        var checker = try check.Checker.init(allocator, &.{}, &analysis, &spill_area);
        defer checker.deinit();
        // Duplicates go through one-record runs and merge rounds.
        for ([_]*spill.Sorter{ &checker.duplicates.names, &checker.duplicates.sequences }) |sorter| {
            sorter.capacity = 1;
            sorter.merge_width = 2;
        }
        var input_counts: [4]check.InputCounts = undefined;
        for (std.enums.values(inputs.Role), 0..) |role, index| {
            var text: std.ArrayList(u8) = .empty;
            for (records.items) |record| {
                if (record.role != role) continue;
                try text.print(scratch, ">{s}\n{s}\n", .{ record.identifier, record.sequence });
            }
            var source = std.Io.Reader.fixed(text.items);
            var reader = fasta.Reader.init(allocator, &source, "test");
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
        try std.testing.expectEqual(with_x, checker.records_with[std.mem.indexOfScalar(u8, check.rare_letters, 'X').?]);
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

        // Peptides per group, by the job's own grouping: tagged records and decoy inputs are decoys.
        var spans = try digest.Spans.init(allocator, set, .all);
        defer spans.deinit();
        for (0..4) |group| {
            var occurrences: usize = 0;
            var peptides: std.ArrayList([]const u8) = .empty;
            var owners: std.ArrayList(usize) = .empty;
            for (ordered.items, 0..) |record, owner| {
                const tagged = std.mem.startsWith(u8, record.identifier, "rev_") or std.mem.startsWith(u8, record.identifier, "DECOY_") or
                    std.mem.endsWith(u8, record.identifier, "_REVERSED");
                const record_group: usize = if (tagged or record.role == .decoy) 3 else @intFromEnum(record.role);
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
            try std.testing.expectEqual(occurrences, report.records.occurrences.values[group]);
            try std.testing.expectEqual(shared, report.records.shared.values[group]);
            const found = report.overlap.?.peptides;
            try std.testing.expectEqual(distinct, ([4]usize{ found.targets, found.contaminants, found.entrapment, found.decoys })[group]);
        }
    }
}

/// Every count `check` reports for `records`, read role by role in the order given.
const Summary = struct {
    residues: [26]u64,
    records_with: [check.rare_letters.len]u64,
    tag_records: [check.max_tags]usize,
    duplicate_identifiers: usize,
    duplicate_sequences: usize,
    identifier_examples: usize,
    sequence_examples: usize,
    occurrences: [4]usize,
    shared: [4]usize,
    peptides: [4]usize,
    shared_exact: usize,
    shared_il: usize,
    unique_ratio: f64,
    length_distance: f64,
    mass_distance: f64,
};

fn summarize(allocator: std.mem.Allocator, set: digest.SpanSet, records: []const Record) !Summary {
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var analysis = try overlap.Analysis.init(allocator, set, .standard(), &spill_area, .{ .records = true });
    defer analysis.deinit();
    var checker = try check.Checker.init(allocator, &.{}, &analysis, &spill_area);
    defer checker.deinit();
    var input_counts: [4]check.InputCounts = undefined;
    for (std.enums.values(inputs.Role), 0..) |role, index| {
        var text: std.ArrayList(u8) = .empty;
        defer text.deinit(allocator);
        for (records) |record| {
            if (record.role == role) try text.print(allocator, ">{s}\n{s}\n", .{ record.identifier, record.sequence });
        }
        var source = std.Io.Reader.fixed(text.items);
        var reader = fasta.Reader.init(allocator, &source, "test");
        defer reader.deinit();
        input_counts[index] = .{ .path = "test", .role = role };
        try checker.readInput(&reader, &input_counts[index]);
    }
    var report = try checker.finish(&input_counts);
    defer report.deinit(allocator);
    const found = report.overlap.?;
    return .{
        .residues = checker.residues,
        .records_with = checker.records_with,
        .tag_records = checker.tag_records,
        .duplicate_identifiers = report.duplicates.identifiers,
        .duplicate_sequences = report.duplicates.sequences,
        .identifier_examples = report.duplicates.identifier_examples.len,
        .sequence_examples = report.duplicates.sequence_examples.len,
        .occurrences = report.records.occurrences.values,
        .shared = report.records.shared.values,
        .peptides = .{ found.peptides.targets, found.peptides.contaminants, found.peptides.entrapment, found.peptides.decoys },
        .shared_exact = found.shared_exact,
        .shared_il = found.shared_il,
        .unique_ratio = found.unique_ratio.value,
        .length_distance = found.length_distance.value,
        .mass_distance = found.mass_distance.value,
    };
}

test "[property] - [check]: record order leaves every count unchanged" {
    const allocator = std.testing.allocator;
    var generator = random.Generator.init(11);
    const set: digest.SpanSet = .{ .profile = try rules.resolve("trypsin-low"), .missed = 1, .min_len = 2, .max_len = 10 };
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
        const before = try summarize(allocator, set, records);
        // Fisher-Yates over the records: every role's records move among themselves and the others.
        var index = records.len;
        while (index > 1) {
            index -= 1;
            std.mem.swap(Record, &records[index], &records[@intCast(generator.below(index + 1))]);
        }
        try std.testing.expectEqual(before, try summarize(allocator, set, records));
    }
}

fn runCheck(args: []const []const u8, buffer: []u8) !struct { valid: bool, output: []const u8 } {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var diagnostic: command.Diagnostic = .{};
    const valid = try check_command.run(std.testing.allocator, std.testing.io, &cursor, &writer, &diagnostic);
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

test "[integration] - [check command]: a definition's fixed modifications move peptides into its mass window" {
    // ACK weighs 320.15 Da, and 377.17 Da with carbamidomethyl on C; the window starts at 350.
    var buffer: [16384]u8 = undefined;
    const found = try runCheck(&.{ "tests/data/check-fixed.fa", "--definition", "tests/data/check-fixed.json" }, &buffer);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const occurrences = parsed.value.object.get("peptides").?.object.get("occurrences").?;
    try std.testing.expectEqual(@as(i64, 1), occurrences.object.get("targets").?.integer);
}

test "[failure] - [check]: refuses an invalid extra tag, standard input twice, and an analysis without records" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: inputs.Failure = .{};
    const input = inputs.Input{ .path = "tests/data/decoy.fa", .role = .target };
    // An empty prefix would make every record a tagged one.
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{input})), &.{""}, null, &spill_area, &writer, &failure));
    const stdin = inputs.Input{ .path = "-", .role = .target };
    try std.testing.expectError(error.RepeatedStandardInput, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{ stdin, stdin })), &.{}, null, &spill_area, &writer, &failure));
    var analysis = try overlap.Analysis.init(allocator, .{ .profile = try rules.resolve("trypsin") }, .standard(), &spill_area, .{});
    defer analysis.deinit();
    try std.testing.expectError(error.AnalysisWithoutRecords, check.run(allocator, std.testing.io, &(try inputs.Inputs.init(&.{input})), &.{}, &analysis, &spill_area, &writer, &failure));
}

test "[failure] - [check command]: rejects incomplete and repeated requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingInput },
        .{ .args = &.{ "a.fa", "b.fa" }, .err = error.UnexpectedArgument },
        .{ .args = &.{ "-", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "a.fa", "--definition", "x", "--definition", "y" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--tag", "a b" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--mass", "1:2" }, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var buffer: [256]u8 = undefined;
        try std.testing.expectError(case.err, runCheck(case.args, &buffer));
    }
}

test "[fuzz] - [protein reader]: any bytes read alike through short reads, and lenient reading keeps what strict reading returns" {
    try fuzz.run(fuzzReader, &.{
        &.{">p1 desc\nACDK\nmk\n\n>p2\r\nRR\r\n"},
        &.{"AC\n>\n>x\x01 y\nA1C\n>z\n  W*W  \n"},
        &.{" \t\n>only"},
        &.{@embedFile("data/check-malformed.fa")},
    });
}

fn fuzzReader(_: void, smith: *std.testing.Smith) !void {
    const allocator = std.testing.allocator;
    var input: [fuzz.max_part]u8 = undefined;
    const bytes = input[0..smith.slice(&input)];

    var whole = std.Io.Reader.fixed(bytes);
    var strict = try readEverything(allocator, &whole, null);
    defer strict.records.deinit(allocator);

    // Where reads end changes neither the records nor where reading fails.
    var buffer: [64]u8 = undefined;
    var pieces = std.testing.Reader.init(&buffer, &.{.{ .buffer = bytes }});
    var short = try readEverything(allocator, &pieces.interface, null);
    defer short.records.deinit(allocator);
    try std.testing.expectEqualStrings(strict.records.items, short.records.items);
    try std.testing.expectEqual(strict.failure, short.failure);
    try std.testing.expectEqual(strict.line, short.line);
    try std.testing.expectEqual(strict.column, short.column);

    // Lenient reading never fails: it returns what strict reading returned, and more only past
    // a logged fault.
    var log: fasta.IssueLog = .{};
    var again = std.Io.Reader.fixed(bytes);
    var lenient = try readEverything(allocator, &again, &log);
    defer lenient.records.deinit(allocator);
    try std.testing.expectEqual(null, lenient.failure);
    try std.testing.expect(std.mem.startsWith(u8, lenient.records.items, strict.records.items));
    if (strict.failure == null) {
        try std.testing.expectEqualStrings(strict.records.items, lenient.records.items);
        try std.testing.expectEqual(0, log.total());
    } else {
        try std.testing.expect(log.total() > 0);
    }
}

/// Every record of one input, each as its identifier and sequence with their lengths, then the
/// error that ended reading, if any, and where.
const ReadOutcome = struct {
    records: std.ArrayList(u8) = .empty,
    failure: ?anyerror = null,
    line: usize = 0,
    column: usize = 0,
};

fn readEverything(allocator: std.mem.Allocator, source: *std.Io.Reader, log: ?*fasta.IssueLog) !ReadOutcome {
    var reader = fasta.Reader.init(allocator, source, "fuzz");
    defer reader.deinit();
    reader.issues = log;
    var outcome: ReadOutcome = .{};
    errdefer outcome.records.deinit(allocator);
    while (true) {
        const record = reader.next() catch |err| switch (err) {
            error.SequenceBeforeHeader, error.EmptyIdentifier, error.InvalidIdentifierByte, error.InvalidSequenceByte => {
                outcome.failure = err;
                outcome.line = reader.line_number;
                outcome.column = reader.failure_column;
                return outcome;
            },
            else => return err,
        } orelse return outcome;
        for (record.sequence) |byte| try std.testing.expect(byte >= 'A' and byte <= 'Z');
        try outcome.records.print(allocator, "{d}:{s}{d}:{s}", .{ record.identifier.len, record.identifier, record.sequence.len, record.sequence });
    }
}
