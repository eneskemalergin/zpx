//! Tests the check job against naive recounts and reviewed goldens, and one run of `zpx check` against
//! the job's report.

const std = @import("std");

const check = @import("zpx").check;
const check_command = @import("main").check_command;
const cli = @import("main").cli;
const decoy = @import("zpx").decoy;
const definition = @import("zpx").definition;
const digest = @import("zpx").digest;
const Failure = @import("zpx").failure.Failure;
const fasta = @import("zpx").fasta;
const streams = @import("zpx").streams;
const overlap = @import("zpx").overlap;
const rules = @import("zpx").rules;
const spill = @import("zpx").spill;

const Record = struct { identifier: []const u8, sequence: []const u8, role: fasta.Role };

fn naiveCount(items: []const []const u8, item: []const u8) usize {
    var count: usize = 0;
    for (items) |other| count += @intFromBool(std.mem.eql(u8, other, item));
    return count;
}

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

const ReportParts = struct {
    duplicates: struct { identifiers: u64, sequences: u64, examples: struct { identifiers: []const overlap.Example, sequences: []const overlap.Example } },
    decoy_tags: []const struct { tag: []const u8, position: []const u8, records: u64 },

    fn tagged(self: ReportParts, tag: []const u8) u64 {
        for (self.decoy_tags) |found| {
            if (std.mem.eql(u8, found.tag, tag)) return found.records;
        }
        return 0;
    }
};

const Checked = struct {
    summary: check.Summary,
    report: std.json.Parsed(ReportParts),
};

fn checkRecords(allocator: std.mem.Allocator, directory: std.Io.Dir, set: *const definition.Definition, records: []const Record) !Checked {
    const io = std.testing.io;
    var paths: [4][std.fs.max_path_bytes]u8 = undefined;
    var job_inputs: streams.Inputs = .{};
    for (std.enums.values(fasta.Role), &paths) |role, *path| {
        var text: std.ArrayList(u8) = .empty;
        defer text.deinit(allocator);
        for (records) |record| {
            if (record.role == role) try text.print(allocator, ">{s}\n{s}\n", .{ record.identifier, record.sequence });
        }
        try directory.writeFile(io, .{ .sub_path = @tagName(role), .data = text.items });
        const len = try directory.realPathFile(io, @tagName(role), path);
        try job_inputs.add(.{ .path = path[0..len], .role = role });
    }
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var report: std.Io.Writer.Allocating = .init(allocator);
    defer report.deinit();
    var failure: Failure = .{};
    const summary = try check.run(allocator, io, .{ .inputs = &job_inputs, .decoy_tag = "rev_", .definition = set, .scratch = &scratch }, &report.writer, &failure);
    return .{ .summary = summary, .report = try std.json.parseFromSlice(ReportParts, allocator, report.written(), .{ .ignore_unknown_fields = true, .allocate = .alloc_always }) };
}

fn byRole(counts: overlap.ByRole) [4]u64 {
    return .{ counts.target, counts.contaminant, counts.entrapment, counts.decoy };
}

// --- Tests ---

test "[property] - [check]: every count equals a naive recount of the records" {
    const allocator = std.testing.allocator;
    var generator = decoy.Generator.init(5);
    const profile = try rules.resolve("trypsin-low");
    const set = try definition.init(.{ .rule = profile, .missed = 1, .length = .{ .min = 2, .max = 10 } }, null);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    for (0..40) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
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
            const role: fasta.Role = @enumFromInt(generator.below(4));
            try records.append(scratch, .{ .identifier = identifier, .sequence = sequence, .role = role });
        }
        const checked = try checkRecords(allocator, directory.dir, &set, records.items);
        defer checked.report.deinit();
        const summary = checked.summary;
        const report = checked.report.value;

        var ordered: std.ArrayList(Record) = .empty;
        for (std.enums.values(fasta.Role)) |role| {
            for (records.items) |record| {
                if (record.role == role) try ordered.append(scratch, record);
            }
        }
        var names: std.ArrayList([]const u8) = .empty;
        var sequences: std.ArrayList([]const u8) = .empty;
        var letters: [26]u64 = @splat(0);
        var with_x: u64 = 0;
        var rev_tagged: u64 = 0;
        var reversed_tagged: u64 = 0;
        for (ordered.items) |record| {
            try names.append(scratch, record.identifier);
            try sequences.append(scratch, record.sequence);
            for (record.sequence) |byte| letters[byte - 'A'] += 1;
            with_x += @intFromBool(std.mem.indexOfScalar(u8, record.sequence, 'X') != null);
            rev_tagged += @intFromBool(std.mem.startsWith(u8, record.identifier, "rev_"));
            reversed_tagged += @intFromBool(std.mem.endsWith(u8, record.identifier, "_REVERSED"));
        }
        try std.testing.expectEqualSlices(u64, &letters, &summary.residues);
        try std.testing.expectEqual(with_x, summary.records_with[std.mem.indexOfScalar(u8, check.RARE_LETTERS, 'X').?]);
        try std.testing.expectEqual(rev_tagged, report.tagged("rev_"));
        try std.testing.expectEqual(reversed_tagged, report.tagged("_REVERSED"));
        try std.testing.expectEqual(naiveDuplicates(names.items), summary.duplicates.identifiers);
        try std.testing.expectEqual(naiveDuplicates(sequences.items), summary.duplicates.sequences);
        for (report.duplicates.examples.identifiers) |example| try std.testing.expectEqual(naiveCount(names.items, example.identifier), example.records);
        for (report.duplicates.examples.sequences) |example| {
            const record = for (ordered.items) |item| {
                if (std.mem.eql(u8, item.identifier, example.identifier)) break item;
            } else unreachable;
            try std.testing.expectEqual(naiveCount(sequences.items, record.sequence), example.records);
        }

        var spans = digest.Spans.init(allocator, &set, .all);
        defer spans.deinit();
        for (0..4) |group| {
            var occurrences: u64 = 0;
            var peptides: std.ArrayList([]const u8) = .empty;
            var owners: std.ArrayList(usize) = .empty;
            for (ordered.items, 0..) |record, owner| {
                const declared = std.mem.startsWith(u8, record.identifier, "rev_");
                const record_group: usize = if (declared or record.role == .decoy) 3 else @intFromEnum(record.role);
                if (record_group != group) continue;
                try spans.prepare(record.sequence);
                var cursor = spans.cursor();
                while (cursor.next()) |window| {
                    occurrences += 1;
                    try peptides.append(scratch, record.sequence[window.start..window.end]);
                    try owners.append(scratch, owner);
                }
            }
            var distinct: u64 = 0;
            var shared: u64 = 0;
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
            const found = summary.peptides.?;
            try std.testing.expectEqual(occurrences, byRole(found.occurrences)[group]);
            try std.testing.expectEqual(shared, byRole(found.shared)[group]);
            try std.testing.expectEqual(distinct, byRole(found.distinct)[group]);
            try std.testing.expectEqual(distinct - shared, byRole(found.unique)[group]);
        }
    }
}

test "[property] - [check]: record order leaves every count unchanged" {
    const allocator = std.testing.allocator;
    var generator = decoy.Generator.init(11);
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-low"), .missed = 1, .length = .{ .min = 2, .max = 10 } }, null);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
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
        const before = try checkRecords(allocator, directory.dir, &set, records);
        defer before.report.deinit();
        var index = records.len;
        while (index > 1) {
            index -= 1;
            std.mem.swap(Record, &records[index], &records[@intCast(generator.below(index + 1))]);
        }
        const after = try checkRecords(allocator, directory.dir, &set, records);
        defer after.report.deinit();
        try std.testing.expectEqual(before.summary, after.summary);
        try std.testing.expectEqualDeep(before.report.value.decoy_tags, after.report.value.decoy_tags);
        try std.testing.expectEqual(before.report.value.duplicates.examples.identifiers.len, after.report.value.duplicates.examples.identifiers.len);
        try std.testing.expectEqual(before.report.value.duplicates.examples.sequences.len, after.report.value.duplicates.examples.sequences.len);
    }
}

fn runCheck(args: []const []const u8, buffer: []u8) !struct { valid: bool, output: []const u8 } {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var failure: Failure = .{};
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    const valid = try check_command.run(std.testing.allocator, std.testing.io, &cursor, parent, &writer, &failure);
    return .{ .valid = valid, .output = writer.buffered() };
}

fn checkJob(inputs: []const streams.Input, extra_tags: []const []const u8, decoy_tag: ?[]const u8, set: ?*const definition.Definition, buffer: []u8) !struct { valid: bool, output: []const u8 } {
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const job_inputs = try streams.Inputs.init(inputs);
    var writer = std.Io.Writer.fixed(buffer);
    var failure: Failure = .{};
    const summary = try check.run(std.testing.allocator, std.testing.io, .{ .inputs = &job_inputs, .extra_tags = extra_tags, .decoy_tag = decoy_tag, .definition = set, .scratch = &scratch }, &writer, &failure);
    return .{ .valid = summary.valid(), .output = writer.buffered() };
}

test "[integration] - [check command]: clean and malformed databases match their reviewed goldens" {
    var buffer: [16384]u8 = undefined;
    const clean = try runCheck(&.{ "tests/data/decoy.fa", "--contaminants", "tests/data/decoy-contaminants.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--definition", "tests/data/decoy-overlap.json" }, &buffer);
    try std.testing.expect(clean.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/clean.json"), clean.output);

    var set = try definition.parse(std.testing.allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    var library_buffer: [16384]u8 = undefined;
    const library = try checkJob(&.{
        .{ .path = "tests/data/decoy.fa", .role = .target },
        .{ .path = "tests/data/decoy-contaminants.fa", .role = .contaminant },
        .{ .path = "tests/data/decoy-decoys.fa", .role = .decoy },
    }, &.{}, null, &set, &library_buffer);
    try std.testing.expectEqualStrings(clean.output, library.output);

    const malformed = try checkJob(&.{.{ .path = "tests/data/check-malformed.fa", .role = .target }}, &.{"good"}, null, null, &buffer);
    try std.testing.expect(!malformed.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/malformed.json"), malformed.output);
}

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
    var failure: Failure = .{};

    var written: std.Io.Writer.Allocating = .init(allocator);
    defer written.deinit();
    var decoy_report: std.Io.Writer.Allocating = .init(allocator);
    defer decoy_report.deinit();
    const job_inputs = try streams.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
    _ = try decoy.run(allocator, io, .{ .inputs = &job_inputs, .settings = .{}, .overlap = &set, .scratch = &scratch }, .{ .data = &written.writer, .report = &decoy_report.writer }, &failure);
    try directory.dir.writeFile(io, .{ .sub_path = "database.fa", .data = written.written() });
    const path = try directory.dir.realPathFileAlloc(io, "database.fa", allocator);
    defer allocator.free(path);

    var check_report: std.Io.Writer.Allocating = .init(allocator);
    defer check_report.deinit();
    const checked = try streams.Inputs.init(&.{.{ .path = path, .role = .target }});
    _ = try check.run(allocator, io, .{ .inputs = &checked, .decoy_tag = "rev_", .definition = &set, .scratch = &scratch }, &check_report.writer, &failure);
    try std.testing.expectEqualStrings(peptideSection(decoy_report.written()), peptideSection(check_report.written()));
}

test "[integration] - [check job]: the report names the declared tag, each input's byte-order mark, and bad description bytes" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "marked.fa", .data = "\xEF\xBB\xBF>a one\x01two\nACDKAAK\n>rev_b\nKAADKCA\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "marked.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);
    var buffer: [16384]u8 = undefined;
    var set = try definition.parse(std.testing.allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    const found = try checkJob(&.{ .{ .path = path, .role = .target }, .{ .path = "tests/data/decoy.fa", .role = .target } }, &.{}, "rev_", &set, &buffer);
    try std.testing.expect(!found.valid);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const report = parsed.value.object;
    try std.testing.expectEqualStrings("zpx.check-report.v4", report.get("schema").?.string);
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
    try std.testing.expect(report.get("peptides").?.object.get("distinct").?.object.get("decoy").?.integer > 0);
}

test "[integration] - [check job]: a definition's fixed modifications move peptides into its mass window" {
    var buffer: [16384]u8 = undefined;
    var set = try definition.parse(std.testing.allocator, @embedFile("data/check-fixed.json"), null);
    defer set.deinit();
    const found = try checkJob(&.{.{ .path = "tests/data/check-fixed.fa", .role = .target }}, &.{}, null, &set, &buffer);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const occurrences = parsed.value.object.get("peptides").?.object.get("occurrences").?;
    try std.testing.expectEqual(@as(i64, 1), occurrences.object.get("target").?.integer);
}

test "[unit] - [check]: notes each input that starts with a byte-order mark, and reads it as without one" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var paths: [2][std.fs.max_path_bytes]u8 = undefined;
    var job_inputs: streams.Inputs = .{};
    for ([_][]const u8{ "\xEF\xBB\xBF>a\nACDK\n", ">b\nRR\n" }, [_][]const u8{ "marked.fa", "plain.fa" }, &paths) |text, name, *path| {
        try directory.dir.writeFile(io, .{ .sub_path = name, .data = text });
        try job_inputs.add(.{ .path = path[0..try directory.dir.realPathFile(io, name, path)], .role = .target });
    }
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var report: std.Io.Writer.Allocating = .init(allocator);
    defer report.deinit();
    var failure: Failure = .{};
    const summary = try check.run(allocator, io, .{ .inputs = &job_inputs, .scratch = &scratch }, &report.writer, &failure);
    try std.testing.expect(summary.valid());
    try std.testing.expectEqual(check.RoleCounts{ .records = 2, .residues = 6 }, summary.roles.get(.target));
    const Listed = struct { inputs: []const struct { byte_order_mark: bool, records: u64, residues: u64 } };
    const parsed = try std.json.parseFromSlice(Listed, allocator, report.written(), .{ .ignore_unknown_fields = true });
    defer parsed.deinit();
    const listed = parsed.value.inputs;
    try std.testing.expect(listed[0].byte_order_mark and !listed[1].byte_order_mark);
    try std.testing.expectEqual(@as(u64, 1), listed[0].records);
    try std.testing.expectEqual(@as(u64, 4), listed[0].residues);
}

test "[failure] - [check]: refuses an invalid tag, naming it, and standard input twice" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const one = try streams.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, .{ .inputs = &one, .decoy_tag = "", .scratch = &spill_area }, &writer, &failure));
    try std.testing.expectEqualStrings("", failure.value.?);
    failure = .{};
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &.{ "rev_", "a b" }, .scratch = &spill_area }, &writer, &failure));
    try std.testing.expectEqualStrings("a b", failure.value.?);
    failure = .{};
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &.{""}, .scratch = &spill_area }, &writer, &failure));
    try std.testing.expectEqualStrings("", failure.value.?);
    const stdin = streams.Input{ .path = "-", .role = .target };
    const twice = try streams.Inputs.init(&.{ stdin, stdin });
    try std.testing.expectError(error.RepeatedStandardInput, check.run(allocator, std.testing.io, .{ .inputs = &twice, .scratch = &spill_area }, &writer, &failure));
}

test "[failure] - [check]: a scratch parent that cannot be opened is named with the system's cause" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (0..2200) |index| try text.writer.print(">P{d}\n{s}\n", .{ index, "ACDEFGHIKL" ** 100 });
    try directory.dir.writeFile(io, .{ .sub_path = "repeated.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(io, "repeated.fa", allocator);
    defer allocator.free(path);
    const job_inputs = try streams.Inputs.init(&.{.{ .path = path, .role = .target }});
    var scratch = spill.Scratch.init(allocator, io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    try std.testing.expectError(error.ScratchFailed, check.run(allocator, io, .{ .inputs = &job_inputs, .scratch = &scratch }, &discard.writer, &failure));
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", failure.path.?);
    try std.testing.expectEqual(error.FileNotFound, failure.cause.?);
}

test "[edge] - [check]: a repeated extra tag is accepted at the cap, and a 17th distinct tag is refused" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var names: [17][4]u8 = undefined;
    var tags: [17][]const u8 = undefined;
    for (&names, &tags, 0..) |*name, *tag, index| tag.* = std.fmt.bufPrint(name, "t{d}_", .{index}) catch unreachable;
    const one = try streams.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};

    var at_cap = tags;
    at_cap[16] = tags[5];
    _ = try check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &at_cap, .scratch = &spill_area }, &discard.writer, &failure);
    try std.testing.expectError(error.TooManyTags, check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &tags, .scratch = &spill_area }, &discard.writer, &failure));
}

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

test "[edge] - [check job]: what nothing was counted for is null, and a real zero stays zero" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "empty.fa", .data = "" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "empty.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);
    var set = try definition.parse(std.testing.allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();

    var buffer: [16384]u8 = undefined;
    const alone = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, &set, &buffer);
    const empty = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, alone.output, .{});
    defer empty.deinit();
    const input = empty.value.object.get("inputs").?.array.items[0].object;
    try std.testing.expect(input.get("shortest").? == .null and input.get("longest").? == .null);
    const none = empty.value.object.get("peptides").?.object;
    try std.testing.expect(none.get("distinct_ratio").? == .null and none.get("length_distance").? == .null);

    var entrapped_buffer: [16384]u8 = undefined;
    const entrapped = try checkJob(&.{ .{ .path = path, .role = .target }, .{ .path = "tests/data/decoy.fa", .role = .entrapment } }, &.{}, null, &set, &entrapped_buffer);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, entrapped.output, .{});
    defer parsed.deinit();
    const peptides = parsed.value.object.get("peptides").?.object;
    try std.testing.expectEqual(@as(f64, 0), peptides.get("distinct_ratio").?.float);
    try std.testing.expect(peptides.get("length_distance").? == .null);
    try std.testing.expectEqual(@as(i64, 0), peptides.get("entrapment_known_il").?.integer);
    try std.testing.expect(peptides.get("entrapment_ratio").? == .null);
}

test "[edge] - [check job]: an identifier that is not UTF-8 is a string with the diagnostic's escapes" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "bytes.fa", .data = ">a\"b\\c\xff\nAK\n>a\"b\\c\xff\nAK\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "bytes.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, null, &buffer);
    const parsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, found.output, .{});
    defer parsed.deinit();
    const examples = parsed.value.object.get("duplicates").?.object.get("examples").?.object;
    for ([_][]const u8{ "identifiers", "sequences" }) |kind| {
        const example = examples.get(kind).?.array.items[0].object;
        try std.testing.expectEqualStrings("a\"b\\\\c\\xff", example.get("identifier").?.string);
        try std.testing.expectEqual(@as(i64, 2), example.get("records").?.integer);
    }
}

test "[integration] - [check job]: two target inputs give what their concatenation gives, each listed in the report" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    var split_buffer: [16384]u8 = undefined;
    var whole_buffer: [16384]u8 = undefined;
    var set = try definition.parse(allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    const split = try checkJob(&.{ .{ .path = paths[0], .role = .target }, .{ .path = paths[1], .role = .target } }, &.{}, null, &set, &split_buffer);
    const whole = try checkJob(&.{.{ .path = paths[2], .role = .target }}, &.{}, null, &set, &whole_buffer);
    try std.testing.expect(split.valid and whole.valid);
    try std.testing.expectEqual(@as(usize, 2), std.mem.count(u8, split.output, "\"role\": \"target\""));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, whole.output, "\"role\": \"target\""));
    const split_roles = std.mem.indexOf(u8, split.output, "\"roles\"").?;
    const whole_roles = std.mem.indexOf(u8, whole.output, "\"roles\"").?;
    try std.testing.expectEqualStrings(whole.output[whole_roles..], split.output[split_roles..]);
}

test "[property] - [check]: two reads of path inputs count the duplicates a naive recount finds" {
    const allocator = std.testing.allocator;
    var generator = decoy.Generator.init(11);
    for (0..12) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
        var directory = std.testing.tmpDir(.{});
        defer directory.cleanup();
        const files: usize = @intCast(1 + generator.below(3));
        var names: std.ArrayList([]const u8) = .empty;
        var sequences: std.ArrayList([]const u8) = .empty;
        var inputs: std.ArrayList(streams.Input) = .empty;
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
            try inputs.append(scratch, .{ .path = try directory.dir.realPathFileAlloc(std.testing.io, file_name, scratch), .role = .target });
        }
        const buffer = try scratch.alloc(u8, 1 << 16);
        const result = try checkJob(inputs.items, &.{}, null, null, buffer);
        const report = try std.json.parseFromSlice(ReportParts, scratch, result.output, .{ .ignore_unknown_fields = true });
        try std.testing.expectEqual(@as(u64, naiveDuplicates(names.items)), report.value.duplicates.identifiers);
        try std.testing.expectEqual(@as(u64, naiveDuplicates(sequences.items)), report.value.duplicates.sequences);
    }
}
