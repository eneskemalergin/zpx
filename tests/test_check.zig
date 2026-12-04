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
const command = @import("command");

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
    peptides: ?struct { occurrences: overlap.ByRole },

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
    const rare_letters = "BJOUXZ";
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
            for (sequence) |*byte| byte.* = "AKRPGBXUJOZ"[@intCast(generator.below(11))];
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
        var role_records: [4]u64 = @splat(0);
        var role_residues: [4]u64 = @splat(0);
        var rare_records: [rare_letters.len]u64 = @splat(0);
        var rev_tagged: u64 = 0;
        var reversed_tagged: u64 = 0;
        for (ordered.items) |record| {
            try names.append(scratch, record.identifier);
            try sequences.append(scratch, record.sequence);
            for (record.sequence) |byte| letters[byte - 'A'] += 1;
            role_records[@intFromEnum(record.role)] += 1;
            role_residues[@intFromEnum(record.role)] += record.sequence.len;
            for (rare_letters, &rare_records) |letter, *records_with| records_with.* += @intFromBool(std.mem.indexOfScalar(u8, record.sequence, letter) != null);
            rev_tagged += @intFromBool(std.mem.startsWith(u8, record.identifier, "rev_"));
            reversed_tagged += @intFromBool(std.mem.endsWith(u8, record.identifier, "_REVERSED"));
        }
        try std.testing.expectEqualSlices(u64, &letters, &summary.residues);
        try std.testing.expectEqualSlices(u64, &rare_records, &summary.records_with);
        for (std.enums.values(fasta.Role)) |role| {
            const index = @intFromEnum(role);
            try std.testing.expectEqual(check.RoleCounts{ .records = role_records[index], .residues = role_residues[index] }, summary.roles.get(role));
        }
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

test "[cli] - [check command]: a clean database gives its reviewed golden report" {
    var buffer: [16384]u8 = undefined;
    const clean = try runCheck(&.{ "tests/data/decoy.fa", "--contaminants", "tests/data/decoy-contaminants.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--definition", "tests/data/decoy-overlap.json" }, &buffer);
    try std.testing.expect(clean.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/clean.json"), clean.output);
}

test "[integration] - [check job]: library runs give the reviewed goldens for a clean and a malformed database" {
    var set = try definition.parse(std.testing.allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    var library_buffer: [16384]u8 = undefined;
    const library = try checkJob(&.{
        .{ .path = "tests/data/decoy.fa", .role = .target },
        .{ .path = "tests/data/decoy-contaminants.fa", .role = .contaminant },
        .{ .path = "tests/data/decoy-decoys.fa", .role = .decoy },
    }, &.{}, null, &set, &library_buffer);
    try std.testing.expectEqualStrings(@embedFile("golden/check/clean.json"), library.output);

    var buffer: [16384]u8 = undefined;
    const malformed = try checkJob(&.{.{ .path = "tests/data/check-malformed.fa", .role = .target }}, &.{"good"}, null, null, &buffer);
    try std.testing.expect(!malformed.valid);
    try std.testing.expectEqualStrings(@embedFile("golden/check/malformed.json"), malformed.output);
}

test "[integration] - [check job]: a named pipe holding duplicates gives the report of its file" {
    const io = std.testing.io;
    const text = ">a first\nMKTAYIAK\n>b\nMKTAYIAK\n>a second\nPEPTIDER\n>c\nPEPTIDER\n";
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "dup.fa", .data = text });
    var path: [std.fs.max_path_bytes]u8 = undefined;
    const file_path = path[0..try directory.dir.realPathFile(io, "dup.fa", &path)];
    var file_buffer: [8192]u8 = undefined;
    const from_file = try checkJob(&.{.{ .path = file_path, .role = .target }}, &.{}, null, null, &file_buffer);

    const input = try command.pipe(text);
    defer input.close();
    var pipe_buffer: [8192]u8 = undefined;
    const from_pipe = try checkJob(&.{.{ .path = input.path(), .role = .target }}, &.{}, null, null, &pipe_buffer);
    try std.testing.expect(from_pipe.valid);
    const file_rest = from_file.output[std.mem.indexOf(u8, from_file.output, "\"byte_order_mark\"").?..];
    const pipe_rest = from_pipe.output[std.mem.indexOf(u8, from_pipe.output, "\"byte_order_mark\"").?..];
    try std.testing.expectEqualStrings(file_rest, pipe_rest);
    try std.testing.expect(std.mem.indexOf(u8, pipe_rest, "\"identifiers\": 1,\n    \"sequences\": 2,") != null);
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

test "[integration] - [check job]: the report states the declared decoy tag, counts a bad description byte, and counts decoy peptides" {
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
    try std.testing.expectEqualStrings("rev_", report.get("settings").?.object.get("decoy_tag").?.string);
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

test "[failure] - [check]: refuses an invalid decoy or extra tag, and names it" {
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
}

test "[failure] - [check]: refuses standard input given as two inputs" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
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

test "[edge] - [check]: an extra tag of 64 bytes is accepted, and one of 65 bytes or with a 0x7f byte is refused" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    const one = try streams.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    const longest = "a" ** 64;
    _ = try check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &.{longest}, .scratch = &spill_area }, &discard.writer, &failure);
    const too_long = "a" ** 65;
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &.{too_long}, .scratch = &spill_area }, &discard.writer, &failure));
    try std.testing.expectEqualStrings(too_long, failure.value.?);
    failure = .{};
    try std.testing.expectError(error.InvalidTag, check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &.{"a\x7fb"}, .scratch = &spill_area }, &discard.writer, &failure));
    try std.testing.expectEqualStrings("a\x7fb", failure.value.?);
}

test "[edge] - [check]: a common tag among the extra tags is accepted, also when offered at the full cap" {
    const allocator = std.testing.allocator;
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var names: [16][4]u8 = undefined;
    var tags: [17][]const u8 = undefined;
    for (&names, tags[0..16], 0..) |*name, *tag, index| tag.* = std.fmt.bufPrint(name, "t{d}_", .{index}) catch unreachable;
    tags[16] = "rev_";
    var sixteen = tags[0..16].*;
    sixteen[15] = "rev_";
    const one = try streams.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }});
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    _ = try check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &sixteen, .scratch = &spill_area }, &discard.writer, &failure);
    _ = try check.run(allocator, std.testing.io, .{ .inputs = &one, .extra_tags = &tags, .scratch = &spill_area }, &discard.writer, &failure);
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

test "[property] - [check]: path inputs with records past the 64 KiB second-read buffer count duplicates a naive recount finds" {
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
                for (sequence) |*byte| byte.* = "AKRIL"[@intCast(generator.below(5))];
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

test "[unit] - [check]: reports each common tag once, and no tag for the short _REV and _XXX suffixes" {
    const allocator = std.testing.allocator;
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (decoy.COMMON_TAGS, 0..) |common, index| switch (common.position) {
        .prefix => try text.writer.print(">{s}p{d}\nAK\n", .{ common.text, index }),
        .suffix => try text.writer.print(">p{d}{s}\nAK\n", .{ index, common.text }),
    };
    try text.writer.writeAll(">p_REV\nAK\n>p_XXX\nAK\n");
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "tags.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "tags.fa", allocator);
    defer allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, null, &buffer);
    const report = try std.json.parseFromSlice(ReportParts, allocator, found.output, .{ .ignore_unknown_fields = true });
    defer report.deinit();
    try std.testing.expectEqual(decoy.COMMON_TAGS.len, report.value.decoy_tags.len);
    for (decoy.COMMON_TAGS) |common| try std.testing.expectEqual(@as(u64, 1), report.value.tagged(common.text));
    try std.testing.expectEqual(@as(u64, 0), report.value.tagged("_REV"));
    try std.testing.expectEqual(@as(u64, 0), report.value.tagged("_XXX"));
}

test "[edge] - [check job]: duplicate examples list 20 of each kind, in byte order, named by the first record" {
    const allocator = std.testing.allocator;
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (0..50) |index| {
        try text.writer.print(">p{d:0>2}\nW{c}{c}\n", .{ index / 2, 'A' + @as(u8, @intCast(index / 25)), 'A' + @as(u8, @intCast(index % 25)) });
    }
    for (0..25) |index| {
        const letter: u8 = 'A' + @as(u8, @intCast((index * 7) % 25));
        try text.writer.print(">q{d:0>2}a\nY{c}\n>q{d:0>2}b\nY{c}\n", .{ index, letter, index, letter });
    }
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "dupes.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "dupes.fa", allocator);
    defer allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, null, &buffer);
    const report = try std.json.parseFromSlice(ReportParts, allocator, found.output, .{ .ignore_unknown_fields = true });
    defer report.deinit();
    const duplicates = report.value.duplicates;
    try std.testing.expectEqual(@as(u64, 25), duplicates.identifiers);
    try std.testing.expectEqual(@as(u64, 25), duplicates.sequences);
    try std.testing.expectEqual(@as(usize, 20), duplicates.examples.identifiers.len);
    for (duplicates.examples.identifiers, 0..) |example, index| {
        var name: [3]u8 = undefined;
        try std.testing.expectEqualStrings(std.fmt.bufPrint(&name, "p{d:0>2}", .{index}) catch unreachable, example.identifier);
        try std.testing.expectEqual(@as(u64, 2), example.records);
    }
    try std.testing.expectEqual(@as(usize, 20), duplicates.examples.sequences.len);
    const sequence_order = [_][]const u8{ "q00a", "q18a", "q11a", "q04a", "q22a", "q15a", "q08a", "q01a", "q19a", "q12a", "q05a", "q23a", "q16a", "q09a", "q02a", "q20a", "q13a", "q06a", "q24a", "q17a" };
    for (duplicates.examples.sequences, sequence_order) |example, identifier| {
        try std.testing.expectEqualStrings(identifier, example.identifier);
        try std.testing.expectEqual(@as(u64, 2), example.records);
    }
}

test "[integration] - [check job]: an undeclared decoy tag is reported and moves no peptide to the decoy role" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "undeclared.fa", .data = ">rev_t1\nMKWVTFISLLK\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "undeclared.fa", allocator);
    defer allocator.free(path);
    var set = try definition.parse(allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    var undeclared_buffer: [16384]u8 = undefined;
    const undeclared = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, &set, &undeclared_buffer);
    var declared_buffer: [16384]u8 = undefined;
    const declared = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, "rev_", &set, &declared_buffer);
    const undeclared_report = try std.json.parseFromSlice(ReportParts, allocator, undeclared.output, .{ .ignore_unknown_fields = true });
    defer undeclared_report.deinit();
    const declared_report = try std.json.parseFromSlice(ReportParts, allocator, declared.output, .{ .ignore_unknown_fields = true });
    defer declared_report.deinit();
    try std.testing.expectEqual(@as(u64, 1), undeclared_report.value.tagged("rev_"));
    const undeclared_occurrences = undeclared_report.value.peptides.?.occurrences;
    const declared_occurrences = declared_report.value.peptides.?.occurrences;
    try std.testing.expectEqual(@as(u64, 0), undeclared_occurrences.decoy);
    try std.testing.expect(declared_occurrences.decoy > 0);
    try std.testing.expectEqual(declared_occurrences.decoy, undeclared_occurrences.target);
    try std.testing.expectEqual(@as(u64, 0), declared_occurrences.target);
}

test "[failure] - [check job]: a record holding X under an ambiguity reject adds no peptides" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "plain.fa", .data = ">p1\nMKWVTFISLLK\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "mixed.fa", .data = ">p1\nMKWVTFISLLK\n>p2\nMKWXTFISLLK\n" });
    const plain_path = try directory.dir.realPathFileAlloc(std.testing.io, "plain.fa", allocator);
    defer allocator.free(plain_path);
    const mixed_path = try directory.dir.realPathFileAlloc(std.testing.io, "mixed.fa", allocator);
    defer allocator.free(mixed_path);
    var set = try definition.parse(allocator, "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin-low\",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":3,\"max\":30},\"ambiguity\":\"reject\"}", null);
    defer set.deinit();
    var plain_buffer: [16384]u8 = undefined;
    const plain = try checkJob(&.{.{ .path = plain_path, .role = .target }}, &.{}, null, &set, &plain_buffer);
    var mixed_buffer: [16384]u8 = undefined;
    const mixed = try checkJob(&.{.{ .path = mixed_path, .role = .target }}, &.{}, null, &set, &mixed_buffer);
    try std.testing.expectEqualStrings(peptideSection(plain.output), peptideSection(mixed.output));
}

test "[edge] - [check job]: a CRLF line end is not a residue, so the record counts its two residues" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "crlf.fa", .data = ">a\r\nAC\r\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "crlf.fa", allocator);
    defer allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try checkJob(&.{.{ .path = path, .role = .target }}, &.{}, null, null, &buffer);
    try std.testing.expect(found.valid);
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, found.output, .{});
    defer parsed.deinit();
    const target = parsed.value.object.get("roles").?.object.get("target").?.object;
    try std.testing.expectEqual(@as(i64, 1), target.get("records").?.integer);
    try std.testing.expectEqual(@as(i64, 2), target.get("residues").?.integer);
}

test "[edge] - [check job]: a path, a malformed record's input, and a tag that are not UTF-8 are strings with the diagnostic's escapes" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "bad\xff.fa", .data = ">a b\x01\nAK\n>x\xffP1\nAK\n" });
    const path = try directory.dir.realPathFileAlloc(io, "bad\xff.fa", allocator);
    defer allocator.free(path);
    var buffer: [16384]u8 = undefined;
    const found = try checkJob(&.{.{ .path = path, .role = .target }}, &.{"x\xff"}, null, null, &buffer);
    try std.testing.expect(!found.valid);
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, found.output, .{});
    defer parsed.deinit();
    const report = parsed.value.object;
    const escaped = "bad\\xff.fa";
    const input_path = report.get("inputs").?.array.items[0].object.get("path").?;
    try std.testing.expect(input_path == .string);
    try std.testing.expectEqualStrings(escaped, std.fs.path.basename(input_path.string));
    const malformed = report.get("malformed").?.object.get("first").?.array.items[0].object;
    try std.testing.expectEqualStrings("invalid_description_byte", malformed.get("kind").?.string);
    const malformed_input = malformed.get("input").?;
    try std.testing.expect(malformed_input == .string);
    try std.testing.expectEqualStrings(escaped, std.fs.path.basename(malformed_input.string));
    var tag_found = false;
    for (report.get("decoy_tags").?.array.items) |item| {
        const tag = item.object.get("tag").?;
        if (tag != .string or !std.mem.eql(u8, tag.string, "x\\xff")) continue;
        tag_found = true;
        try std.testing.expectEqual(@as(i64, 1), item.object.get("records").?.integer);
    }
    try std.testing.expect(tag_found);
}

test "[failure] - [check command]: rejects incomplete and repeated requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{ "-", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "a.fa", "--definition", "x", "--definition", "y" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--tag", "a b" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--definition", "tests/data/decoy-overlap.json", "--decoy-tag", "a\tb" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--definition", "x", "--decoy-tag", "rev_", "--decoy-tag", "rev_" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--mass", "1:2" }, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var buffer: [256]u8 = undefined;
        try std.testing.expectError(case.err, runCheck(case.args, &buffer));
    }
}
