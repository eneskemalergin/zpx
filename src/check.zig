//! The check job: reads every input to the end, leniently, and reports what a database holds and
//! what is wrong with it, as one JSON report.
//!
//! The first read counts records, residues, and the residue census, logs malformed records, finds
//! decoy tags, and keeps a 64-bit hash of each identifier and sequence with where it was read.
//! Records whose hashes repeat are candidates only: a second read compares their bytes, so a
//! duplicate is always an exact one, and an input whose bytes differ between the two reads fails
//! as `InputChangedDuringCheck`. The second read starts at each candidate's byte offset and knows
//! no record numbers, so a failure there names the input and its position, not a record.
//! Standard input and any named pipe are copied to scratch first, and both reads take the copy.
//! Given a set definition, the peptides of each role are counted too (`overlap`), the records
//! starting with the declared decoy tag on the decoy side. `run` writes the report and returns
//! its counts as a `Summary`, whose `valid` says whether no record is malformed.

const std = @import("std");

const decoy = @import("decoy.zig");
const fasta = @import("fasta.zig");
const streams = @import("streams.zig");
const overlap = @import("overlap.zig");
const spill = @import("spill.zig");

const Definition = @import("definition.zig").Definition;
const Failure = @import("failure.zig").Failure;
const ReportText = @import("failure.zig").ReportText;

const Tag = decoy.Tag;

pub const MAX_EXTRA_TAGS = 16;
const MAX_TAGS = COMMON_TAGS.len + MAX_EXTRA_TAGS;

comptime {
    std.debug.assert(MAX_TAGS <= 64);
}

pub const RARE_LETTERS = "BJOUXZ";

pub const Request = struct {
    inputs: *const streams.Inputs,
    extra_tags: []const []const u8 = &.{},
    decoy_tag: ?[]const u8 = null,
    definition: ?*const Definition = null,
    scratch: *spill.Scratch,
};

pub const RoleCounts = struct { records: u64 = 0, residues: u64 = 0 };

pub const Summary = struct {
    roles: std.enums.EnumArray(fasta.Role, RoleCounts) = .initFill(.{}),
    residues: [26]u64 = @splat(0),
    records_with: [RARE_LETTERS.len]u64 = @splat(0),
    issues: u64 = 0,
    duplicates: overlap.DuplicateCounts = .{},
    peptides: ?overlap.Peptides = null,

    pub fn valid(self: *const Summary) bool {
        return self.issues == 0;
    }
};

const InputCounts = struct {
    path: []const u8,
    role: fasta.Role,
    byte_order_mark: bool = false,
    records: u64 = 0,
    residues: u64 = 0,
    empty_records: u64 = 0,
    shortest: ?usize = null,
    longest: ?usize = null,

    pub fn jsonStringify(self: InputCounts, jw: anytype) !void {
        try jw.beginObject();
        inline for (@typeInfo(InputCounts).@"struct".fields) |field| {
            try jw.objectField(field.name);
            const value = @field(self, field.name);
            if (comptime std.mem.eql(u8, field.name, "path")) try jw.write(ReportText{ .bytes = value }) else try jw.write(value);
        }
        try jw.endObject();
    }
};

const Checker = struct {
    allocator: std.mem.Allocator,
    issues: fasta.IssueLog = .{},
    tags: [MAX_TAGS]Tag = undefined,
    tag_count: usize = 0,
    tag_records: [MAX_TAGS]u64 = @splat(0),
    starting: [256]u64 = @splat(0),
    ending: [256]u64 = @splat(0),
    summary: Summary = .{},
    duplicates: overlap.Duplicates,
    hashed: Hashed,
    analysis: ?*overlap.Analysis,
    decoy_tag: ?[]const u8,

    fn init(allocator: std.mem.Allocator, extra_tags: []const []const u8, decoy_tag: ?[]const u8, analysis: ?*overlap.Analysis, scratch: *spill.Scratch) error{TooManyTags}!Checker {
        var checker = Checker{ .allocator = allocator, .duplicates = .init(allocator, scratch), .hashed = .init(allocator, scratch), .analysis = analysis, .decoy_tag = decoy_tag };
        for (COMMON_TAGS) |tag| checker.addTag(tag);
        for (extra_tags) |tag| {
            if (checker.tag_count == MAX_TAGS and !checker.holds(.{ .text = tag })) return error.TooManyTags;
            checker.addTag(.{ .text = tag });
        }
        return checker;
    }

    fn holds(self: *const Checker, tag: Tag) bool {
        for (self.tags[0..self.tag_count]) |existing| {
            if (existing.position == tag.position and std.mem.eql(u8, existing.text, tag.text)) return true;
        }
        return false;
    }

    fn addTag(self: *Checker, tag: Tag) void {
        if (self.holds(tag)) return;
        const bit = @as(u64, 1) << @intCast(self.tag_count);
        switch (tag.position) {
            .prefix => self.starting[tag.text[0]] |= bit,
            .suffix => self.ending[tag.text[tag.text.len - 1]] |= bit,
        }
        self.tags[self.tag_count] = tag;
        self.tag_count += 1;
    }

    fn deinit(self: *Checker) void {
        self.duplicates.deinit();
        self.hashed.deinit();
    }

    fn readInput(self: *Checker, reader: *fasta.Reader, counts: *InputCounts) !void {
        const counted = counts.role;
        while (try reader.next()) |record| {
            const sequence = record.sequence;
            counts.records += 1;
            counts.residues += sequence.len;
            counts.empty_records += @intFromBool(sequence.len == 0);
            counts.shortest = @min(counts.shortest orelse sequence.len, sequence.len);
            counts.longest = @max(counts.longest orelse 0, sequence.len);
            const role_counts = self.summary.roles.getPtr(counted);
            role_counts.records += 1;
            role_counts.residues += sequence.len;

            if (sequence.len > std.math.maxInt(u32)) {
                self.countWideLetters(sequence);
            } else {
                const letters = census(sequence);
                for (&self.summary.residues, letters) |*total, count| total.* += count;
                for (RARE_LETTERS, &self.summary.records_with) |letter, *records| records.* += @intFromBool(letters[letter - 'A'] > 0);
            }

            const identifier = record.identifier;
            if (identifier.len > 0) {
                var candidates = self.starting[identifier[0]] | self.ending[identifier[identifier.len - 1]];
                while (candidates != 0) : (candidates &= candidates - 1) {
                    const index = @ctz(candidates);
                    self.tag_records[index] += @intFromBool(self.tags[index].matches(identifier));
                }
            }

            try self.hashed.add(record, sequence);
            if (self.analysis) |analysis| {
                const role: fasta.Role = if (fasta.movedByTag(self.decoy_tag, record.identifier)) .decoy else counts.role;
                try analysis.add(role, "", record.identifier, sequence);
            }
        }
        counts.byte_order_mark = reader.byteOrderMark();
    }

    noinline fn countWideLetters(self: *Checker, sequence: []const u8) void {
        const letters = censusWide(sequence);
        for (&self.summary.residues, letters) |*total, count| total.* += count;
        for (RARE_LETTERS, &self.summary.records_with) |letter, *records| records.* += @intFromBool(letters[letter - 'A'] > 0);
    }

    fn finish(self: *Checker, input_counts: []const InputCounts) !Report {
        var report = Report{ .checker = self, .inputs = input_counts, .duplicates = try self.duplicates.finish(MAX_EXAMPLES) };
        errdefer report.deinit(self.allocator);
        self.summary.issues = self.issues.total();
        self.summary.duplicates = .{ .identifiers = report.duplicates.identifiers, .sequences = report.duplicates.sequences };
        if (self.analysis) |analysis| self.summary.peptides = try analysis.finish();
        return report;
    }
};

fn census(sequence: []const u8) [26]u32 {
    var tables: [4][26]u32 = @splat(@splat(0));
    var at: usize = 0;
    while (at + 4 <= sequence.len) : (at += 4) {
        tables[0][sequence[at] - 'A'] += 1;
        tables[1][sequence[at + 1] - 'A'] += 1;
        tables[2][sequence[at + 2] - 'A'] += 1;
        tables[3][sequence[at + 3] - 'A'] += 1;
    }
    for (sequence[at..]) |byte| tables[0][byte - 'A'] += 1;
    var letters: [26]u32 = undefined;
    for (&letters, tables[0], tables[1], tables[2], tables[3]) |*total, a, b, c, d| total.* = a + b + c + d;
    return letters;
}

fn censusWide(sequence: []const u8) [26]u64 {
    var letters: [26]u64 = @splat(0);
    for (sequence) |byte| letters[byte - 'A'] += 1;
    return letters;
}

const Hashed = struct {
    pairs: spill.PairSorter,

    const EXACT_BUFFER_BYTES = 2 << 20;

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Hashed {
        return .{ .pairs = .init(allocator, scratch) };
    }

    fn deinit(self: *Hashed) void {
        self.pairs.deinit();
    }

    fn add(self: *Hashed, record: fasta.Record, sequence: []const u8) (spill.Error || error{OffsetTooLarge})!void {
        const location = try locationOf(record.input, record.offset);
        try self.pairs.add(.{ .key = key(overlap.Duplicates.KIND_IDENTIFIER, record.identifier), .value = location });
        try self.pairs.add(.{ .key = key(overlap.Duplicates.KIND_SEQUENCE, sequence), .value = location });
    }

    fn locationOf(input: u16, offset: u64) error{OffsetTooLarge}!u64 {
        if (offset >> 48 != 0) return error.OffsetTooLarge;
        return @as(u64, input) << 48 | offset;
    }

    fn key(kind: u8, bytes: []const u8) u64 {
        const top: u64 = @intFromBool(kind == overlap.Duplicates.KIND_SEQUENCE);
        return top << 63 | std.hash.Wyhash.hash(0, bytes) >> 1;
    }

    fn kindOf(of: u64) u8 {
        return if (of >> 63 == 1) overlap.Duplicates.KIND_SEQUENCE else overlap.Duplicates.KIND_IDENTIFIER;
    }

    fn collect(self: *Hashed, candidates: *spill.PairSorter) spill.Error!void {
        var reader = try self.pairs.finish();
        defer reader.deinit();
        var previous = (try reader.next()) orelse return;
        var shared = false;
        while (try reader.next()) |pair| {
            if (pair.key == previous.key) {
                if (!shared) try candidates.add(.{ .key = previous.value, .value = previous.key });
                try candidates.add(.{ .key = pair.value, .value = pair.key });
                shared = true;
            } else shared = false;
            previous = pair;
        }
    }
};

const Source = struct {
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    copy: ?spill.LogReader = null,

    fn open(self: *Source, io: std.Io, job_inputs: *const streams.Inputs, index: u16, copies: *const streams.Spools, buffer: []u8, failure: *Failure) !void {
        if (copies.of(index)) |copy| {
            self.* = .{ .copy = try copy.reader(buffer) };
            return;
        }
        const file = std.Io.Dir.cwd().openFile(io, job_inputs.items()[index].path, .{}) catch |err| {
            failure.* = .{ .path = job_inputs.items()[index].path, .cause = err };
            return error.InputOpenFailed;
        };
        self.* = .{ .file = file };
        self.file_reader = std.Io.File.reader(file, io, buffer);
    }

    fn interface(self: *Source) *std.Io.Reader {
        if (self.copy) |*copy| return copy.interface();
        return &self.file_reader.interface;
    }

    fn seekTo(self: *Source, offset: u64) !void {
        if (self.copy) |*copy| return copy.seekTo(offset);
        self.file_reader.seekTo(offset) catch return error.InputChangedDuringCheck;
    }

    fn cause(self: *const Source) ?anyerror {
        return if (self.file != null) self.file_reader.err else null;
    }

    fn close(self: *Source, io: std.Io) void {
        if (self.copy) |*copy| copy.deinit();
        if (self.file) |file| file.close(io);
    }
};

fn confirmCandidates(
    allocator: std.mem.Allocator,
    io: std.Io,
    job_inputs: *const streams.Inputs,
    checker: *Checker,
    candidates: *spill.PairSorter,
    copies: *const streams.Spools,
    buffer: []u8,
    failure: *Failure,
) !void {
    var reader = try candidates.finish();
    defer reader.deinit();
    var next = try reader.next();
    if (next == null) return;
    var quiet: fasta.IssueLog = .{};
    var open_input: ?u16 = null;
    var source: Source = .{};
    var records: fasta.Reader = undefined;
    defer if (open_input != null) {
        records.deinit();
        source.close(io);
    };
    while (next) |candidate| {
        const location = candidate.key;
        const input: u16 = @intCast(location >> 48);
        const offset = location & ((1 << 48) - 1);
        if (open_input != input) {
            if (open_input != null) {
                records.deinit();
                source.close(io);
                open_input = null;
            }
            try source.open(io, job_inputs, input, copies, buffer, failure);
            records = fasta.Reader.init(allocator, source.interface(), input, .{ .lenient = &quiet });
            open_input = input;
        }
        if (offset != records.nextOffset()) {
            source.seekTo(offset) catch |err| return if (err == error.InputChangedDuringCheck) inputChanged(job_inputs, input, failure) else err;
            records.restart(0, offset);
        }
        const record = while (true) {
            const found = (records.next() catch |err| {
                if (records.failureIn(job_inputs.items()[input].path, source.cause())) |found| failure.* = .{ .path = found.path, .byte = found.byte, .cause = found.cause };
                return err;
            }) orelse return inputChanged(job_inputs, input, failure);
            if (found.offset == offset) break found;
            if (found.offset > offset) return inputChanged(job_inputs, input, failure);
        };
        var kinds: u8 = 0;
        while (next) |same| {
            if (same.key != location) break;
            const kind = Hashed.kindOf(same.value);
            const bytes = if (kind == overlap.Duplicates.KIND_IDENTIFIER) record.identifier else record.sequence;
            if (Hashed.key(kind, bytes) != same.value) return inputChanged(job_inputs, input, failure);
            kinds |= kind;
            next = try reader.next();
        }
        try checker.duplicates.addAt(location, kinds, record.identifier, record.sequence);
    }
}

fn inputChanged(job_inputs: *const streams.Inputs, input: u16, failure: *Failure) error{InputChangedDuringCheck} {
    failure.* = .{ .path = job_inputs.items()[input].path };
    return error.InputChangedDuringCheck;
}

const SECOND_READ_BYTES = 64 << 10;

pub fn run(allocator: std.mem.Allocator, io: std.Io, request: Request, writer: *std.Io.Writer, failure: *Failure) !Summary {
    return runJob(allocator, io, request, writer, failure) catch |err| {
        if (err == error.ScratchFailed) request.scratch.describe(failure);
        return err;
    };
}

pub const SettingsError = error{ RepeatedStandardInput, InvalidTag };

pub fn validate(job_inputs: *const streams.Inputs, extra_tags: []const []const u8, decoy_tag: ?[]const u8, failure: *Failure) SettingsError!void {
    if (job_inputs.standardInputCount() > 1) return error.RepeatedStandardInput;
    if (decoy_tag) |tag| decoy.checkTag(tag) catch |err| {
        failure.value = tag;
        return err;
    };
    for (extra_tags) |tag| decoy.checkTag(tag) catch |err| {
        failure.value = tag;
        return err;
    };
}

fn runJob(allocator: std.mem.Allocator, io: std.Io, request: Request, writer: *std.Io.Writer, failure: *Failure) !Summary {
    const job_inputs = request.inputs;
    const scratch = request.scratch;
    try validate(job_inputs, request.extra_tags, request.decoy_tag, failure);
    var analysis: ?overlap.Analysis = if (request.definition) |set| overlap.Analysis.init(allocator, set, scratch, .{}) else null;
    defer if (analysis) |*found| found.deinit();
    var checker = try Checker.init(allocator, request.extra_tags, request.decoy_tag, if (analysis) |*found| found else null, scratch);
    defer checker.deinit();
    checker.duplicates.names.capacity = Hashed.EXACT_BUFFER_BYTES;
    checker.duplicates.sequences.capacity = Hashed.EXACT_BUFFER_BYTES;
    var copies = try streams.spoolStreams(allocator, io, job_inputs, scratch, failure);
    defer copies.deinit();
    const buffer = try allocator.alloc(u8, SECOND_READ_BYTES);
    defer allocator.free(buffer);
    var counts: [streams.MAX_INPUTS]InputCounts = undefined;
    for (job_inputs.items(), 0..) |input, index| {
        counts[index] = .{ .path = input.path, .role = input.role };
        var source: Source = .{};
        try source.open(io, job_inputs, @intCast(index), &copies, buffer, failure);
        defer source.close(io);
        var reader = fasta.Reader.init(allocator, source.interface(), @intCast(index), .{ .lenient = &checker.issues });
        defer reader.deinit();
        checker.readInput(&reader, &counts[index]) catch |err| {
            if (reader.failureIn(input.path, source.cause())) |found| failure.* = found else if (err == error.OffsetTooLarge) failure.* = .{ .path = input.path };
            return err;
        };
    }
    {
        var candidates = spill.PairSorter.init(allocator, scratch);
        defer candidates.deinit();
        try checker.hashed.collect(&candidates);
        try confirmCandidates(allocator, io, job_inputs, &checker, &candidates, &copies, buffer, failure);
    }
    var report = try checker.finish(counts[0..job_inputs.len]);
    defer report.deinit(allocator);
    try writeReport(writer, &report);
    return checker.summary;
}

const Report = struct {
    checker: *const Checker,
    inputs: []const InputCounts,
    duplicates: overlap.Duplicates.Result,

    fn deinit(self: *Report, allocator: std.mem.Allocator) void {
        self.duplicates.deinit(allocator);
    }
};

fn writeReport(writer: *std.Io.Writer, report: *const Report) std.Io.Writer.Error!void {
    const checker = report.checker;
    const summary = &checker.summary;
    const MalformedIssue = struct { input: ReportText, line: usize, column: usize, kind: []const u8, byte: ?u8 };
    var first: [fasta.IssueLog.CAPACITY]MalformedIssue = undefined;
    for (checker.issues.first[0..checker.issues.len], 0..) |issue, index| first[index] = .{
        .input = .{ .bytes = report.inputs[issue.input].path },
        .line = issue.line,
        .column = issue.column,
        .kind = @tagName(issue.kind),
        .byte = issue.byte,
    };
    const counts = checker.issues.counts;
    const TagCount = struct { tag: ReportText, position: []const u8, records: u64 };
    var tags: [MAX_TAGS]TagCount = undefined;
    var tag_len: usize = 0;
    for (checker.tags[0..checker.tag_count], checker.tag_records[0..checker.tag_count]) |tag, records| {
        if (records == 0) continue;
        tags[tag_len] = .{ .tag = .{ .bytes = tag.text }, .position = @tagName(tag.position), .records = records };
        tag_len += 1;
    }

    try std.json.Stringify.value(.{
        .schema = "zpx.check-report.v4",
        .definition = if (checker.analysis) |analysis| @as(?*const Definition, analysis.definition()) else null,
        .settings = .{ .decoy_tag = if (checker.decoy_tag) |tag| ReportText{ .bytes = tag } else null },
        .inputs = report.inputs,
        .roles = .{
            .target = summary.roles.get(.target),
            .contaminant = summary.roles.get(.contaminant),
            .entrapment = summary.roles.get(.entrapment),
            .decoy = summary.roles.get(.decoy),
        },
        .residues = LetterCounts("ABCDEFGHIJKLMNOPQRSTUVWXYZ"){ .counts = &summary.residues },
        .records_with = LetterCounts(RARE_LETTERS){ .counts = &summary.records_with },
        .malformed = .{
            .count = .{
                .sequence_before_header = counts.get(.sequence_before_header),
                .empty_identifier = counts.get(.empty_identifier),
                .invalid_identifier_byte = counts.get(.invalid_identifier_byte),
                .invalid_description_byte = counts.get(.invalid_description_byte),
                .invalid_sequence_byte = counts.get(.invalid_sequence_byte),
            },
            .first = first[0..checker.issues.len],
        },
        .duplicates = .{
            .identifiers = report.duplicates.identifiers,
            .sequences = report.duplicates.sequences,
            .examples = .{ .identifiers = report.duplicates.identifier_examples, .sequences = report.duplicates.sequence_examples },
        },
        .decoy_tags = tags[0..tag_len],
        .peptides = summary.peptides,
        .valid = summary.valid(),
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

const COMMON_TAGS = decoy.COMMON_TAGS;

const MAX_EXAMPLES = 20;

fn LetterCounts(comptime letters: []const u8) type {
    return struct {
        counts: *const [letters.len]u64,

        pub fn jsonStringify(self: @This(), writer: anytype) !void {
            try writer.beginObject();
            for (letters, self.counts) |letter, count| {
                try writer.objectField(&.{letter});
                try writer.write(count);
            }
            try writer.endObject();
        }
    };
}

// --- Tests ---

test "[property] - [check census]: the 32-bit census counts each letter as the 64-bit census does, for records up to 300 residues" {
    var prng = std.Random.DefaultPrng.init(0xce45);
    const random = prng.random();
    var sequence: [300]u8 = undefined;
    for (0..200) |_| {
        const len = random.uintAtMost(usize, sequence.len);
        for (sequence[0..len]) |*letter| letter.* = 'A' + random.uintLessThan(u8, 26);
        var expected: [26]u64 = @splat(0);
        for (sequence[0..len]) |letter| expected[letter - 'A'] += 1;
        try std.testing.expectEqual(expected, censusWide(sequence[0..len]));
        for (expected, census(sequence[0..len])) |want, count| try std.testing.expectEqual(want, count);
    }
}

test "[edge] - [check]: a record's location holds its offset in 48 bits, and an offset past them is refused" {
    try std.testing.expectEqual(std.math.maxInt(u64), try Hashed.locationOf(std.math.maxInt(u16), (1 << 48) - 1));
    try std.testing.expectError(error.OffsetTooLarge, Hashed.locationOf(0, 1 << 48));
}

fn naiveDuplicates(items: []const []const u8) u64 {
    var duplicates: u64 = 0;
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

test "[failure] - [check]: an input changed between the two reads fails the check" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "db.fa", .data = ">a\nMKRA\n>b\nMKRA\n>c\nGGGG\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "db.fa", allocator);
    defer allocator.free(path);
    var job_inputs: streams.Inputs = .{};
    try job_inputs.add(.{ .path = path, .role = .target });

    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var checker = try Checker.init(allocator, &.{}, null, null, &spill_area);
    defer checker.deinit();
    var failure: Failure = .{};
    {
        var opened = try streams.open(allocator, std.testing.io, &job_inputs, 0, .{ .lenient = &checker.issues }, null, &failure);
        defer opened.deinit();
        var counts: InputCounts = .{ .path = path, .role = .target };
        try checker.readInput(&opened.reader, &counts);
    }
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "db.fa", .data = ">a\nMKRA\n>b\nMKRW\n>c\nGGGG\n" });
    var candidates = spill.PairSorter.init(allocator, &spill_area);
    defer candidates.deinit();
    try checker.hashed.collect(&candidates);
    var read_buffer: [SECOND_READ_BYTES]u8 = undefined;
    const no_copies: streams.Spools = .{};
    try std.testing.expectError(error.InputChangedDuringCheck, confirmCandidates(allocator, std.testing.io, &job_inputs, &checker, &candidates, &no_copies, &read_buffer, &failure));
}

test "[property] - [check]: standard input's copy reads twice like a path, counting the duplicates a naive recount finds" {
    const allocator = std.testing.allocator;
    var generator = decoy.Generator.init(23);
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
        var job_inputs: streams.Inputs = .{};
        try job_inputs.add(.{ .path = "-", .role = .target });
        var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer spill_area.deinit();
        var copies: streams.Spools = .{};
        defer copies.deinit();
        copies.logs[0] = try spill.Log.init(allocator, &spill_area, 4096);
        const copy = &copies.logs[0].?;
        try copy.append(text.items);
        try copy.finish();

        var checker = try Checker.init(allocator, &.{}, null, null, &spill_area);
        defer checker.deinit();
        var buffer: [4096]u8 = undefined;
        {
            var log_reader = try copy.reader(&buffer);
            defer log_reader.deinit();
            var reader = fasta.Reader.init(allocator, log_reader.interface(), 0, .{ .lenient = &checker.issues });
            defer reader.deinit();
            var counts: InputCounts = .{ .path = "-", .role = .target };
            try checker.readInput(&reader, &counts);
        }
        var candidates = spill.PairSorter.init(allocator, &spill_area);
        defer candidates.deinit();
        try checker.hashed.collect(&candidates);
        var failure: Failure = .{};
        var read_buffer: [SECOND_READ_BYTES]u8 = undefined;
        try confirmCandidates(allocator, std.testing.io, &job_inputs, &checker, &candidates, &copies, &read_buffer, &failure);
        var report = try checker.finish(&.{.{ .path = "-", .role = .target }});
        defer report.deinit(allocator);
        try std.testing.expectEqual(naiveDuplicates(names.items), checker.summary.duplicates.identifiers);
        try std.testing.expectEqual(naiveDuplicates(sequences.items), checker.summary.duplicates.sequences);
    }
}
