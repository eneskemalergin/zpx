//! The check job: reads every input to the end, leniently, and reports what a database holds and
//! what is wrong with it.

const std = @import("std");

const decoy = @import("decoy");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const spill = @import("spill");

/// A decoy tag: text at the start or the end of a record's identifier.
pub const Tag = struct {
    text: []const u8,
    position: enum { prefix, suffix } = .prefix,

    pub fn matches(tag: Tag, identifier: []const u8) bool {
        return switch (tag.position) {
            .prefix => std.mem.startsWith(u8, identifier, tag.text),
            .suffix => std.mem.endsWith(u8, identifier, tag.text),
        };
    }
};

/// The most tags looked for.
pub const MAX_TAGS = COMMON_TAGS.len + 16;

/// Letters counted per record: rare residues and ambiguity codes.
pub const RARE_LETTERS = "BJOUXZ";

pub const InputCounts = struct {
    path: []const u8,
    role: inputs.Role,
    records: usize = 0,
    residues: usize = 0,
    empty_records: usize = 0,
    shortest: ?usize = null,
    longest: usize = 0,
    /// Whether the input started with a UTF-8 byte-order mark, which reading skipped.
    byte_order_mark: bool = false,
};

/// One check in progress: what the records read so far add to the report. `readInput` each input in
/// reading order, then `finish` once.
pub const Checker = struct {
    allocator: std.mem.Allocator,
    issues: fasta.IssueLog = .{},
    tags: [MAX_TAGS]Tag = undefined,
    tag_count: usize = 0,
    tag_records: [MAX_TAGS]usize = @splat(0),
    residues: [26]u64 = @splat(0),
    records_with: [RARE_LETTERS.len]u64 = @splat(0),
    role_records: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    role_residues: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    /// Duplicate identifiers and sequences, spilled to the job's scratch.
    duplicates: overlap.Duplicates,
    analysis: ?*overlap.Analysis,
    /// The declared decoy tag: records whose identifier starts with it are on the decoy side.
    decoy_tag: ?[]const u8,

    /// `extra_tags` are prefixes to look for besides the common tags, and `decoy_tag` the declared
    /// one (`inputs.movedByTag`), each a valid decoy tag (`decoy.checkTag`); tags found are reported
    /// and move no record unless declared. `analysis` needs the `records` section. Duplicates spill
    /// to `scratch`.
    pub fn init(allocator: std.mem.Allocator, extra_tags: []const []const u8, decoy_tag: ?[]const u8, analysis: ?*overlap.Analysis, scratch: *spill.Scratch) error{ TooManyTags, InvalidTag, AnalysisWithoutRecords }!Checker {
        if (analysis) |found| {
            if (found.records == null) return error.AnalysisWithoutRecords;
        }
        if (decoy_tag) |tag| try decoy.checkTag(tag);
        var checker = Checker{ .allocator = allocator, .duplicates = .init(allocator, scratch), .analysis = analysis, .decoy_tag = decoy_tag };
        for (COMMON_TAGS) |tag| checker.addTag(tag);
        for (extra_tags) |tag| {
            try decoy.checkTag(tag);
            if (checker.tag_count == MAX_TAGS) return error.TooManyTags;
            checker.addTag(.{ .text = tag });
        }
        return checker;
    }

    fn addTag(self: *Checker, tag: Tag) void {
        for (self.tags[0..self.tag_count]) |existing| {
            if (existing.position == tag.position and std.mem.eql(u8, existing.text, tag.text)) return;
        }
        self.tags[self.tag_count] = tag;
        self.tag_count += 1;
    }

    pub fn deinit(self: *Checker) void {
        self.duplicates.deinit();
    }

    /// Reads one input to the end. `reader` reads leniently into `issues`, so malformed records
    /// are logged instead of stopping it.
    pub fn readInput(self: *Checker, reader: *fasta.Reader, counts: *InputCounts) !void {
        const counted = counts.role;
        while (try reader.next()) |record| {
            const sequence = record.sequence;
            counts.records += 1;
            counts.residues += sequence.len;
            counts.empty_records += @intFromBool(sequence.len == 0);
            counts.shortest = @min(counts.shortest orelse sequence.len, sequence.len);
            counts.longest = @max(counts.longest, sequence.len);
            self.role_records.getPtr(counted).* += 1;
            self.role_residues.getPtr(counted).* += sequence.len;

            var letters: [26]u32 = @splat(0);
            for (sequence) |byte| letters[byte - 'A'] += 1;
            for (&self.residues, letters) |*total, count| total.* += count;
            for (RARE_LETTERS, &self.records_with) |letter, *records| records.* += @intFromBool(letters[letter - 'A'] > 0);

            for (self.tags[0..self.tag_count], self.tag_records[0..self.tag_count]) |tag, *records| {
                records.* += @intFromBool(tag.matches(record.identifier));
            }

            try self.duplicates.add("", record.identifier, sequence);
            if (self.analysis) |analysis| {
                const role: inputs.Role = if (inputs.movedByTag(self.decoy_tag, record.identifier)) .decoy else counts.role;
                try analysis.add(role, "", record.identifier, sequence);
            }
        }
        counts.byte_order_mark = reader.byteOrderMark();
    }

    /// The finished report's contents.
    pub fn finish(self: *Checker, input_counts: []const InputCounts) !Report {
        var report = Report{ .checker = self, .inputs = input_counts, .duplicates = try self.duplicates.finish(MAX_EXAMPLES) };
        errdefer report.deinit(self.allocator);
        if (self.analysis) |analysis| {
            report.overlap = try analysis.finish();
            report.records = analysis.records.?;
        }
        return report;
    }
};

/// Reads every input to the end, leniently, and writes the `zpx.check-report.v2` document to
/// `writer`; returns whether no record is malformed. `extra_tags` are prefixes looked for besides
/// the common tags, and `decoy_tag` the declared tag that puts records on the decoy side;
/// `analysis`, when set, takes every record for the peptide section; it needs the `records`
/// section. Duplicates spill to `scratch`. When the check stops in an input,
/// `failure` says which and where.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    job_inputs: *const inputs.Inputs,
    extra_tags: []const []const u8,
    decoy_tag: ?[]const u8,
    analysis: ?*overlap.Analysis,
    scratch: *spill.Scratch,
    writer: *std.Io.Writer,
    failure: *inputs.Failure,
) !bool {
    if (job_inputs.standardInputs() > 1) return error.RepeatedStandardInput;
    var checker = try Checker.init(allocator, extra_tags, decoy_tag, analysis, scratch);
    defer checker.deinit();
    var counts: [inputs.MAX_INPUTS]InputCounts = undefined;
    for (job_inputs.items(), 0..) |input, index| {
        counts[index] = .{ .path = input.path, .role = input.role };
        var opened = try inputs.open(allocator, io, job_inputs, index, .{ .lenient = &checker.issues }, failure);
        defer opened.deinit();
        checker.readInput(&opened.reader, &counts[index]) catch |err| {
            if (opened.failure(index)) |found| failure.* = found;
            return err;
        };
    }
    var report = try checker.finish(counts[0..job_inputs.len]);
    defer report.deinit(allocator);
    try writeReport(writer, &report);
    return report.valid();
}

pub const Report = struct {
    checker: *const Checker,
    inputs: []const InputCounts,
    duplicates: overlap.Duplicates.Result,
    overlap: ?overlap.Overlap = null,
    records: overlap.RecordCounts = .{},

    pub fn deinit(self: *Report, allocator: std.mem.Allocator) void {
        self.duplicates.deinit(allocator);
    }

    pub fn valid(self: *const Report) bool {
        return self.checker.issues.total() == 0;
    }
};

/// Writes the `zpx.check-report.v2` document.
pub fn writeReport(writer: *std.Io.Writer, report: *const Report) std.Io.Writer.Error!void {
    const checker = report.checker;
    const ReportInput = struct { path: []const u8, role: []const u8, records: usize, residues: usize, empty_records: usize, shortest: ?usize, longest: usize };
    var listed: [inputs.MAX_INPUTS]ReportInput = undefined;
    for (report.inputs, 0..) |input, index| listed[index] = .{
        .path = input.path,
        .role = @tagName(input.role),
        .records = input.records,
        .residues = input.residues,
        .empty_records = input.empty_records,
        .shortest = input.shortest,
        .longest = input.longest,
    };
    const RoleCounts = struct { records: usize, residues: usize };
    const MalformedIssue = struct { input: []const u8, line: usize, column: usize, kind: []const u8, byte: ?u8 };
    var first: [fasta.IssueLog.capacity]MalformedIssue = undefined;
    for (checker.issues.first[0..checker.issues.len], 0..) |issue, index| first[index] = .{
        .input = report.inputs[issue.input].path,
        .line = issue.line,
        .column = issue.column,
        .kind = @tagName(issue.kind),
        .byte = issue.byte,
    };
    const counts = checker.issues.counts;
    const TagCount = struct { tag: []const u8, position: []const u8, records: usize };
    var tags: [MAX_TAGS]TagCount = undefined;
    var tag_len: usize = 0;
    for (checker.tags[0..checker.tag_count], checker.tag_records[0..checker.tag_count]) |tag, records| {
        if (records == 0) continue;
        tags[tag_len] = .{ .tag = tag.text, .position = @tagName(tag.position), .records = records };
        tag_len += 1;
    }

    const Peptides = struct {
        occurrences: PerRole,
        distinct: PerRole,
        shared: PerRole,
        unique: PerRole,
        shared_exact: usize,
        shared_il: usize,
        unique_ratio: overlap.Fixed,
        length_distance: overlap.Fixed,
        mass_distance: overlap.Fixed,
        entrapment_ratio: ?overlap.Fixed,
    };
    const peptides: ?Peptides = if (report.overlap) |found| blk: {
        const distinct = std.enums.EnumArray(inputs.Role, usize).init(.{
            .target = found.peptides.targets,
            .contaminant = found.peptides.contaminants,
            .entrapment = found.peptides.entrapment,
            .decoy = found.peptides.decoys,
        });
        var unique = distinct;
        for (&unique.values, report.records.shared.values) |*out, shared| out.* -= shared;
        break :blk .{
            .occurrences = .of(report.records.occurrences),
            .distinct = .of(distinct),
            .shared = .of(report.records.shared),
            .unique = .of(unique),
            .shared_exact = found.shared_exact,
            .shared_il = found.shared_il,
            .unique_ratio = found.unique_ratio,
            .length_distance = found.length_distance,
            .mass_distance = found.mass_distance,
            .entrapment_ratio = found.entrapment_ratio,
        };
    } else null;

    try std.json.Stringify.value(.{
        .schema = "zpx.check-report.v2",
        .inputs = listed[0..report.inputs.len],
        .roles = .{
            .targets = RoleCounts{ .records = checker.role_records.get(.target), .residues = checker.role_residues.get(.target) },
            .contaminants = RoleCounts{ .records = checker.role_records.get(.contaminant), .residues = checker.role_residues.get(.contaminant) },
            .entrapment = RoleCounts{ .records = checker.role_records.get(.entrapment), .residues = checker.role_residues.get(.entrapment) },
            .decoy_inputs = RoleCounts{ .records = checker.role_records.get(.decoy), .residues = checker.role_residues.get(.decoy) },
        },
        .residues = LetterCounts("ABCDEFGHIJKLMNOPQRSTUVWXYZ"){ .counts = &checker.residues },
        .records_with = LetterCounts(RARE_LETTERS){ .counts = &checker.records_with },
        .malformed = .{
            .count = .{
                .sequence_before_header = counts.get(.sequence_before_header),
                .empty_identifier = counts.get(.empty_identifier),
                .invalid_identifier_byte = counts.get(.invalid_identifier_byte),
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
        .peptides = peptides,
        .valid = report.valid(),
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

/// Decoy tags looked for besides those the caller adds. The suffixes are the long ones decoy
/// tools append (SearchGUI's `-REVERSED`, OpenMS's affixes): a short one such as `_REV` could be
/// the species code that ends a UniProt entry name.
const COMMON_TAGS = [_]Tag{
    .{ .text = "rev_" },
    .{ .text = "REV_" },
    .{ .text = "DECOY_" },
    .{ .text = "decoy_" },
    .{ .text = "XXX_" },
    .{ .text = "##" },
    .{ .text = "shuffled_" },
    .{ .text = "random_" },
    .{ .text = "_REVERSED", .position = .suffix },
    .{ .text = "-REVERSED", .position = .suffix },
    .{ .text = "_reversed", .position = .suffix },
    .{ .text = "_DECOY", .position = .suffix },
    .{ .text = "_decoy", .position = .suffix },
    .{ .text = "_shuffled", .position = .suffix },
    .{ .text = "_random", .position = .suffix },
};

/// The most examples listed per kind of duplicate.
const MAX_EXAMPLES = 20;

/// Letter counts written as an object keyed by letter.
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

const PerRole = struct {
    targets: usize,
    contaminants: usize,
    entrapment: usize,
    decoys: usize,

    fn of(values: std.enums.EnumArray(inputs.Role, usize)) PerRole {
        return .{ .targets = values.get(.target), .contaminants = values.get(.contaminant), .entrapment = values.get(.entrapment), .decoys = values.get(.decoy) };
    }
};
