//! The check job: reads every input to the end, leniently, and reports what a database holds and
//! what is wrong with it.

const std = @import("std");

const decoy = @import("decoy");
const fasta = @import("fasta");
const identity = @import("identity");
const spill = @import("spill");

const overlap = decoy.overlap;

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

/// Decoy tags looked for besides those the caller adds. The suffixes are the long ones decoy
/// tools append (SearchGUI's `-REVERSED`, OpenMS's affixes): a short one such as `_REV` could be
/// the species code that ends a UniProt entry name.
const common_tags = [_]Tag{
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

/// The most tags looked for.
pub const max_tags = common_tags.len + 16;

/// Letters counted per record: rare residues and ambiguity codes.
pub const rare_letters = "BJOUXZ";

/// The most examples listed per kind of duplicate.
const max_examples = 20;

pub const InputCounts = struct {
    path: []const u8,
    role: decoy.InputRole,
    records: usize = 0,
    residues: usize = 0,
    empty_records: usize = 0,
    shortest: ?usize = null,
    longest: usize = 0,
};

pub const Checker = struct {
    allocator: std.mem.Allocator,
    issues: fasta.IssueLog = .{},
    tags: [max_tags]Tag = undefined,
    tag_count: usize = 0,
    tag_records: [max_tags]usize = @splat(0),
    residues: [26]u64 = @splat(0),
    records_with: [rare_letters.len]u64 = @splat(0),
    role_records: std.enums.EnumArray(decoy.Role, usize) = .initFill(0),
    role_residues: std.enums.EnumArray(decoy.Role, usize) = .initFill(0),
    /// Duplicate identifiers and sequences, spilled to the job's scratch.
    duplicates: identity.Duplicates,
    analysis: ?*overlap.Analysis,

    /// `extra_tags` are prefixes, each a valid decoy tag (`decoy.checkTag`). `analysis` needs the
    /// `records` section. Duplicates spill to `scratch`.
    pub fn init(allocator: std.mem.Allocator, extra_tags: []const []const u8, analysis: ?*overlap.Analysis, scratch: *spill.Scratch) error{ TooManyTags, InvalidTag, AnalysisWithoutRecords }!Checker {
        if (analysis) |found| {
            if (found.records == null) return error.AnalysisWithoutRecords;
        }
        var checker = Checker{ .allocator = allocator, .duplicates = .init(allocator, scratch), .analysis = analysis };
        for (common_tags) |tag| checker.addTag(tag);
        for (extra_tags) |tag| {
            try decoy.checkTag(tag);
            if (checker.tag_count == max_tags) return error.TooManyTags;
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

    /// Reads one input to the end, logging malformed records instead of stopping.
    pub fn readInput(self: *Checker, reader: *fasta.Reader, counts: *InputCounts) !void {
        reader.issues = &self.issues;
        const counted = counts.role.counted();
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
            for (rare_letters, &self.records_with) |letter, *records| records.* += @intFromBool(letters[letter - 'A'] > 0);

            var tagged = false;
            for (self.tags[0..self.tag_count], self.tag_records[0..self.tag_count]) |tag, *records| {
                if (!tag.matches(record.identifier)) continue;
                records.* += 1;
                tagged = true;
            }

            try self.duplicates.add("", record.identifier, sequence);
            if (self.analysis) |analysis| {
                const role: decoy.InputRole = if (tagged) .decoy else counts.role;
                try analysis.add(role, "", record.identifier, sequence);
            }
        }
    }

    /// The finished report's contents.
    pub fn finish(self: *Checker, inputs: []const InputCounts) !Report {
        var report = Report{ .checker = self, .inputs = inputs, .duplicates = try self.duplicates.finish(max_examples) };
        errdefer report.deinit(self.allocator);
        if (self.analysis) |analysis| {
            report.overlap = try analysis.finish();
            report.records = analysis.records.?;
        }
        return report;
    }
};

/// Reads every input to the end, leniently, and writes the `zpx.check-report.v2` document to
/// `writer`; returns whether no record is malformed. `inputs` are in reading order, at most
/// `decoy.max_report_inputs`; `extra_tags` are prefixes looked for besides the common tags;
/// `analysis`, when set, takes every record for the peptide section; it needs the `records`
/// section. Duplicates spill to `scratch`. When the check stops in an input, `failure` says which
/// and where.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    inputs: []const decoy.Input,
    extra_tags: []const []const u8,
    analysis: ?*overlap.Analysis,
    scratch: *spill.Scratch,
    writer: *std.Io.Writer,
    failure: *fasta.Failure,
) !bool {
    if (inputs.len > decoy.max_report_inputs) return error.TooManyInputs;
    if (decoy.standardInputs(inputs) > 1) return error.RepeatedStandardInput;
    var checker = try Checker.init(allocator, extra_tags, analysis, scratch);
    defer checker.deinit();
    var counts: [decoy.max_report_inputs]InputCounts = undefined;
    for (inputs, 0..) |input, index| {
        counts[index] = .{ .path = input.path, .role = input.role };
        var reader = try fasta.openInput(allocator, io, input.path, index, failure);
        defer reader.deinit();
        checker.readInput(&reader, &counts[index]) catch |err| {
            reader.recordFailure(index, failure);
            return err;
        };
    }
    var report = try checker.finish(counts[0..inputs.len]);
    defer report.deinit(allocator);
    try writeReport(writer, &report);
    return report.valid();
}

/// A duplicated identifier, or an identifier of the first record holding a duplicated sequence.
pub const Example = identity.Example;

pub const Report = struct {
    checker: *const Checker,
    inputs: []const InputCounts,
    duplicates: identity.Duplicates.Result,
    overlap: ?overlap.Overlap = null,
    records: overlap.RecordCounts = .{},

    pub fn deinit(self: *Report, allocator: std.mem.Allocator) void {
        self.duplicates.deinit(allocator);
    }

    pub fn valid(self: *const Report) bool {
        return self.checker.issues.total() == 0;
    }
};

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

    fn of(values: std.enums.EnumArray(decoy.InputRole, usize)) PerRole {
        return .{ .targets = values.get(.target), .contaminants = values.get(.contaminant), .entrapment = values.get(.entrapment), .decoys = values.get(.decoy) };
    }
};

/// Writes the `zpx.check-report.v2` document.
pub fn writeReport(writer: *std.Io.Writer, report: *const Report) std.Io.Writer.Error!void {
    const checker = report.checker;
    const ReportInput = struct { path: []const u8, role: []const u8, records: usize, residues: usize, empty_records: usize, shortest: ?usize, longest: usize };
    var inputs: [decoy.max_report_inputs]ReportInput = undefined;
    for (report.inputs, 0..) |input, index| inputs[index] = .{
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
        .input = issue.source,
        .line = issue.line,
        .column = issue.column,
        .kind = @tagName(issue.kind),
        .byte = issue.byte,
    };
    const counts = checker.issues.counts;
    const TagCount = struct { tag: []const u8, position: []const u8, records: usize };
    var tags: [max_tags]TagCount = undefined;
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
        const distinct = std.enums.EnumArray(decoy.InputRole, usize).init(.{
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
        .inputs = inputs[0..report.inputs.len],
        .roles = .{
            .targets = RoleCounts{ .records = checker.role_records.get(.targets), .residues = checker.role_residues.get(.targets) },
            .contaminants = RoleCounts{ .records = checker.role_records.get(.contaminants), .residues = checker.role_residues.get(.contaminants) },
            .entrapment = RoleCounts{ .records = checker.role_records.get(.entrapment), .residues = checker.role_residues.get(.entrapment) },
            .decoy_inputs = RoleCounts{ .records = checker.role_records.get(.decoy_inputs), .residues = checker.role_residues.get(.decoy_inputs) },
        },
        .residues = LetterCounts("ABCDEFGHIJKLMNOPQRSTUVWXYZ"){ .counts = &checker.residues },
        .records_with = LetterCounts(rare_letters){ .counts = &checker.records_with },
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
