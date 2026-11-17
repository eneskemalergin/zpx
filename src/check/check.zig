//! The check job: reads every input to the end, leniently, and reports what a database holds and
//! what is wrong with it.

const std = @import("std");

const decoy = @import("decoy");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const spill = @import("spill");

const Definition = @import("definition").Definition;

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

comptime {
    // A bit per tag in `Checker.starting` and `Checker.ending`.
    std.debug.assert(MAX_TAGS <= 64);
}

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
    /// Per byte, the tags an identifier could carry when it starts with that byte (prefixes) or
    /// ends with it (suffixes), a bit per tag: only those are compared.
    starting: [256]u64 = @splat(0),
    ending: [256]u64 = @splat(0),
    residues: [26]u64 = @splat(0),
    records_with: [RARE_LETTERS.len]u64 = @splat(0),
    role_records: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    role_residues: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    /// Duplicate identifiers and sequences, counted exactly: from every record when the inputs
    /// are read once, or from the candidates `hashed` names when they are read twice.
    duplicates: overlap.Duplicates,
    /// The first read's hashes, when every input can be read twice.
    hashed: ?Hashed = null,
    analysis: ?*overlap.Analysis,
    /// The declared decoy tag: records whose identifier starts with it are on the decoy side.
    decoy_tag: ?[]const u8,

    /// `extra_tags` are prefixes to look for besides the common tags, and `decoy_tag` the declared
    /// one (`inputs.movedByTag`), each a valid decoy tag (`decoy.checkTag`); tags found are reported
    /// and move no record unless declared. Duplicates spill to `scratch`.
    pub fn init(allocator: std.mem.Allocator, extra_tags: []const []const u8, decoy_tag: ?[]const u8, analysis: ?*overlap.Analysis, scratch: *spill.Scratch) error{ TooManyTags, InvalidTag }!Checker {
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
        const bit = @as(u64, 1) << @intCast(self.tag_count);
        switch (tag.position) {
            .prefix => self.starting[tag.text[0]] |= bit,
            .suffix => self.ending[tag.text[tag.text.len - 1]] |= bit,
        }
        self.tags[self.tag_count] = tag;
        self.tag_count += 1;
    }

    pub fn deinit(self: *Checker) void {
        self.duplicates.deinit();
        if (self.hashed) |*hashed| hashed.deinit();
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

            const letters = census(sequence);
            for (&self.residues, letters) |*total, count| total.* += count;
            for (RARE_LETTERS, &self.records_with) |letter, *records| records.* += @intFromBool(letters[letter - 'A'] > 0);

            const identifier = record.identifier;
            if (identifier.len > 0) {
                var candidates = self.starting[identifier[0]] | self.ending[identifier[identifier.len - 1]];
                while (candidates != 0) : (candidates &= candidates - 1) {
                    const index = @ctz(candidates);
                    self.tag_records[index] += @intFromBool(self.tags[index].matches(identifier));
                }
            }

            if (self.hashed) |*hashed| try hashed.add(record, sequence) else try self.duplicates.add("", record.identifier, sequence);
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
        if (self.analysis) |analysis| report.peptides = try analysis.finish();
        return report;
    }
};

/// Each letter's count in `sequence`, whose bytes are uppercase letters. Four tables take
/// consecutive bytes in turn, so a run of one letter does not make each count wait for the last.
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

/// The first of two reads for duplicates. Each identifier and each sequence becomes one pair: its
/// key, a 63-bit hash of its bytes under the kind's bit (`key`); its value, the record's place,
/// the input in the top 16 bits and its header's byte offset in the low 48 (`place`), which grows
/// in reading order. The pairs sort in fixed memory (`spill.PairSorter`); records whose key no
/// other record shares cannot repeat one, and those that share one are the candidates a second
/// read counts exactly, by their bytes, so a hash that collides costs a candidate, never a count.
pub const Hashed = struct {
    pairs: spill.PairSorter,

    /// The exact counts' sort buffer on the second read, which holds only candidates.
    pub const EXACT_BUFFER_BYTES = 2 << 20;

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Hashed {
        return .{ .pairs = .init(allocator, scratch) };
    }

    pub fn deinit(self: *Hashed) void {
        self.pairs.deinit();
    }

    pub fn add(self: *Hashed, record: fasta.Record, sequence: []const u8) (spill.Error || error{InputTooLarge})!void {
        const at = try place(record.input, record.offset);
        try self.pairs.add(.{ .key = key(overlap.Duplicates.KIND_IDENTIFIER, record.identifier), .value = at });
        try self.pairs.add(.{ .key = key(overlap.Duplicates.KIND_SEQUENCE, sequence), .value = at });
    }

    /// A record's place: `input` in the top 16 bits, `offset` in the low 48.
    pub fn place(input: u16, offset: u64) error{InputTooLarge}!u64 {
        if (offset >> 48 != 0) return error.InputTooLarge;
        return @as(u64, input) << 48 | offset;
    }

    /// The kind in the top bit, then the top 63 bits of the bytes' Wyhash digest.
    pub fn key(kind: u8, bytes: []const u8) u64 {
        const top: u64 = @intFromBool(kind == overlap.Duplicates.KIND_SEQUENCE);
        return top << 63 | std.hash.Wyhash.hash(0, bytes) >> 1;
    }

    /// The kind a key names.
    pub fn kindOf(of: u64) u8 {
        return if (of >> 63 == 1) overlap.Duplicates.KIND_SEQUENCE else overlap.Duplicates.KIND_IDENTIFIER;
    }

    /// Sorts the pairs and adds every member of a group of two or more equal keys to
    /// `candidates`, keyed by its place, valued by its key.
    pub fn collect(self: *Hashed, candidates: *spill.PairSorter) spill.Error!void {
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

/// One input read positionally: a path, or the copy of standard input on the job's scratch.
const Source = struct {
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    copy: ?spill.LogReader = null,

    /// Opens input `index`; reads go through `buffer`. Not moved once open: readers point into it.
    fn open(self: *Source, io: std.Io, job_inputs: *const inputs.Inputs, index: u16, copy: ?*const spill.Log, buffer: []u8, failure: *inputs.Failure) !void {
        if (std.mem.eql(u8, job_inputs.items()[index].path, "-")) {
            self.* = .{ .copy = try copy.?.reader(buffer) };
            return;
        }
        const file = std.Io.Dir.cwd().openFile(io, job_inputs.items()[index].path, .{}) catch |err| {
            failure.* = .{ .input = index, .cause = err };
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

    fn logicalPos(self: *const Source) u64 {
        if (self.copy) |*copy| return copy.logicalPos();
        return self.file_reader.logicalPos();
    }

    /// The cause of a failed read, when the read was from a file.
    fn cause(self: *const Source) ?anyerror {
        return if (self.file != null) self.file_reader.err else null;
    }

    fn close(self: *Source, io: std.Io) void {
        if (self.copy) |*copy| copy.deinit();
        if (self.file) |file| file.close(io);
    }
};

/// Copies standard input, input `index` of the job, to `copy` on the job's scratch, so that it
/// can be read twice like a path.
fn copyStandardInput(allocator: std.mem.Allocator, io: std.Io, index: u16, copy: *spill.Log, failure: *inputs.Failure) !void {
    const buffer = try allocator.alloc(u8, SECOND_READ_BYTES);
    defer allocator.free(buffer);
    var stdin = std.Io.File.stdin().readerStreaming(io, buffer);
    copyInput(&stdin.interface, copy) catch |err| {
        if (err == error.ReadFailed) failure.* = .{ .input = index, .cause = stdin.err };
        return err;
    };
}

/// Copies everything `source` holds to `copy`, then finishes it.
pub fn copyInput(source: *std.Io.Reader, copy: *spill.Log) (spill.Error || error{ReadFailed})!void {
    while (true) {
        const bytes = source.peekGreedy(1) catch |err| switch (err) {
            error.EndOfStream => break,
            error.ReadFailed => return error.ReadFailed,
        };
        try copy.append(bytes);
        source.toss(bytes.len);
    }
    try copy.finish();
}

/// The second read: the candidates' identifiers and sequences, by their bytes, into `checker`'s
/// exact counts. Each input is read forward once, positionally, parsing only the candidates:
/// the reader seeks to each, which within the read buffer moves no bytes, so it reads the parts
/// of the input that hold candidates. Each candidate's bytes must hash as they did on the first read, at
/// the offset it had: an input that changed between the reads fails the check.
pub fn confirmCandidates(
    allocator: std.mem.Allocator,
    io: std.Io,
    job_inputs: *const inputs.Inputs,
    checker: *Checker,
    candidates: *spill.PairSorter,
    copy: ?*const spill.Log,
    failure: *inputs.Failure,
) !void {
    var reader = try candidates.finish();
    defer reader.deinit();
    var next = try reader.next();
    if (next == null) return;
    const buffer = try allocator.alloc(u8, SECOND_READ_BYTES);
    defer allocator.free(buffer);
    // The second read logs nothing: the first read reported every malformed record.
    var quiet: fasta.IssueLog = .{};
    var open_input: ?u16 = null;
    var source: Source = .{};
    var records: fasta.Reader = undefined;
    defer if (open_input != null) {
        records.deinit();
        source.close(io);
    };
    while (next) |candidate| {
        const at = candidate.key;
        const input: u16 = @intCast(at >> 48);
        const offset = at & ((1 << 48) - 1);
        if (open_input != input) {
            if (open_input != null) {
                records.deinit();
                source.close(io);
                open_input = null;
            }
            try source.open(io, job_inputs, input, copy, buffer, failure);
            records = fasta.Reader.init(allocator, source.interface(), input, .{ .lenient = &quiet });
            open_input = input;
        }
        // Take the record the reader holds next when it is the candidate; seek to any other, which
        // within the read buffer moves no bytes, so the records between are never parsed.
        if (offset != records.nextOffset()) {
            try source.seekTo(offset);
            records.restart(0, offset);
        }
        const record = while (true) {
            const found = (records.next() catch |err| {
                if (records.failure()) |location| failure.* = .{ .input = input, .line = location.line, .column = location.column, .byte = location.byte, .cause = source.cause() };
                return err;
            }) orelse return error.InputChangedDuringCheck;
            if (found.offset == offset) break found;
            if (found.offset > offset) return error.InputChangedDuringCheck;
        };
        var kinds: u8 = 0;
        while (next) |same| {
            if (same.key != at) break;
            const kind = Hashed.kindOf(same.value);
            const bytes = if (kind == overlap.Duplicates.KIND_IDENTIFIER) record.identifier else record.sequence;
            if (Hashed.key(kind, bytes) != same.value) return error.InputChangedDuringCheck;
            kinds |= kind;
            next = try reader.next();
        }
        try checker.duplicates.addAt(at, kinds, "", record.identifier, record.sequence);
    }
}

/// The second read's buffer, and standard input's copy buffer.
const SECOND_READ_BYTES = 64 << 10;

/// Reads every input to the end, leniently, and writes the `zpx.check-report.v4` document to
/// `writer`; returns whether no record is malformed. `extra_tags` are prefixes looked for besides
/// the common tags, and `decoy_tag` the declared tag that puts records on the decoy side;
/// `analysis`, when set, takes every record for the peptide section. Duplicates spill to
/// `scratch`. When the check stops in an input,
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
    // Hash on the first read, confirm the candidates on the second. Standard input is copied to
    // the scratch first, so that it reads twice like a path.
    checker.hashed = Hashed.init(allocator, scratch);
    checker.duplicates.names.capacity = Hashed.EXACT_BUFFER_BYTES;
    checker.duplicates.sequences.capacity = Hashed.EXACT_BUFFER_BYTES;
    var copy: ?spill.Log = null;
    defer if (copy) |*log| log.deinit();
    for (job_inputs.items(), 0..) |input, index| {
        if (!std.mem.eql(u8, input.path, "-")) continue;
        copy = try spill.Log.init(allocator, scratch, SECOND_READ_BYTES);
        try copyStandardInput(allocator, io, @intCast(index), &copy.?, failure);
    }
    const copied: ?*const spill.Log = if (copy) |*log| log else null;
    const buffer = try allocator.alloc(u8, SECOND_READ_BYTES);
    defer allocator.free(buffer);
    var counts: [inputs.MAX_INPUTS]InputCounts = undefined;
    for (job_inputs.items(), 0..) |input, index| {
        counts[index] = .{ .path = input.path, .role = input.role };
        var source: Source = .{};
        try source.open(io, job_inputs, @intCast(index), copied, buffer, failure);
        defer source.close(io);
        var reader = fasta.Reader.init(allocator, source.interface(), @intCast(index), .{ .lenient = &checker.issues });
        defer reader.deinit();
        checker.readInput(&reader, &counts[index]) catch |err| {
            if (reader.failure()) |location| failure.* = .{ .input = index, .line = location.line, .column = location.column, .byte = location.byte, .cause = source.cause() };
            return err;
        };
    }
    {
        var candidates = spill.PairSorter.init(allocator, scratch);
        defer candidates.deinit();
        try checker.hashed.?.collect(&candidates);
        try confirmCandidates(allocator, io, job_inputs, &checker, &candidates, copied, failure);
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
    peptides: ?overlap.Peptides = null,

    pub fn deinit(self: *Report, allocator: std.mem.Allocator) void {
        self.duplicates.deinit(allocator);
    }

    pub fn valid(self: *const Report) bool {
        return self.checker.issues.total() == 0;
    }
};

/// Writes the `zpx.check-report.v4` document: the set definition the peptides are counted
/// under, null without one, then the settings, the inputs, and the sections.
pub fn writeReport(writer: *std.Io.Writer, report: *const Report) std.Io.Writer.Error!void {
    const checker = report.checker;
    const ReportInput = struct { path: []const u8, role: []const u8, byte_order_mark: bool, records: usize, residues: usize, empty_records: usize, shortest: ?usize, longest: usize };
    var listed: [inputs.MAX_INPUTS]ReportInput = undefined;
    for (report.inputs, 0..) |input, index| listed[index] = .{
        .path = input.path,
        .role = @tagName(input.role),
        .byte_order_mark = input.byte_order_mark,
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

    try std.json.Stringify.value(.{
        .schema = "zpx.check-report.v4",
        .definition = if (checker.analysis) |analysis| @as(?*const Definition, analysis.definition()) else null,
        .settings = .{ .decoy_tag = checker.decoy_tag },
        .inputs = listed[0..report.inputs.len],
        .roles = .{
            .target = RoleCounts{ .records = checker.role_records.get(.target), .residues = checker.role_residues.get(.target) },
            .contaminant = RoleCounts{ .records = checker.role_records.get(.contaminant), .residues = checker.role_residues.get(.contaminant) },
            .entrapment = RoleCounts{ .records = checker.role_records.get(.entrapment), .residues = checker.role_residues.get(.entrapment) },
            .decoy = RoleCounts{ .records = checker.role_records.get(.decoy), .residues = checker.role_residues.get(.decoy) },
        },
        .residues = LetterCounts("ABCDEFGHIJKLMNOPQRSTUVWXYZ"){ .counts = &checker.residues },
        .records_with = LetterCounts(RARE_LETTERS){ .counts = &checker.records_with },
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
        .peptides = report.peptides,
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
