//! The decoy job: writes target and decoy protein records, one protein at a time, by one named
//! method.

const std = @import("std");

const cleavage = @import("cleavage");
const fasta = @import("fasta");
const identity = @import("identity");
pub const overlap = @import("overlap.zig");
const random = @import("random");
const residue = @import("residue");
const rules = @import("rules");
const transform = @import("transform");

pub const Method = enum {
    reverse,
    @"reverse-switch",
    @"pseudo-reverse",
    shuffle,

    /// Whether the method needs a cleavage rule.
    pub fn usesRule(self: Method) bool {
        return self == .@"reverse-switch" or self == .@"pseudo-reverse";
    }

    /// Whether the method draws from a seeded generator.
    pub fn usesSeed(self: Method) bool {
        return self == .shuffle;
    }

    /// Whether the method can keep a leading M in place.
    pub fn usesInitiator(self: Method) bool {
        return self == .reverse or self == .shuffle;
    }
};

pub const Order = enum {
    /// Each target, then its decoy: one pass.
    interleaved,
    /// Every target, then every decoy: two passes over the input.
    @"targets-first",
    /// The decoys alone.
    @"decoys-only",
};

/// What happens to an input record whose identifier already starts with the tag.
pub const Tagged = enum {
    /// The job fails: decoying a database that already holds decoys is almost always a mistake.
    fail,
    /// The record is written as a target and never decoyed again; `decoys-only` leaves it out.
    pass,
};

pub const Options = struct {
    method: Method = .reverse,
    /// Required by methods that use a rule; ignored by the others.
    profile: ?rules.Profile = null,
    /// Used by methods that draw from a generator.
    seed: u64 = 0,
    keep_initiator: bool = false,
    tag: []const u8 = "rev_",
    tagged: Tagged = .fail,
    /// Whether contaminant records get decoys.
    contaminant_decoys: bool = true,
    /// Entrapment proteins generated per target record; 0 generates none. Needs `profile`.
    entrapment_copies: u8 = 0,
    entrapment_tag: []const u8 = "entrap_",
};

/// The most entrapment copies per target.
pub const max_entrapment_copies = 16;

/// The role an input is declared with.
pub const InputRole = enum {
    target,
    contaminant,
    /// A foreign proteome known to be absent from the sample.
    entrapment,
    /// A database that already holds decoys: written as decoys, never transformed.
    decoy,

    /// Where the role's records are counted.
    pub fn counted(self: InputRole) Role {
        return switch (self) {
            .target => .targets,
            .contaminant => .contaminants,
            .entrapment => .entrapment,
            .decoy => .decoy_inputs,
        };
    }

    /// The overlap group of the role's records.
    pub fn group(self: InputRole) overlap.Group {
        return switch (self) {
            .target => .targets,
            .contaminant => .contaminants,
            .entrapment => .entrapment,
            .decoy => .decoys,
        };
    }
};

/// The report's record groups.
pub const Role = enum { targets, contaminants, entrapment, generated_entrapment, decoy_inputs };

pub const RoleCounts = struct {
    records: usize = 0,
    residues: usize = 0,
    /// Decoys written for the role's records.
    decoys: usize = 0,
};

pub const EntrapmentCounts = struct {
    /// Pieces of generated entrapment proteins.
    pieces: usize = 0,
    /// Pieces shuffled again because a shuffle equaled a target-side piece.
    pieces_reshuffled: usize = 0,
    /// Pieces left as the target's because every shuffle did.
    pieces_kept: usize = 0,
};

pub const Counts = struct {
    roles: std.enums.EnumArray(Role, RoleCounts) = .initFill(.{}),
    /// Already-tagged target-side records passed through with `Tagged.pass`.
    tagged: usize = 0,
    entrapment: EntrapmentCounts = .{},

    fn add(self: *Counts, role: Role, residues: usize) error{CounterOverflow}!void {
        const counts = self.roles.getPtr(role);
        counts.records += 1;
        counts.residues = std.math.add(usize, counts.residues, residues) catch return error.CounterOverflow;
    }
};

/// Which records one pass over the input writes.
pub const Pass = enum {
    interleaved,
    targets,
    decoys,
};

/// Where a rule's cleavage residues sit and which residues they are: what `reverse-switch` and
/// `pseudo-reverse` need from a rule.
pub const Cleavage = struct {
    side: transform.Side,
    residues: residue.Set,
};

/// A residue-set rule's direction and cut residues, without its restriction. For a context rule,
/// an accepted alternative points to the side of the bond it constrains more narrowly next to the
/// bond (an unconstrained side is the widest): chymotrypsin's F, W, or Y before the bond rather
/// than any residue but P after it. Alternatives that constrain both sides equally (trypsin's
/// W-K|P) do not point. Every other alternative must point to the same side, at least one must,
/// and every alternative must constrain that side; the residues are the union of those sets. A
/// rule that never cuts has no residues.
pub fn cleavageOf(rule: rules.Rule) ?Cleavage {
    return switch (rule) {
        .residue => |set_rule| .{ .side = set_rule.direction, .residues = set_rule.cut },
        .no_cleavage => .{ .side = .after, .residues = .{} },
        .context => |context| {
            var side: ?transform.Side = null;
            for (context.alternatives) |alternative| {
                const before = nearestWidth(alternative.match.before);
                const after = nearestWidth(alternative.match.after);
                if (before == after) continue;
                const this_side: transform.Side = if (before < after) .after else .before;
                if (side != null and side.? != this_side) return null;
                side = this_side;
            }
            const chosen = side orelse return null;
            var residues: residue.Set = .{};
            for (context.alternatives) |alternative| {
                const sets = if (chosen == .after) alternative.match.before else alternative.match.after;
                if (sets.len == 0) return null;
                for (&residues.words, sets[0].words) |*word, add| word.* |= add;
            }
            return .{ .side = chosen, .residues = residues };
        },
    };
}

/// How many letters the set next to the bond admits; more than any set when there is none.
fn nearestWidth(sets: []const residue.Set) usize {
    if (sets.len == 0) return residue.letters.len + 1;
    var width: usize = 0;
    for (residue.letters) |letter| width += @intFromBool(sets[0].contains(letter));
    return width;
}

/// Makes each record's decoy. Holds the decoy and the rule's sites for the longest protein so far.
pub const Decoyer = struct {
    allocator: std.mem.Allocator,
    options: Options,
    cleavage: Cleavage = .{ .side = .after, .residues = .{} },
    cut: transform.Cut = .init(.{}),
    finder: cleavage.SiteFinder = .init(.no_cleavage),
    out: std.ArrayList(u8) = .empty,
    boundaries: std.ArrayList(usize) = .empty,

    pub fn init(allocator: std.mem.Allocator, options: Options) error{ MissingDecoyRule, RuleWithoutCleavageSide, InvalidTag }!Decoyer {
        try checkTag(options.tag);
        var self = Decoyer{ .allocator = allocator, .options = options };
        if (options.method.usesRule()) {
            const profile = options.profile orelse return error.MissingDecoyRule;
            self.cleavage = cleavageOf(profile.rule) orelse return error.RuleWithoutCleavageSide;
            self.cut = .init(self.cleavage.residues);
            self.finder = .init(profile.rule);
        }
        return self;
    }

    pub fn deinit(self: *Decoyer) void {
        self.out.deinit(self.allocator);
        self.boundaries.deinit(self.allocator);
    }

    /// The decoy of `record`, valid until the next call.
    pub fn apply(self: *Decoyer, record: fasta.ProteinRecord) ![]const u8 {
        const sequence = record.sequence;
        // The transforms' room past the decoy lets them write 32 bytes at a time.
        try self.out.resize(self.allocator, std.math.add(usize, sequence.len, transform.room) catch return error.InputTooLarge);
        const out = self.out.items;
        switch (self.options.method) {
            .reverse => transform.reverse(out, sequence, self.options.keep_initiator),
            .@"reverse-switch" => transform.reverseSwitch(out, sequence, &self.cut, self.cleavage.side),
            .@"pseudo-reverse" => transform.pseudoReverse(out, sequence, try self.finder.boundaries(self.allocator, &self.boundaries, sequence), self.cleavage.side),
            .shuffle => transform.shuffle(out, sequence, self.options.keep_initiator, random.contentSeed(self.options.seed, &.{ record.identifier, sequence })),
        }
        return out[0..sequence.len];
    }
};

/// Generates shuffled-peptide entrapment proteins: each target is cut at the rule's sites, and each
/// piece is shuffled within the rule's letter classes (`transform.Classes`), so the entrapment
/// protein keeps the target's sites, piece lengths, and composition. A piece of at least
/// `checked_len` residues whose shuffle equals a target-side piece under I = L is shuffled again,
/// up to `attempts` times, and then left as the target's piece.
pub const Entrapper = struct {
    allocator: std.mem.Allocator,
    finder: cleavage.SiteFinder,
    classes: transform.Classes,
    seed: u64,
    /// Target-side pieces of at least `checked_len` residues, for the collision check.
    store: identity.Store,
    pieces: std.ArrayList(identity.Span) = .empty,
    index: ?identity.Index = null,
    sites: std.ArrayList(usize) = .empty,
    positions: std.ArrayList(u32) = .empty,
    out: std.ArrayList(u8) = .empty,

    pub const checked_len = 5;
    pub const attempts = 20;

    pub fn init(allocator: std.mem.Allocator, rule: rules.Rule, seed: u64) Entrapper {
        return .{
            .allocator = allocator,
            .finder = .init(rule),
            .classes = .init(rule),
            .seed = seed,
            .store = .init(allocator),
        };
    }

    pub fn deinit(self: *Entrapper) void {
        if (self.index) |*index| index.deinit();
        self.store.deinit();
        self.pieces.deinit(self.allocator);
        self.sites.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.out.deinit(self.allocator);
    }

    /// Adds a target-side protein's pieces to the collision index. Every target-side protein comes
    /// before the first `make`, which builds the index over the store.
    pub fn addTargetSide(self: *Entrapper, sequence: []const u8) !void {
        if (self.index != null) return error.TargetSideAfterEntrapment;
        const sites = try self.findSites(sequence);
        const offset = try self.store.append(sequence);
        var start: usize = 0;
        for (sites) |end| {
            if (end - start >= checked_len) {
                try self.pieces.append(self.allocator, .{ .offset = @intCast(offset + start), .len = @intCast(end - start) });
            }
            start = end;
        }
    }

    fn finishIndex(self: *Entrapper) !void {
        var set = try identity.PeptideSet.init(self.allocator, self.store.residues.items, self.pieces.items, .il);
        defer set.deinit();
        self.pieces.clearAndFree(self.allocator);
        self.index = try identity.Index.init(self.allocator, &set);
    }

    /// The entrapment protein of copy `copy` (1 based) of `record`, valid until the next call.
    pub fn make(self: *Entrapper, record: fasta.ProteinRecord, copy: u8, counts: *EntrapmentCounts) ![]const u8 {
        if (self.index == null) try self.finishIndex();
        const index = &self.index.?;
        const sequence = record.sequence;
        const sites = try self.findSites(sequence);
        try self.out.resize(self.allocator, sequence.len);
        try self.positions.resize(self.allocator, sequence.len);
        const out = self.out.items;
        @memcpy(out, sequence);
        const copy_part = [_]u8{copy};
        var generator = random.Generator.init(random.contentSeed(self.seed, &.{ "entrapment", &copy_part, record.identifier, sequence }));
        var start: usize = 0;
        for (sites) |end| {
            const piece = out[start..end];
            counts.pieces += 1;
            var tries: usize = 0;
            while (true) {
                transform.shuffleWithinClasses(piece, &self.classes, &generator, self.positions.items);
                if (piece.len < checked_len or !index.contains(piece)) break;
                tries += 1;
                if (tries == attempts) {
                    @memcpy(piece, sequence[start..end]);
                    counts.pieces_kept += 1;
                    break;
                }
            }
            if (tries > 0) counts.pieces_reshuffled += 1;
            start = end;
        }
        return out;
    }

    /// The ends of `sequence`'s pieces: its sites, then its length (none for an empty protein).
    fn findSites(self: *Entrapper, sequence: []const u8) ![]const usize {
        const boundaries = try self.finder.boundaries(self.allocator, &self.sites, sequence);
        return if (sequence.len == 0) boundaries[0..0] else boundaries[1..];
    }
};

/// The longest tag.
pub const max_tag_len = 64;

/// A tag must be nonempty, at most `max_tag_len` bytes, and fit in an identifier: no space, tab,
/// or control byte.
pub fn checkTag(tag: []const u8) error{InvalidTag}!void {
    if (tag.len == 0 or tag.len > max_tag_len) return error.InvalidTag;
    for (tag) |byte| {
        if (byte <= 0x20 or byte == 0x7f) return error.InvalidTag;
    }
}

/// Where a pass writes: the records, their counts, and, with an overlap request, the analysis.
pub const Output = struct {
    writer: *std.Io.Writer,
    counts: *Counts,
    analysis: ?*overlap.Analysis = null,

    fn analyze(self: Output, group: overlap.Group, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.analysis) |analysis| try analysis.add(group, prefix, identifier, sequence);
    }
};

/// Reads every record of a target, contaminant, or entrapment input and writes what `pass` asks
/// for. Counts and the analysis are kept by the passes that write decoys, which read every
/// record. `failed_record` receives the zero-based number of a record that stops the job.
pub fn writeReader(
    decoyer: *Decoyer,
    entrapper: ?*Entrapper,
    reader: *fasta.Reader,
    role: InputRole,
    pass: Pass,
    output: Output,
    failed_record: ?*usize,
) !void {
    std.debug.assert(role != .decoy);
    const options = decoyer.options;
    const writer = output.writer;
    const counts = output.counts;
    const counting = pass != .targets;
    const decoyed = role != .contaminant or options.contaminant_decoys;
    const group = role.group();
    while (try reader.next()) |record| {
        if (counting) try counts.add(role.counted(), record.sequence.len);
        if (std.mem.startsWith(u8, record.identifier, options.tag)) {
            if (options.tagged == .fail) {
                if (failed_record) |slot| slot.* = record.ordinal;
                return error.TaggedInput;
            }
            // Its tag makes it a decoy to an engine.
            if (counting) {
                counts.tagged += 1;
                try output.analyze(.decoys, "", record.identifier, record.sequence);
            }
            if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
            continue;
        }
        if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
        if (counting) try output.analyze(group, "", record.identifier, record.sequence);
        if (counting and decoyed) {
            const decoy = try decoyer.apply(record);
            try fasta.writeRecord(writer, options.tag, record, decoy);
            try output.analyze(.decoys, options.tag, record.identifier, decoy);
            counts.roles.getPtr(role.counted()).decoys += 1;
        }
        if (role == .target) {
            if (entrapper) |generator| try writeEntrapment(decoyer, generator, record, pass, output);
        }
    }
}

/// Writes the entrapment copies of one target record and their decoys, after the target.
fn writeEntrapment(decoyer: *Decoyer, entrapper: *Entrapper, record: fasta.ProteinRecord, pass: Pass, output: Output) !void {
    const options = decoyer.options;
    const counts = output.counts;
    const counting = pass != .targets;
    // Every pass makes the same proteins; only the counting pass counts their pieces.
    var discarded: EntrapmentCounts = .{};
    for (1..@as(usize, options.entrapment_copies) + 1) |copy| {
        // The copy's name (entrapment tag, copy number, `_`), then its decoy's (tag, copy's name).
        var name_buffer: [3 * max_tag_len + 8]u8 = undefined;
        const name = std.fmt.bufPrint(&name_buffer, "{s}{d}_", .{ options.entrapment_tag, copy }) catch unreachable;
        const sequence = try entrapper.make(record, @intCast(copy), if (counting) &counts.entrapment else &discarded);
        const entrapment = fasta.ProteinRecord{
            .source_id = record.source_id,
            .ordinal = record.ordinal,
            .identifier = record.identifier,
            .description = record.description,
            .sequence = sequence,
        };
        if (pass != .decoys) try fasta.writeRecord(output.writer, name, entrapment, sequence);
        if (counting) {
            try counts.add(.generated_entrapment, sequence.len);
            try output.analyze(.entrapment, name, record.identifier, sequence);
            const decoy_name = std.fmt.bufPrint(name_buffer[name.len..], "{s}{s}", .{ options.tag, name }) catch unreachable;
            const decoy = try decoyer.apply(entrapment);
            try fasta.writeRecord(output.writer, decoy_name, entrapment, decoy);
            try output.analyze(.decoys, decoy_name, record.identifier, decoy);
            counts.roles.getPtr(.generated_entrapment).decoys += 1;
        }
    }
}

/// Writes every record of a decoy input as a decoy: unchanged when its identifier starts with
/// `tag`, else with `tag` in front.
pub fn writeDecoyInput(reader: *fasta.Reader, tag: []const u8, output: Output) !void {
    while (try reader.next()) |record| {
        try output.counts.add(.decoy_inputs, record.sequence.len);
        const prefix = if (std.mem.startsWith(u8, record.identifier, tag)) "" else tag;
        try fasta.writeRecord(output.writer, prefix, record, record.sequence);
        try output.analyze(.decoys, prefix, record.identifier, record.sequence);
    }
}

/// One input file and its role.
pub const Input = struct {
    path: []const u8,
    role: InputRole,
};

/// How many of `inputs` read standard input (`-`).
pub fn standardInputs(inputs: []const Input) usize {
    var count: usize = 0;
    for (inputs) |input| count += @intFromBool(std.mem.eql(u8, input.path, "-"));
    return count;
}

/// One decoy job: how to make decoys, the order to write in, and the inputs.
pub const Job = struct {
    options: Options,
    order: Order = .interleaved,
    /// The inputs in reading order: targets, contaminants, entrapment, then decoy inputs.
    /// Standard input (`-`) appears at most once, and only in a job that reads it once: not with
    /// `targets-first` or entrapment generation.
    inputs: []const Input,
    /// Takes every written record, for the overlap section, when set; it counts duplicates
    /// (`overlap.Analysis.init` with `count_duplicates`).
    analysis: ?*overlap.Analysis = null,
};

pub const Result = struct {
    counts: Counts = .{},
    /// The overlap section, when the job has an analysis.
    overlap: ?overlap.Overlap = null,
};

/// Writes the target-decoy database of `job` to `writer`. Each input is read once per pass: once
/// for `interleaved` and `decoys-only`, twice for `targets-first`, and once more first to index
/// target-side pieces for entrapment generation. When the job stops in an input, `failure` says
/// which and where.
pub fn run(allocator: std.mem.Allocator, io: std.Io, job: Job, writer: *std.Io.Writer, failure: *fasta.Failure) !Result {
    // The report names every input, and the overlap section counts duplicates.
    if (job.inputs.len > max_report_inputs) return error.TooManyInputs;
    if (job.options.entrapment_copies > max_entrapment_copies) return error.InvalidEntrapmentCopies;
    // Standard input can be read once, and only by a single pass.
    const stdin_inputs = standardInputs(job.inputs);
    if (stdin_inputs > 0 and job.order == .@"targets-first") return error.TargetsFirstFromStdin;
    if (stdin_inputs > 0 and job.options.entrapment_copies > 0) return error.EntrapmentFromStdin;
    if (stdin_inputs > 1) return error.RepeatedStandardInput;
    if (job.analysis) |analysis| {
        if (analysis.duplicates == null) return error.AnalysisWithoutDuplicates;
    }
    var decoyer = try Decoyer.init(allocator, job.options);
    defer decoyer.deinit();

    var entrapper: ?Entrapper = null;
    defer if (entrapper) |*generator| generator.deinit();
    if (job.options.entrapment_copies > 0) {
        try checkTag(job.options.entrapment_tag);
        const profile = job.options.profile orelse return error.MissingDecoyRule;
        entrapper = Entrapper.init(allocator, profile.rule, job.options.seed);
        // A first pass indexes every target-side piece, which entrapment pieces must not equal.
        for (job.inputs, 0..) |input, index| {
            if (input.role == .decoy) continue;
            var reader = try fasta.openInput(allocator, io, input.path, index, failure);
            defer reader.deinit();
            while (reader.next() catch |err| {
                reader.recordFailure(index, failure);
                return err;
            }) |record| try entrapper.?.addTargetSide(record.sequence);
        }
    }

    var result: Result = .{};
    const output = Output{ .writer = writer, .counts = &result.counts, .analysis = job.analysis };
    const passes: []const Pass = switch (job.order) {
        .interleaved => &.{.interleaved},
        .@"targets-first" => &.{ .targets, .decoys },
        .@"decoys-only" => &.{.decoys},
    };
    for (passes) |pass| {
        for (job.inputs, 0..) |input, index| {
            if (input.role == .decoy) continue;
            var reader = try fasta.openInput(allocator, io, input.path, index, failure);
            defer reader.deinit();
            var failed_record: usize = 0;
            writeReader(&decoyer, if (entrapper) |*generator| generator else null, &reader, input.role, pass, output, &failed_record) catch |err| {
                if (err == error.TaggedInput) failure.* = .{ .input = index, .record = failed_record };
                reader.recordFailure(index, failure);
                return err;
            };
        }
    }
    for (job.inputs, 0..) |input, index| {
        if (input.role != .decoy) continue;
        var reader = try fasta.openInput(allocator, io, input.path, index, failure);
        defer reader.deinit();
        writeDecoyInput(&reader, job.options.tag, output) catch |err| {
            reader.recordFailure(index, failure);
            return err;
        };
    }
    if (job.analysis) |analysis| {
        result.overlap = try analysis.finish();
        result.overlap.?.duplicates = try analysis.duplicateCounts();
    }
    return result;
}

/// The `zpx.decoy-report.v2` document: the request and the counts of the passes that read every
/// record. It holds nothing about time or host, so equal runs give equal reports. The rule is
/// named when the method or entrapment generation uses it.
pub fn writeReport(writer: *std.Io.Writer, inputs: []const Input, options: Options, order: Order, counts: Counts, overlap_definition: ?[]const u8, found: ?overlap.Overlap) (std.Io.Writer.Error || error{MissingDecoyRule})!void {
    const uses_rule = options.method.usesRule() or options.entrapment_copies > 0;
    const rule = if (uses_rule) (options.profile orelse return error.MissingDecoyRule).canonical_id else null;
    const ReportInput = struct { path: []const u8, role: []const u8 };
    var listed: [max_report_inputs]ReportInput = undefined;
    for (inputs[0..@min(inputs.len, max_report_inputs)], 0..) |input, index| listed[index] = .{ .path = input.path, .role = @tagName(input.role) };
    try std.json.Stringify.value(.{
        .schema = "zpx.decoy-report.v2",
        .settings = .{
            .inputs = listed[0..@min(inputs.len, max_report_inputs)],
            .method = @tagName(options.method),
            .rule = rule,
            .seed = if (options.method.usesSeed() or options.entrapment_copies > 0) options.seed else null,
            .keep_initiator = options.method.usesInitiator() and options.keep_initiator,
            .tag = options.tag,
            .tagged = @tagName(options.tagged),
            .order = @tagName(order),
            .contaminant_decoys = options.contaminant_decoys,
            .entrapment_copies = options.entrapment_copies,
            .entrapment_tag = if (options.entrapment_copies > 0) options.entrapment_tag else null,
            .overlap = overlap_definition,
        },
        .roles = .{
            .targets = counts.roles.get(.targets),
            .contaminants = counts.roles.get(.contaminants),
            .entrapment = counts.roles.get(.entrapment),
            .generated_entrapment = counts.roles.get(.generated_entrapment),
            .decoy_inputs = counts.roles.get(.decoy_inputs),
        },
        .tagged_records = counts.tagged,
        .entrapment = if (options.entrapment_copies > 0) counts.entrapment else null,
        .overlap = found,
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

/// The most inputs a report lists; the command accepts no more.
pub const max_report_inputs = 64;
