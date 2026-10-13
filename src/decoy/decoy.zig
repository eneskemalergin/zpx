//! The decoy job: writes target and decoy protein records, one protein at a time, by one named
//! method.

const std = @import("std");

const cleavage = @import("cleavage");
const fasta = @import("fasta");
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
};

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
};

/// The report's record groups.
pub const Role = enum { targets, contaminants, entrapment, decoy_inputs };

pub const RoleCounts = struct {
    records: usize = 0,
    residues: usize = 0,
    /// Decoys written for the role's records.
    decoys: usize = 0,
};

pub const Counts = struct {
    roles: std.enums.EnumArray(Role, RoleCounts) = .initFill(.{}),
    /// Already-tagged target-side records passed through with `Tagged.pass`.
    tagged: usize = 0,

    fn add(self: *Counts, role: Role, residues: usize) error{CountOverflow}!void {
        const counts = self.roles.getPtr(role);
        counts.records += 1;
        counts.residues = std.math.add(usize, counts.residues, residues) catch return error.CountOverflow;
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
pub fn cleavageOf(rule: rules.CompiledRule) ?Cleavage {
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
            .@"pseudo-reverse" => {
                // Room for both ends and up to `len - 1` sites.
                try self.boundaries.resize(self.allocator, @max(std.math.add(usize, sequence.len, 1) catch return error.InputTooLarge, 2));
                const slots = self.boundaries.items;
                const sites = if (sequence.len == 0) 0 else self.finder.find(sequence, slots[1..]);
                slots[0] = 0;
                slots[sites + 1] = sequence.len;
                transform.pseudoReverse(out, sequence, slots[0 .. sites + 2], self.cleavage.side);
            },
            .shuffle => transform.shuffle(out, sequence, self.options.keep_initiator, random.contentSeed(self.options.seed, &.{ record.identifier, sequence })),
        }
        return out[0..sequence.len];
    }
};

/// A tag must be nonempty and fit in an identifier: no space, tab, or control byte.
pub fn checkTag(tag: []const u8) error{InvalidTag}!void {
    if (tag.len == 0) return error.InvalidTag;
    for (tag) |byte| {
        if (byte <= 0x20 or byte == 0x7f) return error.InvalidTag;
    }
}

/// Reads every record of a target, contaminant, or entrapment input and writes what `pass` asks
/// for. Counts are kept by the passes that write decoys, which read every record. `failed_record`
/// receives the zero-based number of a record that stops the job.
pub fn writeReader(
    decoyer: *Decoyer,
    reader: *fasta.Reader,
    role: InputRole,
    pass: Pass,
    writer: *std.Io.Writer,
    counts: *Counts,
    failed_record: ?*usize,
) !void {
    std.debug.assert(role != .decoy);
    const options = decoyer.options;
    const counting = pass != .targets;
    const decoyed = role != .contaminant or options.contaminant_decoys;
    while (try reader.next()) |record| {
        if (counting) try counts.add(role.counted(), record.sequence.len);
        if (std.mem.startsWith(u8, record.identifier, options.tag)) {
            if (options.tagged == .fail) {
                if (failed_record) |slot| slot.* = record.ordinal;
                return error.TaggedInput;
            }
            if (counting) counts.tagged += 1;
            if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
            continue;
        }
        if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
        if (counting and decoyed) {
            try fasta.writeRecord(writer, options.tag, record, try decoyer.apply(record));
            counts.roles.getPtr(role.counted()).decoys += 1;
        }
    }
}

/// Writes every record of a decoy input as a decoy: unchanged when its identifier starts with
/// `tag`, else with `tag` in front.
pub fn writeDecoyInput(reader: *fasta.Reader, tag: []const u8, writer: *std.Io.Writer, counts: *Counts) !void {
    while (try reader.next()) |record| {
        try counts.add(.decoy_inputs, record.sequence.len);
        const prefix = if (std.mem.startsWith(u8, record.identifier, tag)) "" else tag;
        try fasta.writeRecord(writer, prefix, record, record.sequence);
    }
}

/// One input file and its role.
pub const Input = struct {
    path: []const u8,
    role: InputRole,
};

/// The `zpx.decoy-report.v2` document: the request and the counts of the passes that read every
/// record. It holds nothing about time or host, so equal runs give equal reports.
pub fn writeReport(writer: *std.Io.Writer, inputs: []const Input, options: Options, order: Order, counts: Counts) std.Io.Writer.Error!void {
    const ReportInput = struct { path: []const u8, role: []const u8 };
    var listed: [max_report_inputs]ReportInput = undefined;
    for (inputs[0..@min(inputs.len, max_report_inputs)], 0..) |input, index| listed[index] = .{ .path = input.path, .role = @tagName(input.role) };
    try std.json.Stringify.value(.{
        .schema = "zpx.decoy-report.v2",
        .settings = .{
            .inputs = listed[0..@min(inputs.len, max_report_inputs)],
            .method = @tagName(options.method),
            .rule = if (options.method.usesRule()) options.profile.?.canonical_id else null,
            .seed = if (options.method.usesSeed()) options.seed else null,
            .keep_initiator = options.method.usesInitiator() and options.keep_initiator,
            .tag = options.tag,
            .tagged = @tagName(options.tagged),
            .order = @tagName(order),
            .contaminant_decoys = options.contaminant_decoys,
        },
        .roles = .{
            .targets = counts.roles.get(.targets),
            .contaminants = counts.roles.get(.contaminants),
            .entrapment = counts.roles.get(.entrapment),
            .decoy_inputs = counts.roles.get(.decoy_inputs),
        },
        .tagged_records = counts.tagged,
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

/// The most inputs a report lists; the command accepts no more.
pub const max_report_inputs = 64;
