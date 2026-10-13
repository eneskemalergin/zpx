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
};

pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    decoys: usize = 0,
    tagged: usize = 0,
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

/// Reads every record of `reader` and writes what `pass` asks for. `failed_record` receives the
/// zero-based number of a record that stops the job.
pub fn writeReader(
    decoyer: *Decoyer,
    reader: *fasta.Reader,
    pass: Pass,
    writer: *std.Io.Writer,
    failed_record: ?*usize,
) !Counts {
    const options = decoyer.options;
    var counts: Counts = .{};
    while (try reader.next()) |record| {
        counts.records += 1;
        counts.residues = std.math.add(usize, counts.residues, record.sequence.len) catch return error.CountOverflow;
        if (std.mem.startsWith(u8, record.identifier, options.tag)) {
            if (options.tagged == .fail) {
                if (failed_record) |slot| slot.* = record.ordinal;
                return error.TaggedInput;
            }
            counts.tagged += 1;
            if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
            continue;
        }
        if (pass != .decoys) try fasta.writeRecord(writer, "", record, record.sequence);
        if (pass != .targets) {
            try fasta.writeRecord(writer, options.tag, record, try decoyer.apply(record));
            counts.decoys += 1;
        }
    }
    return counts;
}

/// The `zpx.decoy-report.v1` document: the request and the counts of the pass that read every
/// record. It holds nothing about time or host, so equal runs give equal reports.
pub fn writeReport(writer: *std.Io.Writer, input: []const u8, options: Options, order: Order, counts: Counts) std.Io.Writer.Error!void {
    try std.json.Stringify.value(.{
        .schema = "zpx.decoy-report.v1",
        .input = input,
        .method = @tagName(options.method),
        .rule = if (options.method.usesRule()) options.profile.?.canonical_id else null,
        .seed = if (options.method.usesSeed()) options.seed else null,
        .keep_initiator = options.method.usesInitiator() and options.keep_initiator,
        .tag = options.tag,
        .order = @tagName(order),
        .tagged = @tagName(options.tagged),
        .records = counts.records,
        .residues = counts.residues,
        .decoys = counts.decoys,
        .tagged_records = counts.tagged,
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}
