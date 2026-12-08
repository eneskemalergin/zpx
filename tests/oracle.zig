//! Plain oracles the suites compare the product with: the cleavage sites of a sequence, bond by
//! bond, and the peptidoforms of a peptide, slot by slot, with their ProForma text and masses.
//! They read the values a rule and a modification plan hold (residue sets, residue masses) and
//! share no product code beyond them: no site finder, no placer, no renderer, and no mass kernel.
//! A modification's text, delta, sites, and cap are inputs the caller states, so the oracle never
//! parses a declaration. A mass is the plain sum of its residues, water, and deltas. `forms`
//! allocates its results from the allocator given, and nothing is freed one by one, so pass an
//! arena.
//! A document position is checked on the bytes alone: a field error's position must sit on the
//! quoted key its path ends with, or on a value for an index; none is given only when the key is
//! nowhere in the document or the path was cut short.

const std = @import("std");

const definition = @import("zpx").definition;
const fasta = @import("zpx").fasta;
const mass = @import("zpx").mass;
const mods = @import("zpx").mods;
const rules = @import("zpx").rules;

// --- Sites ---

pub fn sites(rule: rules.Rule, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var bond: usize = 1;
    while (bond < sequence.len) : (bond += 1) {
        const site = switch (rule) {
            .no_cleavage => false,
            .pockets => |pockets| switch (pockets.direction) {
                .after => setHas(pockets.cut, sequence[bond - 1]) and !setHas(pockets.restrict, sequence[bond]),
                .before => setHas(pockets.cut, sequence[bond]) and !setHas(pockets.restrict, sequence[bond]),
            },
            .context => |context| contextCuts(context, sequence, bond),
        };
        if (site) {
            out[count] = bond;
            count += 1;
        }
    }
    return count;
}

fn contextCuts(rule: rules.ContextRule, sequence: []const u8, bond: usize) bool {
    for (rule.reject) |pattern| {
        if (patternMatches(pattern, sequence, bond)) return false;
    }
    alternatives: for (rule.alternatives) |alternative| {
        if (!patternMatches(alternative.match, sequence, bond)) continue;
        for (alternative.reject) |pattern| {
            if (patternMatches(pattern, sequence, bond)) continue :alternatives;
        }
        return true;
    }
    return false;
}

fn patternMatches(pattern: rules.Pattern, sequence: []const u8, bond: usize) bool {
    if (pattern.before.len > bond or pattern.after.len > sequence.len - bond) return false;
    if (pattern.anchor == .start and pattern.before.len != bond) return false;
    for (pattern.before, 0..) |set, distance| {
        if (!setHas(set, sequence[bond - 1 - distance])) return false;
    }
    for (pattern.after, 0..) |set, distance| {
        if (!setHas(set, sequence[bond + distance])) return false;
    }
    return true;
}

pub fn setHas(set: fasta.Set, byte: u8) bool {
    if (byte < 'A' or byte > 'Z') return false;
    return (set.bits >> @intCast(byte - 64)) & 1 == 1;
}

// --- Peptidoforms ---

pub const Form = struct { text: []const u8, mass: i128, key: []const u32, slots: []const mass.Delta = &.{} };

pub const Position = enum { anywhere, n_term, c_term, protein_n_term, protein_c_term };

pub const Target = struct { residue: ?u8 = null, position: Position };

pub const Declaration = struct { text: []const u8, delta: mass.Delta, sites: []const Target, cap: ?u8 = null };

fn matches(target: Target, slot: usize, peptide: []const u8, protein_n: bool, protein_c: bool) bool {
    const len = peptide.len;
    if (slot == 0) return target.residue == null and (target.position == .n_term or (target.position == .protein_n_term and protein_n));
    if (slot == len + 1) return target.residue == null and (target.position == .c_term or (target.position == .protein_c_term and protein_c));
    if (target.residue != peptide[slot - 1]) return false;
    return switch (target.position) {
        .anywhere => true,
        .n_term => slot == 1,
        .protein_n_term => slot == 1 and protein_n,
        .c_term => slot == len,
        .protein_c_term => slot == len and protein_c,
    };
}

pub fn forms(
    allocator: std.mem.Allocator,
    residues: *const mass.Residues,
    fixed: []const Declaration,
    variable: []const Declaration,
    limit: usize,
    peptide: []const u8,
    protein_n: bool,
    protein_c: bool,
) ![]Form {
    const slots = peptide.len + 2;
    const fixed_at = try allocator.alloc(?usize, slots);
    const options = try allocator.alloc(std.ArrayList(usize), slots);
    for (0..slots) |slot| {
        fixed_at[slot] = null;
        options[slot] = .empty;
        for (fixed, 0..) |declaration, id| {
            for (declaration.sites) |target| {
                if (matches(target, slot, peptide, protein_n, protein_c)) fixed_at[slot] = id;
            }
        }
        for (variable, 0..) |declaration, id| {
            for (declaration.sites) |target| {
                if (matches(target, slot, peptide, protein_n, protein_c)) {
                    try options[slot].append(allocator, id);
                    break;
                }
            }
        }
    }
    var result: std.ArrayList(Form) = .empty;
    const choice = try allocator.alloc(?usize, slots);
    @memset(choice, null);
    try enumerate(allocator, &result, residues, fixed, variable, limit, peptide, fixed_at, options, choice, 0, 0);
    var kept: usize = 0;
    for (result.items) |form| {
        var counts: [mods.MAX_DECLARATIONS]usize = @splat(0);
        for (form.key) |key| counts[key % 64] += 1;
        const within = for (variable, 0..) |declaration, id| {
            if (declaration.cap) |cap| if (counts[id] > cap) break false;
        } else true;
        if (within) {
            result.items[kept] = form;
            kept += 1;
        }
    }
    result.items.len = kept;
    std.mem.sort(Form, result.items, {}, struct {
        fn less(_: void, a: Form, b: Form) bool {
            return std.mem.order(u32, a.key, b.key) == .lt;
        }
    }.less);
    return result.items;
}

fn enumerate(
    allocator: std.mem.Allocator,
    result: *std.ArrayList(Form),
    residues: *const mass.Residues,
    fixed: []const Declaration,
    variable: []const Declaration,
    limit: usize,
    peptide: []const u8,
    fixed_at: []const ?usize,
    options: []const std.ArrayList(usize),
    choice: []?usize,
    slot: usize,
    used: usize,
) !void {
    if (slot == choice.len) {
        var text: std.ArrayList(u8) = .empty;
        var key: std.ArrayList(u32) = .empty;
        var total: i128 = mass.WATER;
        const slots = try allocator.alloc(mass.Delta, choice.len);
        for (slots, 0..) |*slot_mass, at| {
            slot_mass.* = if (at == 0 or at == choice.len - 1) 0 else @intCast(residues.of(peptide[at - 1]));
            const term: ?[]const u8 = if (choice[at]) |id| blk: {
                slot_mass.* += variable[id].delta;
                try key.append(allocator, @intCast(at * 64 + id));
                break :blk variable[id].text;
            } else if (fixed_at[at]) |id| blk: {
                slot_mass.* += fixed[id].delta;
                break :blk fixed[id].text;
            } else null;
            total += slot_mass.*;
            if (at == 0) {
                if (term) |t| try text.print(allocator, "[{s}]-", .{t});
            } else if (at == choice.len - 1) {
                if (term) |t| try text.print(allocator, "-[{s}]", .{t});
            } else {
                try text.append(allocator, peptide[at - 1]);
                if (term) |t| try text.print(allocator, "[{s}]", .{t});
            }
        }
        try result.append(allocator, .{ .text = text.items, .mass = total, .key = key.items, .slots = slots });
        return;
    }
    try enumerate(allocator, result, residues, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used);
    if (used == limit) return;
    for (options[slot].items) |id| {
        choice[slot] = id;
        try enumerate(allocator, result, residues, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used + 1);
        choice[slot] = null;
    }
}

// --- Document positions ---

pub fn expectFieldPosition(document: []const u8, diagnostic: *const definition.Diagnostic) !void {
    const field = diagnostic.field orelse return;
    const path = field.slice();
    const at = diagnostic.position orelse {
        if (field.truncated or std.mem.eql(u8, path, "$")) return std.testing.expect(field.truncated);
        if (std.mem.endsWith(u8, path, "]") and path[path.len - 2] != '"') return error.IndexWithoutPosition;
        var quoted: [160]u8 = undefined;
        const key = try quotedKey(path, &quoted);
        var from: usize = 0;
        while (std.mem.indexOfPos(u8, document, from, key)) |found| : (from = found + 1) {
            const after = std.mem.trimStart(u8, document[found + key.len ..], " \t\r\n");
            if (after.len > 0 and after[0] == ':') return error.KeyInDocumentWithoutPosition;
        }
        return;
    };
    const offset = try offsetOf(document, at);
    if (std.mem.eql(u8, path, "$")) {
        return std.testing.expectEqual(document.len - std.mem.trimStart(u8, document, " \t\r\n").len, offset);
    }
    if (std.mem.endsWith(u8, path, "]") and path[path.len - 2] != '"') {
        return std.testing.expect(std.mem.indexOfScalar(u8, "{[\"-0123456789tfn", document[offset]) != null);
    }
    var quoted: [160]u8 = undefined;
    const key = try quotedKey(path, &quoted);
    try std.testing.expect(std.mem.startsWith(u8, document[offset..], key));
    const after = std.mem.trimStart(u8, document[offset + key.len ..], " \t\r\n");
    try std.testing.expect(after.len > 0 and after[0] == ':');
}

fn quotedKey(path: []const u8, buffer: []u8) ![]const u8 {
    if (std.mem.endsWith(u8, path, "\"]")) {
        var open: ?usize = null;
        var at: usize = 0;
        while (at < path.len) : (at += 1) {
            if (path[at] != '[' or at + 1 == path.len or path[at + 1] != '"') continue;
            open = at;
            at += 2;
            while (at < path.len and path[at] != '"') : (at += 1) {
                if (path[at] == '\\') at += 1;
            }
            at += 1;
        }
        const start = open orelse return error.InvalidPath;
        return path[start + 1 .. path.len - 1];
    }
    const start = if (std.mem.lastIndexOfAny(u8, path, ".]")) |end| end + 1 else 0;
    return std.fmt.bufPrint(buffer, "\"{s}\"", .{path[start..]});
}

fn offsetOf(document: []const u8, at: anytype) !usize {
    var line: u64 = 1;
    var start: usize = 0;
    while (line < at.line) : (line += 1) start = (std.mem.indexOfScalarPos(u8, document, start, '\n') orelse return error.LineOutsideDocument) + 1;
    const offset = start + at.column - 1;
    if (offset >= document.len) return error.ColumnOutsideDocument;
    return offset;
}
