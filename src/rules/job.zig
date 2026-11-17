//! The `zpx rules` job's listing and explanation: the catalog as a table, and one rule as its
//! compiled form, the sources it was checked against, and a definition's settings.

const std = @import("std");

const Definition = @import("definition").Definition;
const mass = @import("mass");
const mods = @import("mods");
const residue = @import("residue");
const rules = @import("rules");

/// Writes the catalog as TSV, one profile per row in catalog order: its name, the kind of its rule
/// as a rule file names it, its summary, and the names of its sources joined by `,`.
pub fn writeCatalog(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll("name\tkind\tsummary\tsources\n");
    for (rules.catalogIds()) |name| {
        const profile = rules.resolve(name) catch unreachable;
        try writer.print("{s}\t{s}\t{s}\t", .{ name, @tagName(profile.rule), profile.summary().? });
        const evidence = profile.definition.evidence;
        var written: usize = 0;
        for (evidence, 0..) |record, index| {
            // A source with several records for one profile is named once.
            for (evidence[0..index]) |earlier| {
                if (std.mem.eql(u8, earlier.source, record.source)) break;
            } else {
                if (written > 0) try writer.writeByte(',');
                try writer.writeAll(record.source);
                written += 1;
            }
        }
        try writer.writeByte('\n');
    }
}

/// Writes one rule as `key: value` lines: its name, its summary when it is a catalog profile, the
/// compiled rule, and one block per source it was checked against. With `settings`, the digestion
/// settings of a definition follow, every default written out.
pub fn writeExplanation(writer: *std.Io.Writer, profile: rules.Profile, settings: ?*const Definition) std.Io.Writer.Error!void {
    try writer.print("profile: {s}\n", .{profile.canonical_id});
    if (profile.summary()) |summary| try writer.print("summary: {s}\n", .{summary});
    try writer.writeAll("rule:\n");
    try writeRule(writer, profile.rule);
    try writer.writeAll("evidence:\n");
    for (profile.definition.evidence, 0..) |evidence, index| {
        try writer.print("  [{d}]\n", .{index});
        try writer.print("    class: {s}\n", .{@tagName(evidence.class)});
        try writer.print("    relation: {s}\n", .{@tagName(evidence.relation)});
        try writer.print("    source: {s}\n", .{evidence.source});
        try writer.print("    selector: {s}\n", .{evidence.selector});
        try writer.print("    revision: {s}\n", .{evidence.revision});
        try writer.print("    expression: {s}\n", .{evidence.expression});
        try writer.print("    note: {s}\n", .{evidence.note});
    }
    if (settings) |set| try writeSettings(writer, set);
}

/// Writes the digestion settings of a definition, every default made explicit.
fn writeSettings(writer: *std.Io.Writer, set: *const Definition) !void {
    try writer.writeAll("settings:\n");
    try writer.print("  specificity: {s}\n", .{@tagName(set.specificity)});
    if (set.specificity == .none) {
        try writer.writeAll("  missed: not applied\n");
    } else {
        try writer.print("  missed: {d}\n", .{set.missed});
    }
    if (set.length.max == std.math.maxInt(usize)) {
        try writer.print("  length: {d}:\n", .{set.length.min});
    } else {
        try writer.print("  length: {d}:{d}\n", .{ set.length.min, set.length.max });
    }
    try writer.print("  initiator_met: {}\n", .{set.initiator_met});
    try writer.print("  ambiguity: {s}\n", .{@tagName(set.ambiguity)});
    if (set.mass) |window| {
        try writer.writeAll("  mass: ");
        try mass.formatDaltons(window.min, writer);
        try writer.writeAll(":");
        if (window.max != std.math.maxInt(mass.Mass)) try mass.formatDaltons(window.max, writer);
        try writer.writeAll("\n");
    }
    const plan = &set.modifications;
    var texts: [2 * mods.MAX_DECLARATIONS][]const u8 = undefined;
    for (plan.declarationTexts(.fixed, &texts)) |text| try writer.print("  fixed: {s}\n", .{text});
    for (plan.declarationTexts(.variable, &texts)) |text| try writer.print("  variable: {s}\n", .{text});
    if (plan.hasVariable()) try writer.print("  max_variable: {d}\n", .{plan.max_variable});
    if (!plan.isEmpty()) try writer.print("  strict_sites: {}\n", .{plan.strict_sites});
    if (set.decoys) |decoys| try writer.print("  decoys: {s}, collisions {s}\n", .{ @tagName(decoys.method), @tagName(decoys.collisions) });
    if (set.identity) |policy| try writer.print("  identity: {s}\n", .{@tagName(policy)});
}

fn writeRule(writer: *std.Io.Writer, compiled: rules.Rule) !void {
    switch (compiled) {
        .pockets => |rule| {
            try writer.writeAll("  kind: pockets\n");
            try writer.print("  direction: {s}\n", .{@tagName(rule.direction)});
            try writer.writeAll("  cut: ");
            try writeByteSet(writer, rule.cut);
            try writer.writeByte('\n');
            try writer.writeAll("  restrict: ");
            try writeByteSet(writer, rule.restrict);
            try writer.writeByte('\n');
        },
        .context => |rule| {
            try writer.writeAll("  kind: context\n");
            for (rule.alternatives, 0..) |alternative, index| {
                try writePatternExplanation(writer, "accept", index, alternative.match);
                var label_buffer: [32]u8 = undefined;
                const label = std.fmt.bufPrint(&label_buffer, "accept[{d}].reject", .{index}) catch unreachable;
                for (alternative.reject, 0..) |pattern, reject_index| try writePatternExplanation(writer, label, reject_index, pattern);
            }
            for (rule.reject, 0..) |pattern, index| {
                try writePatternExplanation(writer, "reject", index, pattern);
            }
            try writer.writeAll(
                "  context order: nearest to the bond first on each side\n" ++
                    "  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]\n" ++
                    "  anchor=start requires before to reach the protein start\n" ++
                    "  rejection: local reject blocks its accept alternative; global reject blocks every alternative\n" ++
                    "  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it\n",
            );
        },
        .no_cleavage => try writer.writeAll("  kind: no_cleavage\n"),
    }
}

fn writePatternExplanation(
    writer: *std.Io.Writer,
    label: []const u8,
    index: usize,
    pattern: rules.Pattern,
) !void {
    try writer.print("  {s}[{d}]: before=", .{ label, index });
    try writeByteSetList(writer, pattern.before);
    try writer.writeAll(" after=");
    try writeByteSetList(writer, pattern.after);
    try writer.print(" anchor={s}\n", .{@tagName(pattern.anchor)});
}

fn writeByteSetList(writer: *std.Io.Writer, sets: []const residue.Set) !void {
    try writer.writeByte('[');
    for (sets, 0..) |set, index| {
        if (index > 0) try writer.writeByte(',');
        try writeByteSet(writer, set);
    }
    try writer.writeByte(']');
}

fn writeByteSet(writer: *std.Io.Writer, set: residue.Set) !void {
    try writer.writeByte('[');
    var byte: u8 = 'A';
    while (byte <= 'Z') : (byte += 1) {
        if (set.contains(byte)) try writer.writeByte(byte);
    }
    try writer.writeByte(']');
}

// --- Tests ---

/// The seven sources the catalog's evidence comes from.
const SOURCES = [_][]const u8{
    "Bioconductor cleaver",  "ExPASy PeptideCutter", "OpenMS Enzymes.xml", "Pyteomics expasy_rules",
    "Pyteomics psims_rules", "Sage adapter",         "project",
};

test "[unit] - [profile listing]: one row per profile, its sources split into the seven source names" {
    var buffer: [16384]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeCatalog(&writer);
    var lines = std.mem.splitScalar(u8, writer.buffered(), '\n');
    try std.testing.expectEqualStrings("name\tkind\tsummary\tsources", lines.next().?);
    try std.testing.expectEqualStrings(
        "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter",
        lines.next().?,
    );
    lines.reset();
    _ = lines.next();
    var seen = [_]bool{false} ** SOURCES.len;
    var rows: usize = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        rows += 1;
        var fields = std.mem.splitScalar(u8, line, '\t');
        const profile = try rules.resolve(fields.next().?);
        try std.testing.expectEqualStrings(@tagName(profile.rule), fields.next().?);
        try std.testing.expectEqualStrings(profile.summary().?, fields.next().?);
        var named: usize = 0;
        var sources = std.mem.splitScalar(u8, fields.next().?, ',');
        while (sources.next()) |source| : (named += 1) {
            const index = for (SOURCES, 0..) |known, i| {
                if (std.mem.eql(u8, known, source)) break i;
            } else return error.TestUnexpectedResult;
            seen[index] = true;
            // The profile has a record from the source, and the row names it once.
            var records: usize = 0;
            for (profile.definition.evidence) |record| records += @intFromBool(std.mem.eql(u8, record.source, source));
            try std.testing.expect(records > 0);
            try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, line[std.mem.lastIndexOfScalar(u8, line, '\t').?..], source));
        }
        try std.testing.expect(named > 0);
        try std.testing.expect(fields.next() == null);
    }
    try std.testing.expectEqual(@as(usize, 73), rows);
    for (seen) |found| try std.testing.expect(found);
}

test "[unit] - [profile inspection]: a catalog profile explains with its summary, rule, and every source record" {
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const profile = try rules.resolve("trypsin-no-proline");
    try writeExplanation(&writer, profile, null);
    const text = writer.buffered();
    try std.testing.expect(std.mem.startsWith(
        u8,
        text,
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: project:trypsin_p\n" ++
            "    revision: zpx\n" ++
            "    expression: cut after KR\n" ++
            "    note: \n" ++
            "  [1]\n",
    ));
    try std.testing.expectEqual(profile.definition.evidence.len, std.mem.count(u8, text, "    class: "));
    try std.testing.expect(std.mem.indexOf(u8, text, "policy:") == null);
    try std.testing.expect(std.mem.indexOf(u8, text, "settings:") == null);
}

test "[unit] - [profile inspection]: a definition's settings follow, with its decoys and identity when it states them" {
    const definition = @import("definition");
    const trypsin = try rules.resolve("trypsin");
    var buffer: [4096]u8 = undefined;
    const open = try definition.init(.{ .rule = trypsin, .missed = 2, .length = .{ .min = 7 } }, null);
    var writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, trypsin, &open);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "settings:\n  specificity: full\n  missed: 2\n  length: 7:\n  initiator_met: false\n  ambiguity: skip\n"));
    const stated = try definition.init(.{ .rule = trypsin, .decoys = .{ .method = .none }, .identity = .exact }, null);
    writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, trypsin, &stated);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "  ambiguity: skip\n  decoys: none, collisions flag\n  identity: exact\n"));
}

test "[unit] - [profile inspection]: a flag rule explains with no summary and the project's record alone" {
    var buffer: [1024]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, try rules.compileCustom("", "DP", "P"), null);
    try std.testing.expectEqualStrings(
        "profile: custom\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: before\n" ++
            "  cut: [DP]\n" ++
            "  restrict: [P]\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: custom\n" ++
            "    revision: zpx\n" ++
            "    expression: bounded pockets, contexts, or no cleavage\n" ++
            "    note: executable custom input; no comparator is implied\n",
        writer.buffered(),
    );
}
