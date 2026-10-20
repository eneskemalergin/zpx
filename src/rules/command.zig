//! Parses `zpx rules` arguments: list the profile catalog, explain one rule, or compare two rules
//! on a FASTA input.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const compare = @import("compare");
const definition = @import("definition");
const digest = @import("digest");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");

/// Runs one `zpx rules` request. Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    if (try args.help(writer, HELP_TEXT)) return;
    const request = args.next() orelse return error.MissingRulesMode;
    if (std.mem.eql(u8, request, "--list")) {
        try args.requireEnd();
        return rules.writeCatalog(writer);
    }
    if (std.mem.eql(u8, request, "--explain")) return explain(allocator, io, args, writer, diagnostic);
    if (std.mem.eql(u8, request, "--compare")) return compareRules(allocator, io, args, writer, diagnostic);
    if (request.len > 0 and request[0] == '-') return error.UnknownOption;
    return error.UnexpectedArgument;
}

const HELP_TEXT =
    "Usage: zpx rules --list\n" ++
    "       zpx rules --explain NAME\n" ++
    "       zpx rules --explain --digest NAME\n" ++
    "       zpx rules --explain --rule-file PATH\n" ++
    "       zpx rules --explain --cut-after RESIDUES|--cut-before RESIDUES [--restrict RESIDUES]\n" ++
    "       zpx rules --explain --definition PATH\n" ++
    "       zpx rules --compare NAME|FILE NAME|FILE INPUT [--format tsv|count]\n" ++
    "\n" ++
    "--list writes the profile catalog as TSV: name; kind, as a rule file names it (pockets: cuts at listed residues, with optional blocking residues; context: cuts by patterns of several positions; no_cleavage); a one-line summary; and evidence, the sources the profile was checked against, each as role:source:identity@revision=what it says[agreement, note], separated by ;.\n" ++
    "--explain writes the compiled rule, its policy, and its sources; with --definition, also every digestion setting, which replaces the policy lines about settings chosen per run (specificity, missed, length).\n" ++
    "--compare reports the bonds of INPUT where exactly one of the two rules cuts. Each rule is a profile name, or a zpx.rule.v1 file path when it contains a slash or ends in .json; the two need different names.\n" ++
    "INPUT is a FASTA path or - for standard input. --format defaults to tsv.\n" ++
    "TSV rows give the record, the identifier, the bond (zero-based: between residues bond - 1 and bond), the rule that cuts it, and up to four residues on each side of it.\n" ++
    "--format count writes one line: records, residues, first_sites and second_sites (each rule's sites), and first_only and second_only (the bonds only that rule cuts).\n" ++
    "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

fn explain(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();

    const next = args.peek() orelse return error.MissingOptionValue;
    if (std.mem.startsWith(u8, next, "--")) {
        const options = try command.parseInspection(allocator, io, args, &owned_rule, &owned_definition, diagnostic);
        return writeExplanation(writer, options.set.profile, if (owned_definition != null) options else null);
    }
    const name = try args.requireValue();
    try args.requireEnd();
    try writeExplanation(writer, try resolve(name, diagnostic), null);
}

/// Writes the profile's rule, how a digest applies it, and its sources; with a definition's
/// `settings`, also every digestion setting the definition fixes, in place of the per-run lines.
fn writeExplanation(writer: *std.Io.Writer, profile: rules.Profile, settings: ?digest.Options) !void {
    try rules.writeRule(writer, profile);
    try writer.writeAll("policy:\n");
    if (settings == null) try writer.writeAll("  specificity: selected per run: full (default), semi, or none\n");
    try writer.writeAll("  terminal: implicit protein ends; no terminal cleavage site or empty peptide\n");
    if (settings == null) {
        try writer.writeAll("  missed: maximum N; emits spans with 0 through N internal sites; not applied to non-specific spans\n");
        try writer.writeAll("  length: inclusive bounds supplied to the digest command\n");
    }
    try writer.writeAll("  normalization: ASCII lowercase is uppercased\n");
    try writer.writeAll("  alphabet: literal A-Z residues; ambiguity is not expanded\n");
    try writer.writeAll("  coordinates: zero-based half-open [start,end)\n");
    try writer.writeAll("  order: input record, then increasing start, then increasing end\n");
    try rules.writeEvidence(writer, profile);
    if (settings) |options| try writeSettings(writer, options);
}

/// Writes the digestion settings a definition sets, every default made explicit.
fn writeSettings(writer: *std.Io.Writer, options: digest.Options) !void {
    const set = options.set;
    try writer.writeAll("settings:\n");
    try writer.print("  specificity: {s}\n", .{@tagName(set.specificity)});
    if (set.specificity == .none) {
        try writer.writeAll("  missed: not applied\n");
    } else {
        try writer.print("  missed: {d}\n", .{set.missed});
    }
    if (set.max_len == std.math.maxInt(usize)) {
        try writer.print("  length: {d}:\n", .{set.min_len});
    } else {
        try writer.print("  length: {d}:{d}\n", .{ set.min_len, set.max_len });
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
    const plan = options.modifications orelse return;
    var texts: [2 * mods.MAX_DECLARATIONS][]const u8 = undefined;
    for (plan.declarationTexts(.fixed, &texts)) |text| try writer.print("  fixed: {s}\n", .{text});
    for (plan.declarationTexts(.variable, &texts)) |text| try writer.print("  variable: {s}\n", .{text});
    if (plan.hasVariable()) try writer.print("  max_variable: {d}\n", .{plan.max_variable});
    if (!plan.isEmpty()) try writer.print("  strict_sites: {}\n", .{plan.strict_sites});
}

fn compareRules(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    var owned: [2]?rules.OwnedRule = .{ null, null };
    defer for (&owned) |*slot| {
        if (slot.*) |*rule| rule.deinit();
    };
    var profiles: [2]rules.Profile = undefined;
    for (&profiles, &owned) |*profile, *slot| {
        const text = args.next() orelse return error.MissingComparedRules;
        profile.* = if (std.mem.indexOfScalar(u8, text, '/') != null or std.mem.endsWith(u8, text, ".json"))
            try command.loadRuleFile(allocator, io, text, slot, diagnostic)
        else
            try resolve(text, diagnostic);
    }

    var input: ?[]const u8 = null;
    var format: ?compare.Format = null;
    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--format")) {
            if (format != null) return error.RepeatedOption;
            format = std.meta.stringToEnum(compare.Format, try args.requireValue()) orelse return error.InvalidFormat;
        } else if (arg.len > 1 and arg[0] == '-') {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }
    const path = input orelse return error.MissingInput;
    var opened = try command.openInput(allocator, io, path, 0, diagnostic);
    defer opened.deinit();
    _ = compare.compareReader(allocator, &opened.reader, profiles[0], profiles[1], format orelse .tsv, writer) catch |err| {
        command.recordInputFailure(&opened, path, err, diagnostic);
        return err;
    };
}

fn resolve(name: []const u8, diagnostic: ?*command.Diagnostic) !rules.Profile {
    return rules.resolve(name) catch |err| {
        if (diagnostic) |detail| detail.value = name;
        return err;
    };
}
