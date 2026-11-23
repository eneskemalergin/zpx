//! Parses `zpx rules` arguments: list the profile catalog, explain one rule, or compare two rules
//! on a FASTA input.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const compare = @import("compare");
const definition = @import("definition");
const job = @import("rules_job");
const rules = @import("rules");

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
        return job.writeCatalog(writer);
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
    "--list writes the profile catalog as TSV: name; kind, as a rule file names it (pockets: cuts at listed residues, with optional blocking residues; context: cuts by patterns of several positions; no_cleavage); a one-line summary; and sources, the names of the sources the profile was checked against, separated by commas.\n" ++
    "--explain writes the compiled rule and one record per source: what the source says and how the rule agrees with it. A catalog profile also has a summary. With --definition, every digestion setting follows, defaults included, except that the mass window appears only when set, the fixed and variable modifications only when declared, max_variable only with a variable modification, and strict_sites only with any modification.\n" ++
    "--compare reports the bonds of INPUT where exactly one of the two rules cuts. Each rule is a profile name, or a zpx.rule.v1 file path when it contains a slash or ends in .json; the two need different names.\n" ++
    "INPUT is a FASTA path or - for standard input. --format defaults to tsv.\n" ++
    "TSV rows give the record, the identifier, the bond (zero-based: between residues bond - 1 and bond), the rule that cuts it, and up to four residues on each side of it.\n" ++
    "--format count writes one line: records, residues, first_sites and second_sites (each rule's sites), and first_only and second_only (the bonds only that rule cuts).\n" ++
    "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

fn explain(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();

    const next = args.peek() orelse return error.MissingOptionValue;
    if (std.mem.startsWith(u8, next, "--")) {
        const request = try command.parseInspection(allocator, io, args, &owned_definition, diagnostic);
        return job.writeExplanation(writer, request.definition.rule, if (request.from_file) request.definition else null);
    }
    const name = try args.requireValue();
    try args.requireEnd();
    try job.writeExplanation(writer, try resolve(name, diagnostic), null);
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
