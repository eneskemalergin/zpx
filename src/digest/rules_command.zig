//! Parses `zpx rules` arguments: list the profile catalog, explain one rule, or compare two rules
//! on a FASTA input.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const compare = @import("compare");
const definition = @import("definition");
const rules = @import("rules");

pub const HELP_TEXT =
    "Usage: zpx rules --list\n" ++
    "       zpx rules --explain NAME\n" ++
    "       zpx rules --explain --rule-file PATH\n" ++
    "       zpx rules --explain --cut-after RESIDUES|--cut-before RESIDUES [--restrict RESIDUES]\n" ++
    "       zpx rules --explain --definition PATH\n" ++
    "       zpx rules --compare RULE RULE INPUT [--format tsv|count]\n" ++
    "\n" ++
    "--list writes the profile catalog: name, shape, summary, and evidence.\n" ++
    "--explain writes the compiled rule, its policy, and its sources; with --definition, also every digestion setting.\n" ++
    "--compare reports the bonds of INPUT where exactly one of the two rules cuts.\n" ++
    "RULE is a profile name, or a zpx.rule.v1 file path when it contains a slash or ends in .json.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "TSV rows give the record, the identifier, the bond (zero-based: between residues bond - 1 and bond), the rule that cuts it, and up to four residues on each side of it.\n" ++
    "Count output reports records, residues, each rule's sites, and the bonds only the first or only the second rule cuts.\n" ++
    "Profile names are case-sensitive canonical identities.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

/// Runs one `zpx rules` request. Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    const request = args.next() orelse return error.MissingOptionValue;
    if (std.mem.eql(u8, request, "--help")) {
        try args.requireEnd();
        return writer.writeAll(HELP_TEXT);
    }
    if (std.mem.eql(u8, request, "--list")) {
        try args.requireEnd();
        return rules.writeCatalog(writer);
    }
    if (std.mem.eql(u8, request, "--explain")) return explain(allocator, io, args, writer, diagnostic);
    if (std.mem.eql(u8, request, "--compare")) return compareRules(allocator, io, args, writer, diagnostic);
    if (request.len > 0 and request[0] == '-') return error.UnknownOption;
    return error.UnexpectedArgument;
}

fn explain(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();

    const next = args.peek() orelse return error.MissingOptionValue;
    if (std.mem.startsWith(u8, next, "--")) {
        const options = try command.parseInspection(allocator, io, args, &owned_rule, &owned_definition, diagnostic);
        try rules.writeExplanation(writer, options.set.profile);
        if (owned_definition != null) try command.writeSettings(writer, options);
        return;
    }
    const name = try args.requireValue();
    try args.requireEnd();
    try rules.writeExplanation(writer, try resolve(name, diagnostic));
}

fn compareRules(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    var owned: [2]?rules.OwnedRule = .{ null, null };
    defer for (&owned) |*slot| {
        if (slot.*) |*rule| rule.deinit();
    };
    var profiles: [2]rules.Profile = undefined;
    for (&profiles, &owned) |*profile, *slot| {
        const text = try args.requireValue();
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
    var reader = try command.openInput(allocator, io, path, diagnostic);
    defer reader.deinit();
    _ = compare.compareReader(allocator, &reader, profiles[0], profiles[1], format orelse .tsv, writer) catch |err| {
        command.recordInputFailure(&reader, path, err, diagnostic);
        return err;
    };
}

fn resolve(name: []const u8, diagnostic: ?*command.Diagnostic) !rules.Profile {
    return rules.resolve(name) catch |err| {
        if (diagnostic) |detail| detail.value = name;
        return err;
    };
}
