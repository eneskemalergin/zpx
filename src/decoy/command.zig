//! Parses `zpx decoy` arguments, opens its files, and runs the decoy job.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const rules = @import("rules");

pub const HELP_TEXT =
    "Usage: zpx decoy INPUT [--method reverse|reverse-switch|pseudo-reverse|shuffle] [RULE] [--keep-initiator] [--seed N] [--tag TEXT] [--tagged fail|pass] [--order interleaved|targets-first|decoys-only] [--report PATH]\n" ++
    "\n" ++
    "Writes a target-decoy protein FASTA: each target record, and a decoy of it whose identifier starts with the tag.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "Defaults: --method reverse --tag rev_ --tagged fail --order interleaved --seed 0\n" ++
    "reverse reads each protein backwards.\n" ++
    "reverse-switch reverses each protein, then moves each cleavage residue past the residue next to it, back to its rule's side of the bond.\n" ++
    "pseudo-reverse reverses each segment between the rule's cleavage sites, keeping the residue at each site in place.\n" ++
    "shuffle permutes each protein with xoshiro256** seeded from --seed, the identifier, and the residues; it is meant for entrapment and comparisons, not searches.\n" ++
    "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES.\n" ++
    "reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; restrictions do not change which residues move. The other methods take no RULE.\n" ++
    "--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle.\n" ++
    "--tagged fail stops at an input record whose identifier already starts with the tag; pass writes such records as targets and never decoys them again.\n" ++
    "--order targets-first writes every target, then every decoy, reading INPUT twice; it needs a path.\n" ++
    "Records are written as > identifier, a space and the description when there is one, then the uppercase sequence on one line.\n" ++
    "--report PATH writes a zpx.decoy-report.v1 JSON document with the settings and the counts of records, residues, decoys, and already-tagged records.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

/// Runs one `zpx decoy` request. Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            return writer.writeAll(HELP_TEXT);
        }
    }

    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    const request = try parse(allocator, io, args, &owned_rule, diagnostic);

    var decoyer = decoy.Decoyer.init(allocator, request.options) catch |err| {
        if (err == error.InvalidTag) if (diagnostic) |detail| {
            detail.value = request.options.tag;
        };
        return err;
    };
    defer decoyer.deinit();

    const counts = switch (request.order) {
        .interleaved => try writeInput(allocator, io, &decoyer, request.input, .interleaved, writer, diagnostic),
        .@"decoys-only" => try writeInput(allocator, io, &decoyer, request.input, .decoys, writer, diagnostic),
        .@"targets-first" => blk: {
            _ = try writeInput(allocator, io, &decoyer, request.input, .targets, writer, diagnostic);
            break :blk try writeInput(allocator, io, &decoyer, request.input, .decoys, writer, diagnostic);
        },
    };
    if (request.report) |path| try writeReportFile(io, path, request, counts, diagnostic);
}

const Request = struct {
    input: []const u8,
    options: decoy.Options,
    order: decoy.Order,
    report: ?[]const u8,
};

fn writeInput(
    allocator: std.mem.Allocator,
    io: std.Io,
    decoyer: *decoy.Decoyer,
    input: []const u8,
    pass: decoy.Pass,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !decoy.Counts {
    var reader = try command.openInput(allocator, io, input, diagnostic);
    defer reader.deinit();
    var failed_record: usize = 0;
    return decoy.writeReader(decoyer, &reader, pass, writer, &failed_record) catch |err| {
        command.recordInputFailure(&reader, input, diagnostic);
        if (err == error.TaggedInput) if (diagnostic) |detail| {
            detail.source = input;
            detail.value = decoyer.options.tag;
            detail.record = failed_record;
        };
        return err;
    };
}

fn writeReportFile(io: std.Io, path: []const u8, request: Request, counts: decoy.Counts, diagnostic: ?*command.Diagnostic) !void {
    errdefer if (diagnostic) |detail| {
        detail.source = path;
    };
    const file = std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
        if (diagnostic) |detail| detail.cause = err;
        return error.ReportWriteFailed;
    };
    defer file.close(io);
    var buffer: [4096]u8 = undefined;
    var file_writer = file.writer(io, &buffer);
    decoy.writeReport(&file_writer.interface, request.input, request.options, request.order, counts) catch {
        if (diagnostic) |detail| detail.cause = file_writer.err;
        return error.ReportWriteFailed;
    };
    file_writer.interface.flush() catch {
        if (diagnostic) |detail| detail.cause = file_writer.err;
        return error.ReportWriteFailed;
    };
}

fn parse(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    diagnostic: ?*command.Diagnostic,
) !Request {
    var input: ?[]const u8 = null;
    var method: ?decoy.Method = null;
    var order: ?decoy.Order = null;
    var tagged: ?decoy.Tagged = null;
    var tag: ?[]const u8 = null;
    var seed: ?u64 = null;
    var keep_initiator = false;
    var report: ?[]const u8 = null;
    var profile_name: ?[]const u8 = null;
    var rule_file: ?[]const u8 = null;
    var cut_after: ?[]const u8 = null;
    var cut_before: ?[]const u8 = null;
    var restrict: ?[]const u8 = null;

    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--method")) {
            if (method != null) return error.RepeatedOption;
            method = std.meta.stringToEnum(decoy.Method, try args.requireValue()) orelse return error.InvalidMethod;
        } else if (std.mem.eql(u8, arg, "--order")) {
            if (order != null) return error.RepeatedOption;
            order = std.meta.stringToEnum(decoy.Order, try args.requireValue()) orelse return error.InvalidOrder;
        } else if (std.mem.eql(u8, arg, "--tagged")) {
            if (tagged != null) return error.RepeatedOption;
            tagged = std.meta.stringToEnum(decoy.Tagged, try args.requireValue()) orelse return error.InvalidTaggedPolicy;
        } else if (std.mem.eql(u8, arg, "--tag")) {
            if (tag != null) return error.RepeatedOption;
            tag = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--seed")) {
            if (seed != null) return error.RepeatedOption;
            seed = std.fmt.parseUnsigned(u64, try args.requireValue(), 10) catch return error.InvalidValue;
        } else if (std.mem.eql(u8, arg, "--keep-initiator")) {
            if (keep_initiator) return error.RepeatedOption;
            keep_initiator = true;
        } else if (std.mem.eql(u8, arg, "--report")) {
            if (report != null) return error.RepeatedOption;
            report = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--digest")) {
            if (profile_name != null) return error.RepeatedOption;
            profile_name = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--rule-file")) {
            if (rule_file != null) return error.RepeatedOption;
            rule_file = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--cut-after")) {
            if (cut_after != null) return error.RepeatedOption;
            cut_after = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--cut-before")) {
            if (cut_before != null) return error.RepeatedOption;
            cut_before = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--restrict")) {
            if (restrict != null) return error.RepeatedOption;
            restrict = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }

    const chosen = method orelse .reverse;
    const has_custom = cut_after != null or cut_before != null or restrict != null;
    const has_rule = profile_name != null or rule_file != null or has_custom;
    if (has_rule and !chosen.usesRule()) return error.UnexpectedDecoyRule;
    if (!has_rule and chosen.usesRule()) return error.MissingDecoyRule;
    if (seed != null and !chosen.usesSeed()) return error.SeedWithoutShuffle;
    if (keep_initiator and !chosen.usesInitiator()) return error.InitiatorNotKept;
    const input_value = input orelse return error.MissingInput;
    const chosen_order = order orelse .interleaved;
    if (chosen_order == .@"targets-first" and std.mem.eql(u8, input_value, "-")) return error.TargetsFirstFromStdin;

    const profile: ?rules.Profile = if (!has_rule) null else if (rule_file) |path| blk: {
        if (profile_name != null or has_custom) return error.ConflictingProfileRule;
        break :blk try command.loadRuleFile(allocator, io, path, owned_rule, diagnostic);
    } else if (has_custom) blk: {
        if (profile_name != null) return error.ConflictingProfileRule;
        break :blk try rules.compileCustom(cut_after orelse "", cut_before orelse "", restrict orelse "");
    } else rules.resolve(profile_name.?) catch |err| {
        if (diagnostic) |detail| detail.value = profile_name.?;
        return err;
    };

    return .{
        .input = input_value,
        .options = .{
            .method = chosen,
            .profile = profile,
            .seed = seed orelse 0,
            .keep_initiator = keep_initiator,
            .tag = tag orelse "rev_",
            .tagged = tagged orelse .fail,
        },
        .order = chosen_order,
        .report = report,
    };
}
