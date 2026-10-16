//! Parses `zpx check` arguments, reads its inputs leniently, and writes the check report.

const std = @import("std");

const check = @import("check");
const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const definition = @import("definition");

pub const HELP_TEXT =
    "Usage: zpx check INPUT [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]... [--tag TEXT]... [--definition PATH]\n" ++
    "\n" ++
    "Reads every input to the end and writes a zpx.check-report.v1 JSON report: records per input and role, the residue census and the records holding B, J, O, U, X, or Z, malformed records with their locations, duplicate identifiers and sequences, and records carrying decoy tags.\n" ++
    "INPUT holds the targets; --contaminants, --entrapment, and --decoy-input add inputs with those roles. Each may repeat. One input may be - for standard input.\n" ++
    "Malformed records are logged, not fatal: a non-blank line before the first header is skipped, a blank or control-byte identifier is kept as read, and a byte that is not a letter in a sequence is dropped. All are counted; the first 100 are listed with input, line, column, and byte.\n" ++
    "Common decoy tags are rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, and random_; --tag adds one.\n" ++
    "--definition PATH digests every record under a zpx.definition.v2 file (v1 is also read) and adds peptide counts per role (occurrences, distinct, shared by two or more records, unique) and the target-decoy comparison; records with a decoy tag count as decoys there.\n" ++
    "Exit status: 0 when no record is malformed, 3 when the report is complete but some record is malformed, 1 when the check fails, 2 for usage errors.\n";

/// Runs one `zpx check` request and writes its report; returns whether no record is malformed.
/// Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !bool {
    if (diagnostic) |detail| detail.* = .{};
    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            try writer.writeAll(HELP_TEXT);
            return true;
        }
    }

    var inputs: [decoy.max_report_inputs]decoy.Input = undefined;
    var input_count: usize = 0;
    var tags: [check.max_tags - check.common_tags.len][]const u8 = undefined;
    var tag_count: usize = 0;
    var definition_path: ?[]const u8 = null;
    var target: ?[]const u8 = null;
    const role_options = [_]struct { name: []const u8, role: decoy.InputRole }{
        .{ .name = "--contaminants", .role = .contaminant },
        .{ .name = "--entrapment", .role = .entrapment },
        .{ .name = "--decoy-input", .role = .decoy },
    };
    var role_inputs: [decoy.max_report_inputs]decoy.Input = undefined;
    var role_count: usize = 0;
    while (args.next()) |arg| {
        if (for (role_options) |option| {
            if (std.mem.eql(u8, arg, option.name)) break option.role;
        } else null) |role| {
            if (role_count + 1 >= decoy.max_report_inputs) return error.TooManyInputs;
            role_inputs[role_count] = .{ .path = try args.requireValue(), .role = role };
            role_count += 1;
        } else if (std.mem.eql(u8, arg, "--tag")) {
            if (tag_count == tags.len) return error.TooManyTags;
            const tag = try args.requireValue();
            decoy.checkTag(tag) catch |err| {
                if (diagnostic) |detail| detail.value = tag;
                return err;
            };
            tags[tag_count] = tag;
            tag_count += 1;
        } else if (std.mem.eql(u8, arg, "--definition")) {
            if (definition_path != null) return error.RepeatedOption;
            definition_path = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (target != null) return error.UnexpectedArgument;
            target = arg;
        }
    }
    inputs[0] = .{ .path = target orelse return error.MissingInput, .role = .target };
    input_count = 1;
    // Inputs in role order, each role's in argument order.
    for ([_]decoy.InputRole{ .contaminant, .entrapment, .decoy }) |role| {
        for (role_inputs[0..role_count]) |input| {
            if (input.role != role) continue;
            inputs[input_count] = input;
            input_count += 1;
        }
    }
    var stdin_inputs: usize = 0;
    for (inputs[0..input_count]) |input| stdin_inputs += @intFromBool(std.mem.eql(u8, input.path, "-"));
    if (stdin_inputs > 1) return error.RepeatedStandardInput;

    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var analysis: ?decoy.overlap.Analysis = null;
    defer if (analysis) |*found| found.deinit();
    if (definition_path) |path| {
        const parsed = try command.loadDefinition(allocator, io, path, &owned_definition, diagnostic);
        analysis = try decoy.overlap.Analysis.init(allocator, .{
            .profile = parsed.profile,
            .specificity = parsed.specificity,
            .missed = parsed.missed,
            .min_len = parsed.min_len,
            .max_len = parsed.max_len,
            .initiator_met = parsed.initiator_met,
            .mass = parsed.mass,
        });
    }

    var checker = try check.Checker.init(allocator, tags[0..tag_count], if (analysis) |*found| found else null);
    defer checker.deinit();
    var counts: [decoy.max_report_inputs]check.InputCounts = undefined;
    for (inputs[0..input_count], 0..) |input, index| {
        counts[index] = .{ .path = input.path, .role = input.role };
        var reader = try command.openInput(allocator, io, input.path, diagnostic);
        defer reader.deinit();
        checker.readInput(&reader, &counts[index]) catch |err| {
            command.recordInputFailure(&reader, input.path, diagnostic);
            return err;
        };
    }
    var report = try checker.finish(counts[0..input_count]);
    defer report.deinit(allocator);
    try check.writeReport(writer, &report);
    return report.valid();
}
