//! Builds the `zpx` executable, the `zpx` package module, their tests, and the examples.

const std = @import("std");

/// A module: the name others import it by, its root file, the modules it imports, and whether its
/// own tests run under `zig build test`.
const Module = struct {
    name: []const u8,
    path: []const u8,
    imports: []const []const u8 = &.{},
    tests: bool = false,
};

/// The product's modules, each after every module it imports.
const MODULES = [_]Module{
    .{ .name = "cli", .path = "src/cli.zig" },
    .{ .name = "fasta", .path = "src/fasta.zig", .tests = true },
    .{ .name = "inputs", .path = "src/inputs.zig", .imports = &.{"fasta"}, .tests = true },
    .{ .name = "output", .path = "src/output.zig", .tests = true },
    .{ .name = "residue", .path = "src/residue.zig", .tests = true },
    .{ .name = "mass", .path = "src/mass.zig", .tests = true },
    .{ .name = "unimod", .path = "src/mods/unimod.zig", .imports = &.{"mass"} },
    .{ .name = "mods", .path = "src/mods/mods.zig", .imports = &.{ "mass", "unimod" }, .tests = true },
    .{ .name = "document", .path = "src/document.zig" },
    .{ .name = "rules", .path = "src/rules/rules.zig", .imports = &.{ "document", "residue" }, .tests = true },
    .{ .name = "cleavage", .path = "src/digest/cleavage.zig", .imports = &.{ "residue", "rules" }, .tests = true },
    .{ .name = "identity", .path = "src/identity.zig", .imports = &.{"residue"}, .tests = true },
    .{ .name = "random", .path = "src/random.zig", .tests = true },
    .{ .name = "transform", .path = "src/transform.zig", .imports = &.{ "random", "residue", "rules" }, .tests = true },
    .{ .name = "definition", .path = "src/definition.zig", .imports = &.{ "cleavage", "document", "identity", "mass", "mods", "rules", "transform" } },
    .{ .name = "digest", .path = "src/digest/digest.zig", .imports = &.{ "cleavage", "definition", "fasta", "mass", "mods", "output" } },
    .{ .name = "compare", .path = "src/rules/compare.zig", .imports = &.{ "cleavage", "digest", "fasta", "output", "rules" }, .tests = true },
    .{ .name = "rules_job", .path = "src/rules/job.zig", .imports = &.{ "definition", "mass", "mods", "residue", "rules" }, .tests = true },
    .{ .name = "sort", .path = "src/sort.zig", .tests = true },
    .{ .name = "spill", .path = "src/spill.zig", .imports = &.{"sort"}, .tests = true },
    .{ .name = "overlap", .path = "src/overlap.zig", .imports = &.{ "definition", "digest", "identity", "inputs", "residue", "spill" } },
    .{ .name = "decoy", .path = "src/decoy/decoy.zig", .imports = &.{ "cleavage", "definition", "fasta", "inputs", "overlap", "random", "residue", "rules", "spill", "transform" } },
    .{ .name = "command", .path = "src/command.zig", .imports = &.{ "cleavage", "cli", "definition", "digest", "document", "inputs", "mass", "mods", "rules", "spill" } },
    .{ .name = "digest_command", .path = "src/digest/command.zig", .imports = &.{ "cli", "command", "definition", "digest" } },
    .{ .name = "rules_command", .path = "src/rules/command.zig", .imports = &.{ "cli", "command", "compare", "definition", "rules", "rules_job" } },
    .{ .name = "decoy_command", .path = "src/decoy/command.zig", .imports = &.{ "cli", "command", "decoy", "definition", "fasta", "inputs", "overlap", "rules", "spill" } },
    .{ .name = "check", .path = "src/check/check.zig", .imports = &.{ "decoy", "definition", "fasta", "inputs", "overlap", "spill" } },
    .{ .name = "check_command", .path = "src/check/command.zig", .imports = &.{ "check", "cli", "command", "decoy", "definition", "fasta", "inputs", "overlap", "spill" } },
    .{ .name = "space", .path = "src/space/space.zig", .imports = &.{ "cleavage", "definition", "digest", "fasta", "identity", "inputs", "mass", "mods", "output", "residue", "rules", "sort", "spill", "transform" }, .tests = true },
    .{ .name = "space_command", .path = "src/space/command.zig", .imports = &.{ "cli", "command", "definition", "fasta", "identity", "inputs", "mass", "output", "rules", "space", "spill" }, .tests = true },
    .{ .name = "mods_command", .path = "src/mods/command.zig", .imports = &.{ "cli", "command", "mass", "mods" }, .tests = true },
};

/// The modules `src/root.zig` gathers into the package.
const PACKAGE_IMPORTS = [_][]const u8{ "check", "cleavage", "compare", "decoy", "definition", "digest", "fasta", "identity", "inputs", "mass", "mods", "overlap", "random", "residue", "rules", "rules_job", "space", "spill", "transform" };

/// The modules `src/main.zig` dispatches to, besides the package.
const COMMAND_IMPORTS = [_][]const u8{ "check_command", "cli", "command", "decoy_command", "digest_command", "mods_command", "rules_command", "space_command" };

/// The cross-module contracts under `tests/`.
const TEST_FILES = [_]Module{
    .{ .name = "test_fasta", .path = "tests/test_fasta.zig", .imports = &.{ "fasta", "fuzz", "inputs", "residue" } },
    .{ .name = "test_digest", .path = "tests/test_digest.zig", .imports = &.{ "cleavage", "cli", "command", "compare", "definition", "digest", "digest_command", "document", "fasta", "fuzz", "mass", "mods", "residue", "rules", "rules_command", "rules_job" } },
    .{ .name = "test_decoy", .path = "tests/test_decoy.zig", .imports = &.{ "cleavage", "cli", "command", "decoy", "decoy_command", "definition", "digest", "fasta", "inputs", "mass", "overlap", "random", "residue", "rules", "spill", "transform" } },
    .{ .name = "test_check", .path = "tests/test_check.zig", .imports = &.{ "check", "check_command", "cli", "command", "decoy", "definition", "digest", "fasta", "inputs", "overlap", "random", "rules", "spill" } },
    .{ .name = "test_mods", .path = "tests/test_mods.zig", .imports = &.{ "cli", "command", "definition", "digest", "digest_command", "document", "fasta", "fuzz", "mass", "mods", "mods_command", "rules" } },
    .{ .name = "test_space", .path = "tests/test_space.zig", .imports = &.{ "cleavage", "cli", "command", "definition", "fasta", "identity", "inputs", "mass", "mods", "rules", "space", "space_command", "spill", "transform" } },
};

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    if (optimize == .ReleaseSmall) {
        @panic("ReleaseSmall is not supported; use Debug or ReleaseFast");
    }

    const test_step = b.step("test", "Run every module's tests, the suites under tests/, and the examples");
    var built = std.StringHashMap(*std.Build.Module).init(b.allocator);
    for (MODULES) |module| {
        const made = createModule(b, &built, module.path, module.imports, target, optimize);
        built.put(module.name, made) catch @panic("out of memory");
        if (module.tests) addTests(b, test_step, made);
    }

    // The package's module: other Zig packages import it as `zpx`.
    const package_module = b.addModule("zpx", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
    });
    for (PACKAGE_IMPORTS) |name| package_module.addImport(name, built.get(name).?);
    // The version the package declares, so it is written once.
    const build_options = b.addOptions();
    build_options.addOption([]const u8, "version", @import("build.zig.zon").version);
    package_module.addOptions("build_options", build_options);
    built.put("zpx", package_module) catch @panic("out of memory");

    const executable_module = createModule(b, &built, "src/main.zig", &(COMMAND_IMPORTS ++ .{"zpx"}), target, optimize);
    executable_module.strip = optimize == .ReleaseFast;
    b.installArtifact(b.addExecutable(.{ .name = "zpx", .root_module = executable_module }));
    addTests(b, test_step, createModule(b, &built, "src/main.zig", &(COMMAND_IMPORTS ++ .{"zpx"}), target, optimize));

    // The fuzz driver the test files share, and how many mutations each target runs.
    const fuzz_options = b.addOptions();
    fuzz_options.addOption(usize, "rounds", b.option(usize, "fuzz-rounds", "Mutations each fuzz target runs (default 2000)") orelse 2000);
    const fuzz_module = createModule(b, &built, "tests/fuzz.zig", &.{}, target, optimize);
    fuzz_module.addOptions("fuzz_options", fuzz_options);
    built.put("fuzz", fuzz_module) catch @panic("out of memory");

    for (TEST_FILES) |file| addTests(b, test_step, createModule(b, &built, file.path, file.imports, target, optimize));

    // Regenerates `src/mods/unimod.zig` from a Unimod snapshot: zig build unimod -- UNIMOD_XML DATE
    const unimod_generator = b.addExecutable(.{
        .name = "unimod-generate",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/mods/generate.zig"),
            .target = b.graph.host,
            .optimize = .Debug,
            .imports = &.{.{ .name = "mass", .module = built.get("mass").? }},
        }),
    });
    const run_unimod_generator = b.addRunArtifact(unimod_generator);
    if (b.args) |args| run_unimod_generator.addArgs(args);
    run_unimod_generator.addArg(b.pathFromRoot("src/mods/unimod.zig"));
    const unimod_step = b.step("unimod", "Regenerate src/mods/unimod.zig from a Unimod snapshot: -- UNIMOD_XML DATE");
    unimod_step.dependOn(&run_unimod_generator.step);
    // The generator imports `mass`, so it compiles with every test run.
    test_step.dependOn(&unimod_generator.step);

    // Each example runs on the digest fixture with trypsin and must print what it states.
    const examples = [_]struct { []const u8, []const u8 }{
        .{ "digest_count", "records=4\tresidues=19\tsites=4\toccurrences=7\n" },
        .{ "space_count", "targets=5\tdecoys=5\tlightest=271.164439549\n" },
    };
    for (examples) |example| {
        const executable = b.addExecutable(.{
            .name = example[0],
            .root_module = createModule(b, &built, b.fmt("examples/{s}.zig", .{example[0]}), &.{"zpx"}, target, optimize),
        });
        const run_example = b.addRunArtifact(executable);
        run_example.addFileArg(b.path("tests/data/digest.fa"));
        run_example.addArg("trypsin");
        run_example.expectStdOutEqual(example[1]);
        test_step.dependOn(&run_example.step);
    }
}

/// A module rooted at `path` that imports the already built modules `imports`.
fn createModule(
    b: *std.Build,
    built: *const std.StringHashMap(*std.Build.Module),
    path: []const u8,
    imports: []const []const u8,
    target: std.Build.ResolvedTarget,
    optimize: std.builtin.OptimizeMode,
) *std.Build.Module {
    const module = b.createModule(.{ .root_source_file = b.path(path), .target = target, .optimize = optimize });
    for (imports) |name| module.addImport(name, built.get(name) orelse std.debug.panic("{s} imports {s}, which is not built before it", .{ path, name }));
    return module;
}

fn addTests(b: *std.Build, step: *std.Build.Step, module: *std.Build.Module) void {
    step.dependOn(&b.addRunArtifact(b.addTest(.{ .root_module = module })).step);
}
