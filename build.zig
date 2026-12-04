//! Builds `zpx`: one package module, `zpx`, rooted at `src/root.zig`; the executable, `src/main.zig`
//! on that module; and `zig build test`, the tests of both and of every suite under `tests/`, with
//! the fuzz driver and the plain oracles the suites share. The repository's own steps: `zig build
//! examples` runs the example programs on a fixture and checks their output, `zig build tools`
//! builds the Unimod generator, and `zig build unimod` regenerates `src/unimod.zig` with it.
//! ReleaseSmall is refused. The package (`build.zig.zon`) ships the library and its tests: `src`,
//! `tests`, the build files, and the notices; the examples and tools stay in the repository, so
//! `zig build test` runs in a fetched copy.

const std = @import("std");

const SUITES = [_][]const u8{ "test_cli", "test_fasta", "test_digest", "test_rules", "test_decoy", "test_check", "test_mods", "test_space", "test_mzpithos" };

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    if (optimize == .ReleaseSmall) {
        @panic("ReleaseSmall is not supported; use Debug or ReleaseFast");
    }

    const test_step = b.step("test", "Run every module's tests and the suites under tests/");

    const package_module = b.addModule("zpx", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
    });
    const build_options = b.addOptions();
    build_options.addOption([]const u8, "version", @import("build.zig.zon").version);
    package_module.addOptions("build_options", build_options);
    addTests(b, test_step, package_module);

    const executable_module = commandLine(b, package_module, target, optimize);
    executable_module.strip = optimize == .ReleaseFast;
    b.installArtifact(b.addExecutable(.{ .name = "zpx", .root_module = executable_module }));
    addTests(b, test_step, commandLine(b, package_module, target, optimize));

    const fuzz_options = b.addOptions();
    fuzz_options.addOption(usize, "rounds", b.option(usize, "fuzz-rounds", "Mutations each fuzz target runs (default 2000)") orelse 2000);
    const fuzz_module = b.createModule(.{ .root_source_file = b.path("tests/fuzz.zig"), .target = target, .optimize = optimize });
    fuzz_module.addOptions("fuzz_options", fuzz_options);

    const oracle_module = b.createModule(.{ .root_source_file = b.path("tests/oracle.zig"), .target = target, .optimize = optimize });
    oracle_module.addImport("zpx", package_module);

    const main_module = commandLine(b, package_module, target, optimize);
    const command_module = b.createModule(.{ .root_source_file = b.path("tests/command.zig"), .target = target, .optimize = optimize });
    command_module.addImport("main", main_module);

    for (SUITES) |suite| {
        const module = b.createModule(.{ .root_source_file = b.path(b.fmt("tests/{s}.zig", .{suite})), .target = target, .optimize = optimize });
        module.addImport("zpx", package_module);
        module.addImport("main", main_module);
        module.addImport("fuzz", fuzz_module);
        module.addImport("oracle", oracle_module);
        module.addImport("command", command_module);
        addTests(b, test_step, module);
    }

    const unimod_generator = b.addExecutable(.{
        .name = "unimod-generate",
        .root_module = b.createModule(.{
            .root_source_file = b.path("tools/unimod.zig"),
            .target = b.graph.host,
            .optimize = .Debug,
            .imports = &.{.{ .name = "mass", .module = b.createModule(.{ .root_source_file = b.path("src/mass.zig"), .target = b.graph.host, .optimize = .Debug }) }},
        }),
    });
    const run_unimod_generator = b.addRunArtifact(unimod_generator);
    if (b.args) |args| run_unimod_generator.addArgs(args);
    run_unimod_generator.addArg(b.pathFromRoot("src/unimod.zig"));
    const unimod_step = b.step("unimod", "Regenerate src/unimod.zig from a Unimod snapshot: -- UNIMOD_XML DATE");
    unimod_step.dependOn(&run_unimod_generator.step);
    const tools_step = b.step("tools", "Build the Unimod generator");
    tools_step.dependOn(&unimod_generator.step);

    const examples_step = b.step("examples", "Build the example programs and check their output on a fixture");

    const examples = [_]struct { []const u8, []const u8 }{
        .{ "digest_count", "records=4\tresidues=19\tsites=4\toccurrences=7\n" },
        .{ "space_count", "targets=5\tdecoys=5\tlightest=271.164439549\n" },
        .{ "space_file", "peptides=5\ncandidate\tRP\ttarget\tmissed=0\ncandidate\tRP\tdecoy\tmissed=0\npeptidoform\t0/0/0\tRP\t271.164439549\npeptidoform\t0/0/1\tRP\t271.164439549\npeptidoform\t1/0/0\tMK\t277.146012778\npeptidoform\t1/0/1\tMK\t277.146012778\n" },
    };
    for (examples) |example| {
        const module = b.createModule(.{ .root_source_file = b.path(b.fmt("examples/{s}.zig", .{example[0]})), .target = target, .optimize = optimize });
        module.addImport("zpx", package_module);
        const executable = b.addExecutable(.{ .name = example[0], .root_module = module });
        const run_example = b.addRunArtifact(executable);
        run_example.addFileArg(b.path("tests/data/digest.fa"));
        run_example.addArg("trypsin");
        run_example.expectStdOutEqual(example[1]);
        examples_step.dependOn(&run_example.step);
    }
}

fn commandLine(b: *std.Build, package_module: *std.Build.Module, target: std.Build.ResolvedTarget, optimize: std.builtin.OptimizeMode) *std.Build.Module {
    const module = b.createModule(.{ .root_source_file = b.path("src/main.zig"), .target = target, .optimize = optimize });
    module.addImport("zpx", package_module);
    return module;
}

fn addTests(b: *std.Build, step: *std.Build.Step, module: *std.Build.Module) void {
    step.dependOn(&b.addRunArtifact(b.addTest(.{ .root_module = module })).step);
}
