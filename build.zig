//! Builds the private `zpx` executable, the `zpx` package module, its tests, and the examples.

const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    if (optimize == .ReleaseSmall) {
        @panic("ReleaseSmall is not supported; use Debug or ReleaseFast");
    }

    // The package's module: other Zig packages import it as `zpx`.
    const package_module = b.addModule("zpx", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
    });
    // The version the package declares, so it is written once.
    const build_options = b.addOptions();
    build_options.addOption([]const u8, "version", @import("build.zig.zon").version);
    package_module.addOptions("build_options", build_options);

    const cli_module = b.createModule(.{
        .root_source_file = b.path("src/cli.zig"),
        .target = target,
        .optimize = optimize,
    });
    const fasta_module = b.createModule(.{
        .root_source_file = b.path("src/fasta.zig"),
        .target = target,
        .optimize = optimize,
    });
    const output_module = b.createModule(.{
        .root_source_file = b.path("src/output.zig"),
        .target = target,
        .optimize = optimize,
    });
    const residue_module = b.createModule(.{
        .root_source_file = b.path("src/residue.zig"),
        .target = target,
        .optimize = optimize,
    });
    const mass_module = b.createModule(.{
        .root_source_file = b.path("src/mass.zig"),
        .target = target,
        .optimize = optimize,
    });
    const unimod_module = b.createModule(.{
        .root_source_file = b.path("src/unimod.zig"),
        .target = target,
        .optimize = optimize,
    });
    unimod_module.addImport("mass", mass_module);
    const mods_module = b.createModule(.{
        .root_source_file = b.path("src/mods.zig"),
        .target = target,
        .optimize = optimize,
    });
    mods_module.addImport("mass", mass_module);
    mods_module.addImport("unimod", unimod_module);
    const rules_module = b.createModule(.{
        .root_source_file = b.path("src/digest/rules.zig"),
        .target = target,
        .optimize = optimize,
    });
    rules_module.addImport("residue", residue_module);
    const cleavage_module = b.createModule(.{
        .root_source_file = b.path("src/digest/cleavage.zig"),
        .target = target,
        .optimize = optimize,
    });
    cleavage_module.addImport("residue", residue_module);
    cleavage_module.addImport("rules", rules_module);

    const digest_module = b.createModule(.{
        .root_source_file = b.path("src/digest/digest.zig"),
        .target = target,
        .optimize = optimize,
    });
    digest_module.addImport("fasta", fasta_module);
    digest_module.addImport("output", output_module);
    digest_module.addImport("rules", rules_module);
    digest_module.addImport("cleavage", cleavage_module);
    digest_module.addImport("mass", mass_module);
    digest_module.addImport("mods", mods_module);

    const compare_module = b.createModule(.{
        .root_source_file = b.path("src/digest/compare.zig"),
        .target = target,
        .optimize = optimize,
    });
    compare_module.addImport("fasta", fasta_module);
    compare_module.addImport("output", output_module);
    compare_module.addImport("rules", rules_module);
    compare_module.addImport("cleavage", cleavage_module);
    compare_module.addImport("digest", digest_module);

    package_module.addImport("fasta", fasta_module);
    package_module.addImport("compare", compare_module);
    package_module.addImport("rules", rules_module);
    package_module.addImport("cleavage", cleavage_module);
    package_module.addImport("digest", digest_module);
    package_module.addImport("mass", mass_module);
    package_module.addImport("residue", residue_module);
    package_module.addImport("mods", mods_module);

    const definition_module = b.createModule(.{
        .root_source_file = b.path("src/digest/definition.zig"),
        .target = target,
        .optimize = optimize,
    });
    definition_module.addImport("cleavage", cleavage_module);
    definition_module.addImport("digest", digest_module);
    definition_module.addImport("rules", rules_module);
    definition_module.addImport("mass", mass_module);
    definition_module.addImport("mods", mods_module);
    package_module.addImport("definition", definition_module);

    const command_module = b.createModule(.{
        .root_source_file = b.path("src/digest/command.zig"),
        .target = target,
        .optimize = optimize,
    });
    command_module.addImport("cli", cli_module);
    command_module.addImport("cleavage", cleavage_module);
    command_module.addImport("definition", definition_module);
    command_module.addImport("digest", digest_module);
    command_module.addImport("fasta", fasta_module);
    command_module.addImport("mass", mass_module);
    command_module.addImport("mods", mods_module);
    command_module.addImport("rules", rules_module);

    const rules_command_module = b.createModule(.{
        .root_source_file = b.path("src/digest/rules_command.zig"),
        .target = target,
        .optimize = optimize,
    });
    rules_command_module.addImport("cli", cli_module);
    rules_command_module.addImport("command", command_module);
    rules_command_module.addImport("compare", compare_module);
    rules_command_module.addImport("definition", definition_module);
    rules_command_module.addImport("rules", rules_module);

    const sort_module = b.createModule(.{
        .root_source_file = b.path("src/sort.zig"),
        .target = target,
        .optimize = optimize,
    });
    const identity_module = b.createModule(.{
        .root_source_file = b.path("src/identity.zig"),
        .target = target,
        .optimize = optimize,
    });
    identity_module.addImport("residue", residue_module);
    identity_module.addImport("sort", sort_module);
    package_module.addImport("identity", identity_module);

    const random_module = b.createModule(.{
        .root_source_file = b.path("src/random.zig"),
        .target = target,
        .optimize = optimize,
    });
    const transform_module = b.createModule(.{
        .root_source_file = b.path("src/transform.zig"),
        .target = target,
        .optimize = optimize,
    });
    transform_module.addImport("random", random_module);
    transform_module.addImport("residue", residue_module);
    transform_module.addImport("rules", rules_module);

    const decoy_module = b.createModule(.{
        .root_source_file = b.path("src/decoy/decoy.zig"),
        .target = target,
        .optimize = optimize,
    });
    decoy_module.addImport("cleavage", cleavage_module);
    decoy_module.addImport("fasta", fasta_module);
    decoy_module.addImport("identity", identity_module);
    decoy_module.addImport("digest", digest_module);
    decoy_module.addImport("mass", mass_module);
    decoy_module.addImport("random", random_module);
    decoy_module.addImport("residue", residue_module);
    decoy_module.addImport("rules", rules_module);
    decoy_module.addImport("sort", sort_module);
    decoy_module.addImport("transform", transform_module);
    command_module.addImport("decoy", decoy_module);

    package_module.addImport("random", random_module);
    package_module.addImport("transform", transform_module);
    package_module.addImport("decoy", decoy_module);

    const decoy_command_module = b.createModule(.{
        .root_source_file = b.path("src/decoy/command.zig"),
        .target = target,
        .optimize = optimize,
    });
    decoy_command_module.addImport("cli", cli_module);
    decoy_command_module.addImport("command", command_module);
    decoy_command_module.addImport("decoy", decoy_module);
    decoy_command_module.addImport("definition", definition_module);
    decoy_command_module.addImport("digest", digest_module);
    decoy_command_module.addImport("rules", rules_module);

    const check_module = b.createModule(.{
        .root_source_file = b.path("src/check/check.zig"),
        .target = target,
        .optimize = optimize,
    });
    check_module.addImport("decoy", decoy_module);
    check_module.addImport("fasta", fasta_module);
    check_module.addImport("identity", identity_module);
    package_module.addImport("check", check_module);

    const check_command_module = b.createModule(.{
        .root_source_file = b.path("src/check/command.zig"),
        .target = target,
        .optimize = optimize,
    });
    check_command_module.addImport("check", check_module);
    check_command_module.addImport("cli", cli_module);
    check_command_module.addImport("command", command_module);
    check_command_module.addImport("decoy", decoy_module);
    check_command_module.addImport("definition", definition_module);

    const space_module = b.createModule(.{
        .root_source_file = b.path("src/space.zig"),
        .target = target,
        .optimize = optimize,
    });
    space_module.addImport("cleavage", cleavage_module);
    space_module.addImport("decoy", decoy_module);
    space_module.addImport("digest", digest_module);
    space_module.addImport("fasta", fasta_module);
    space_module.addImport("mass", mass_module);
    space_module.addImport("mods", mods_module);
    space_module.addImport("residue", residue_module);
    space_module.addImport("rules", rules_module);
    package_module.addImport("space", space_module);

    const space_command_module = b.createModule(.{
        .root_source_file = b.path("src/space_command.zig"),
        .target = target,
        .optimize = optimize,
    });
    space_command_module.addImport("cli", cli_module);
    space_command_module.addImport("command", command_module);
    space_command_module.addImport("definition", definition_module);
    space_command_module.addImport("mass", mass_module);
    space_command_module.addImport("mods", mods_module);
    space_command_module.addImport("output", output_module);
    space_command_module.addImport("rules", rules_module);
    space_command_module.addImport("space", space_module);

    const mods_command_module = b.createModule(.{
        .root_source_file = b.path("src/mods_command.zig"),
        .target = target,
        .optimize = optimize,
    });
    mods_command_module.addImport("cli", cli_module);
    mods_command_module.addImport("command", command_module);
    mods_command_module.addImport("mass", mass_module);
    mods_command_module.addImport("mods", mods_module);

    const executable_module = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
        .strip = optimize == .ReleaseFast,
    });
    executable_module.addImport("zpx", package_module);
    executable_module.addImport("cli", cli_module);
    executable_module.addImport("command", command_module);
    executable_module.addImport("rules_command", rules_command_module);
    executable_module.addImport("decoy_command", decoy_command_module);
    executable_module.addImport("check_command", check_command_module);
    executable_module.addImport("mods_command", mods_command_module);
    executable_module.addImport("space_command", space_command_module);

    const executable = b.addExecutable(.{
        .name = "zpx",
        .root_module = executable_module,
    });
    b.installArtifact(executable);

    const test_module = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
    });
    test_module.addImport("zpx", package_module);
    test_module.addImport("cli", cli_module);
    test_module.addImport("command", command_module);
    test_module.addImport("rules_command", rules_command_module);
    test_module.addImport("decoy_command", decoy_command_module);
    test_module.addImport("check_command", check_command_module);
    test_module.addImport("mods_command", mods_command_module);
    test_module.addImport("space_command", space_command_module);

    const tests = b.addTest(.{ .root_module = test_module });
    const run_tests = b.addRunArtifact(tests);
    const test_step = b.step("test", "Run the root tests");
    test_step.dependOn(&run_tests.step);

    const fasta_tests = b.addTest(.{ .root_module = fasta_module });
    const run_fasta_tests = b.addRunArtifact(fasta_tests);
    test_step.dependOn(&run_fasta_tests.step);

    const output_tests = b.addTest(.{ .root_module = output_module });
    const run_output_tests = b.addRunArtifact(output_tests);
    test_step.dependOn(&run_output_tests.step);

    const residue_tests = b.addTest(.{ .root_module = residue_module });
    const run_residue_tests = b.addRunArtifact(residue_tests);
    test_step.dependOn(&run_residue_tests.step);

    const mass_tests = b.addTest(.{ .root_module = mass_module });
    const run_mass_tests = b.addRunArtifact(mass_tests);
    test_step.dependOn(&run_mass_tests.step);

    const mods_command_tests = b.addTest(.{ .root_module = mods_command_module });
    const run_mods_command_tests = b.addRunArtifact(mods_command_tests);
    test_step.dependOn(&run_mods_command_tests.step);

    const mods_tests = b.addTest(.{ .root_module = mods_module });
    const run_mods_tests = b.addRunArtifact(mods_tests);
    test_step.dependOn(&run_mods_tests.step);

    const rules_tests = b.addTest(.{ .root_module = rules_module });
    const run_rules_tests = b.addRunArtifact(rules_tests);
    test_step.dependOn(&run_rules_tests.step);

    const compare_tests = b.addTest(.{ .root_module = compare_module });
    const run_compare_tests = b.addRunArtifact(compare_tests);
    test_step.dependOn(&run_compare_tests.step);

    const sort_tests = b.addTest(.{ .root_module = sort_module });
    const run_sort_tests = b.addRunArtifact(sort_tests);
    test_step.dependOn(&run_sort_tests.step);

    const identity_tests = b.addTest(.{ .root_module = identity_module });
    const run_identity_tests = b.addRunArtifact(identity_tests);
    test_step.dependOn(&run_identity_tests.step);

    const random_tests = b.addTest(.{ .root_module = random_module });
    const run_random_tests = b.addRunArtifact(random_tests);
    test_step.dependOn(&run_random_tests.step);

    const transform_tests = b.addTest(.{ .root_module = transform_module });
    const run_transform_tests = b.addRunArtifact(transform_tests);
    test_step.dependOn(&run_transform_tests.step);

    const space_tests = b.addTest(.{ .root_module = space_module });
    const run_space_tests = b.addRunArtifact(space_tests);
    test_step.dependOn(&run_space_tests.step);

    const cleavage_tests = b.addTest(.{ .root_module = cleavage_module });
    const run_cleavage_tests = b.addRunArtifact(cleavage_tests);
    test_step.dependOn(&run_cleavage_tests.step);

    const digest_test_module = b.createModule(.{
        .root_source_file = b.path("tests/test_digest.zig"),
        .target = target,
        .optimize = optimize,
    });
    digest_test_module.addImport("fasta", fasta_module);
    digest_test_module.addImport("cli", cli_module);
    digest_test_module.addImport("digest", digest_module);
    digest_test_module.addImport("command", command_module);
    digest_test_module.addImport("definition", definition_module);
    digest_test_module.addImport("cleavage", cleavage_module);
    digest_test_module.addImport("rules", rules_module);
    digest_test_module.addImport("mass", mass_module);
    digest_test_module.addImport("mods", mods_module);
    digest_test_module.addImport("residue", residue_module);
    digest_test_module.addImport("compare", compare_module);
    digest_test_module.addImport("rules_command", rules_command_module);

    const digest_tests = b.addTest(.{ .root_module = digest_test_module });
    const run_digest_tests = b.addRunArtifact(digest_tests);
    test_step.dependOn(&run_digest_tests.step);

    const decoy_test_module = b.createModule(.{
        .root_source_file = b.path("tests/test_decoy.zig"),
        .target = target,
        .optimize = optimize,
    });
    decoy_test_module.addImport("cli", cli_module);
    decoy_test_module.addImport("cleavage", cleavage_module);
    decoy_test_module.addImport("command", command_module);
    decoy_test_module.addImport("decoy", decoy_module);
    decoy_test_module.addImport("decoy_command", decoy_command_module);
    decoy_test_module.addImport("digest", digest_module);
    decoy_test_module.addImport("mass", mass_module);
    decoy_test_module.addImport("fasta", fasta_module);
    decoy_test_module.addImport("random", random_module);
    decoy_test_module.addImport("residue", residue_module);
    decoy_test_module.addImport("rules", rules_module);
    decoy_test_module.addImport("transform", transform_module);

    const decoy_tests = b.addTest(.{ .root_module = decoy_test_module });
    const run_decoy_tests = b.addRunArtifact(decoy_tests);
    test_step.dependOn(&run_decoy_tests.step);

    const check_test_module = b.createModule(.{
        .root_source_file = b.path("tests/test_check.zig"),
        .target = target,
        .optimize = optimize,
    });
    check_test_module.addImport("check", check_module);
    check_test_module.addImport("check_command", check_command_module);
    check_test_module.addImport("cli", cli_module);
    check_test_module.addImport("command", command_module);
    check_test_module.addImport("decoy", decoy_module);
    check_test_module.addImport("digest", digest_module);
    check_test_module.addImport("fasta", fasta_module);
    check_test_module.addImport("random", random_module);
    check_test_module.addImport("rules", rules_module);
    const check_tests = b.addTest(.{ .root_module = check_test_module });
    const run_check_tests = b.addRunArtifact(check_tests);
    test_step.dependOn(&run_check_tests.step);

    // Regenerates `src/unimod.zig` from a Unimod snapshot: zig build unimod -- UNIMOD_XML DATE
    const unimod_generator = b.addExecutable(.{
        .name = "unimod-generate",
        .root_module = b.createModule(.{
            .root_source_file = b.path("tools/unimod/generate.zig"),
            .target = b.graph.host,
            .optimize = .Debug,
            .imports = &.{.{ .name = "mass", .module = mass_module }},
        }),
    });
    const run_unimod_generator = b.addRunArtifact(unimod_generator);
    if (b.args) |args| run_unimod_generator.addArgs(args);
    run_unimod_generator.addArg(b.pathFromRoot("src/unimod.zig"));
    const unimod_step = b.step("unimod", "Regenerate src/unimod.zig from a Unimod snapshot: -- UNIMOD_XML DATE");
    unimod_step.dependOn(&run_unimod_generator.step);

    const mods_test_module = b.createModule(.{
        .root_source_file = b.path("tests/test_mods.zig"),
        .target = target,
        .optimize = optimize,
    });
    mods_test_module.addImport("cli", cli_module);
    mods_test_module.addImport("command", command_module);
    mods_test_module.addImport("definition", definition_module);
    mods_test_module.addImport("digest", digest_module);
    mods_test_module.addImport("fasta", fasta_module);
    mods_test_module.addImport("mass", mass_module);
    mods_test_module.addImport("mods", mods_module);
    mods_test_module.addImport("mods_command", mods_command_module);
    mods_test_module.addImport("rules", rules_module);
    const mods_integration_tests = b.addTest(.{ .root_module = mods_test_module });
    const run_mods_integration_tests = b.addRunArtifact(mods_integration_tests);
    test_step.dependOn(&run_mods_integration_tests.step);

    const space_test_module = b.createModule(.{
        .root_source_file = b.path("tests/test_space.zig"),
        .target = target,
        .optimize = optimize,
    });
    space_test_module.addImport("cleavage", cleavage_module);
    space_test_module.addImport("cli", cli_module);
    space_test_module.addImport("command", command_module);
    space_test_module.addImport("decoy", decoy_module);
    space_test_module.addImport("fasta", fasta_module);
    space_test_module.addImport("mass", mass_module);
    space_test_module.addImport("mods", mods_module);
    space_test_module.addImport("rules", rules_module);
    space_test_module.addImport("space", space_module);
    space_test_module.addImport("space_command", space_command_module);
    const space_integration_tests = b.addTest(.{ .root_module = space_test_module });
    const run_space_integration_tests = b.addRunArtifact(space_integration_tests);
    test_step.dependOn(&run_space_integration_tests.step);

    const example = b.addExecutable(.{
        .name = "digest_count",
        .root_module = b.createModule(.{
            .root_source_file = b.path("examples/digest_count.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{.{ .name = "zpx", .module = package_module }},
        }),
    });
    const run_example = b.addRunArtifact(example);
    run_example.addFileArg(b.path("tests/data/digest.fa"));
    run_example.addArg("trypsin");
    run_example.expectStdOutEqual("records=4\tresidues=19\tsites=4\tpeptides=7\n");
    test_step.dependOn(&run_example.step);
}
