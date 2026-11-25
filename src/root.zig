//! Package root for zpx: protein FASTA in, exactly defined peptide sets and decoys out.
//!
//! The API may change without notice until a release promises it.

const std = @import("std");

pub const version: std.SemanticVersion = std.SemanticVersion.parse(@import("build_options").version) catch
    @compileError("build.zig.zon's version is not a semantic version");

pub const fasta = @import("fasta.zig");
pub const inputs = @import("inputs.zig");
pub const rules = @import("rules/rules.zig");
pub const rules_job = @import("rules/job.zig");
pub const cleavage = @import("digest/cleavage.zig");
pub const digest = @import("digest/digest.zig");
pub const compare = @import("rules/compare.zig");
pub const definition = @import("definition.zig");
pub const document = @import("document.zig");
pub const output = @import("output.zig");
pub const mass = @import("mass.zig");
pub const catalog = @import("catalog/catalog.zig");
pub const mods = @import("mods/mods.zig");
pub const mods_job = @import("mods/job.zig");
pub const residue = @import("residue.zig");
pub const random = @import("random.zig");
pub const transform = @import("transform.zig");
pub const decoy = @import("decoy/decoy.zig");
pub const identity = @import("identity.zig");
pub const overlap = @import("overlap.zig");
pub const check = @import("check/check.zig");
pub const space = @import("space/space.zig");
pub const spill = @import("spill.zig");

test "[integration] - [package]: every module the root lists resolves in the package" {
    std.testing.refAllDecls(@This());
}
