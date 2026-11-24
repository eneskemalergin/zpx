//! Package root for zpx: protein FASTA in, exactly defined peptide sets and decoys out.
//!
//! The API may change without notice until a release promises it.

const std = @import("std");

pub const version: std.SemanticVersion = std.SemanticVersion.parse(@import("build_options").version) catch
    @compileError("build.zig.zon's version is not a semantic version");

pub const fasta = @import("fasta");
pub const inputs = @import("inputs");
pub const rules = @import("rules");
pub const rules_job = @import("rules_job");
pub const cleavage = @import("cleavage");
pub const digest = @import("digest");
pub const compare = @import("compare");
pub const definition = @import("definition");
pub const mass = @import("mass");
pub const catalog = @import("catalog");
pub const mods = @import("mods");
pub const mods_job = @import("mods_job");
pub const residue = @import("residue");
pub const random = @import("random");
pub const transform = @import("transform");
pub const decoy = @import("decoy");
pub const identity = @import("identity");
pub const overlap = @import("overlap");
pub const check = @import("check");
pub const space = @import("space");
pub const spill = @import("spill");

test "[integration] - [package]: every module the root lists resolves in the package" {
    std.testing.refAllDecls(@This());
}
