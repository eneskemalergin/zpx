//! Package root for zpx: protein FASTA in, exactly defined peptide sets and decoys out.
//!
//! The API may change without notice until a release promises it.

const std = @import("std");

pub const version: std.SemanticVersion = std.SemanticVersion.parse(@import("build_options").version) catch
    @compileError("build.zig.zon's version is not a semantic version");

pub const failure = @import("failure.zig");
pub const fasta = @import("fasta.zig");
pub const streams = @import("streams.zig");
pub const mzpithos = @import("mzpithos.zig");
pub const rules = @import("rules.zig");
pub const digest = @import("digest.zig");
pub const definition = @import("definition.zig");
pub const mass = @import("mass.zig");
pub const mods = @import("mods.zig");
pub const decoy = @import("decoy.zig");
pub const overlap = @import("overlap.zig");
pub const check = @import("check.zig");
pub const space = @import("space.zig");
pub const spill = @import("spill.zig");

// --- Tests ---

test "[integration] - [package]: every module the root lists, and the row writer they share, resolves in the package" {
    std.testing.refAllDecls(@This());
    _ = @import("tsv.zig");
}
