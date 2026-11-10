//! Package root for zpx: protein FASTA in, exactly defined peptide sets and decoys out.
//!
//! The API may change without notice until a release promises it.

/// The version `build.zig.zon` declares.
pub const PRIVATE_VERSION = @import("build_options").version;

pub const fasta = @import("fasta");
pub const inputs = @import("inputs");
pub const rules = @import("rules");
pub const cleavage = @import("cleavage");
pub const digest = @import("digest");
pub const compare = @import("compare");
pub const definition = @import("definition");
pub const mass = @import("mass");
pub const mods = @import("mods");
pub const residue = @import("residue");
pub const random = @import("random");
pub const transform = @import("transform");
pub const decoy = @import("decoy");
pub const identity = @import("identity");
pub const overlap = @import("overlap");
pub const check = @import("check");
pub const space = @import("space");
pub const spill = @import("spill");
