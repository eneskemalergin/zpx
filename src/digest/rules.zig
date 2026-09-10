//! Named digestion profiles used by the digest command.

const std = @import("std");

/// Fixed-width membership set for residue bytes.
pub const ByteSet = struct {
    words: [4]u64 = .{ 0, 0, 0, 0 },

    fn init(bytes: []const u8) ByteSet {
        var result: ByteSet = .{};
        for (bytes) |byte| {
            result.words[byte >> 6] |= @as(u64, 1) << @intCast(byte & 63);
        }
        return result;
    }

    pub inline fn contains(self: ByteSet, byte: u8) bool {
        return self.words[byte >> 6] & (@as(u64, 1) << @intCast(byte & 63)) != 0;
    }
};

/// Rules handled by the specialized site scans.
pub const ScanRule = enum {
    expasy_trypsin,
    trypsin_p,
    lysc,
};

/// A rule that cuts after selected residues, with an optional next-residue restriction.
pub const ResidueRule = struct {
    cut_after: ByteSet,
    restrict_next: ByteSet = .{},
};

pub const Rule = union(enum) {
    scan: ScanRule,
    residue: ResidueRule,
};

/// The canonical identity has static lifetime; the profile owns no storage.
pub const Profile = struct {
    identity: []const u8,
    rule: Rule,
};

pub const ResolveError = error{
    UnknownProfile,
};

/// Resolves a profile name to its canonical identity and cleavage rule.
pub fn resolve(identity: []const u8) ResolveError!Profile {
    if (std.mem.eql(u8, identity, "expasy:trypsin")) {
        return .{
            .identity = "expasy:trypsin",
            .rule = .{ .scan = .expasy_trypsin },
        };
    }
    if (std.mem.eql(u8, identity, "expasy:trypsin_p")) {
        return .{
            .identity = "expasy:trypsin_p",
            .rule = .{ .scan = .trypsin_p },
        };
    }
    if (std.mem.eql(u8, identity, "expasy:lysc")) {
        return .{
            .identity = "expasy:lysc",
            .rule = .{ .scan = .lysc },
        };
    }
    if (std.mem.eql(u8, identity, "openms:Trypsin")) {
        return residue("openms:Trypsin", "KRX", "P");
    }
    if (std.mem.eql(u8, identity, "openms:Trypsin/P")) {
        return residue("openms:Trypsin/P", "KRX", "");
    }
    if (std.mem.eql(u8, identity, "openms:Lys-C")) {
        return residue("openms:Lys-C", "KX", "P");
    }
    if (std.mem.eql(u8, identity, "openms:Lys-C/P")) {
        return residue("openms:Lys-C/P", "KX", "");
    }
    return error.UnknownProfile;
}

fn residue(identity: []const u8, cut_after: []const u8, restrict_next: []const u8) Profile {
    return .{
        .identity = identity,
        .rule = .{ .residue = .{
            .cut_after = ByteSet.init(cut_after),
            .restrict_next = ByteSet.init(restrict_next),
        } },
    };
}

// --- Tests ---

test "[unit] - [profile resolver]: resolves the benchmark profile set" {
    const identities = [_][]const u8{
        "expasy:trypsin",
        "expasy:trypsin_p",
        "expasy:lysc",
        "openms:Trypsin",
        "openms:Trypsin/P",
        "openms:Lys-C",
        "openms:Lys-C/P",
    };
    for (identities) |identity| {
        const profile = try resolve(identity);
        try std.testing.expectEqualStrings(identity, profile.identity);
    }

    var mutable_identity = [_]u8{ 'o', 'p', 'e', 'n', 'm', 's', ':', 'T', 'r', 'y', 'p', 's', 'i', 'n' };
    const profile = try resolve(&mutable_identity);
    mutable_identity[0] = 'x';
    try std.testing.expectEqualStrings("openms:Trypsin", profile.identity);
    for ([_][]const u8{ "Trypsin", "expasy:Trypsin", "openms:trypsin" }) |unknown| {
        try std.testing.expectError(error.UnknownProfile, resolve(unknown));
    }
}
