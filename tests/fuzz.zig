//! Drives the fuzz targets of the parsers of outside bytes. Each target runs on its corpus under
//! `std.testing.fuzz`, then on a fixed number of seeded mutations of that corpus, so every
//! `zig build test` searches past the corpus. `zig build test -Dfuzz-rounds=N` sets the number.

const std = @import("std");

const options = @import("fuzz_options");

/// The most bytes one part of a mutated input holds.
pub const max_part = 4096;

/// A target: it reads each part of its input with one `Smith.slice`.
pub const Target = fn (void, *std.testing.Smith) anyerror!void;

/// Runs `target` on every corpus entry, then on `fuzz-rounds` mutations of them. A failing
/// mutation prints its parts before the error returns.
pub fn run(comptime target: Target, comptime corpus: []const []const []const u8) !void {
    const encoded = comptime blk: {
        var entries: [corpus.len][]const u8 = undefined;
        for (corpus, &entries) |parts, *entry| entry.* = encode(parts);
        break :blk entries;
    };
    try std.testing.fuzz({}, target, .{ .corpus = &encoded });

    var prng = std.Random.DefaultPrng.init(0xf022);
    const random = prng.random();
    var parts: [4][max_part]u8 = undefined;
    var lens: [4]usize = undefined;
    var input: [4 * (4 + max_part)]u8 = undefined;
    for (0..options.rounds) |_| {
        const entry = corpus[random.uintLessThan(usize, corpus.len)];
        var len: usize = 0;
        for (entry, 0..) |part, index| {
            lens[index] = mutate(random, part, &parts[index]);
            std.mem.writeInt(u32, input[len..][0..4], @intCast(lens[index]), .little);
            @memcpy(input[len + 4 ..][0..lens[index]], parts[index][0..lens[index]]);
            len += 4 + lens[index];
        }
        var smith: std.testing.Smith = .{ .in = input[0..len] };
        target({}, &smith) catch |err| {
            for (0..entry.len) |index| std.debug.print("part {d}: \"{f}\"\n", .{ index, std.zig.fmtString(parts[index][0..lens[index]]) });
            return err;
        };
    }
}

/// The corpus form of one input: each part's length as a little-endian `u32`, then its bytes.
fn encode(comptime parts: []const []const u8) []const u8 {
    var bytes: []const u8 = "";
    for (parts) |part| bytes = bytes ++ std.mem.toBytes(std.mem.nativeToLittle(u32, part.len)) ++ part;
    return bytes;
}

/// Letters a swap puts in: residues, ambiguity codes, and lowercase.
const letters = "ACDEFGHIKLMNPQRSTVWYBJOUXZacdkmnrst";

/// Bytes that carry meaning in FASTA, JSON, and declarations, so mutations reach past syntax.
const tokens = "\n\r\t >[]{}\":,@^-+.0123456789eEAKRPCMNQGXBJZUOakr\x00\x01\x7f\xff";

/// Copies `part` into `out` and changes it in one place, or in a few with falling odds: a letter
/// replaced by a letter, a byte replaced by any byte or a token, a byte inserted, a range
/// removed, or a range copied over another place. Letter swaps keep most documents well formed,
/// so mutations reach past the syntax into what the parsers accept.
fn mutate(random: std.Random, part: []const u8, out: *[max_part]u8) usize {
    var len: usize = @min(part.len, out.len);
    @memcpy(out[0..len], part[0..len]);
    var changes: usize = 1;
    while (changes < 8 and random.uintLessThan(u8, 3) == 0) changes += 1;
    for (0..changes) |_| {
        switch (random.uintLessThan(u8, 8)) {
            5, 6, 7 => if (len > 0) {
                const at = random.uintLessThan(usize, len);
                if (std.ascii.isAlphabetic(out[at])) out[at] = letters[random.uintLessThan(usize, letters.len)];
            },
            0 => if (len > 0) {
                out[random.uintLessThan(usize, len)] = random.int(u8);
            },
            1 => if (len > 0) {
                out[random.uintLessThan(usize, len)] = tokens[random.uintLessThan(usize, tokens.len)];
            },
            2 => if (len < out.len) {
                const at = random.uintAtMost(usize, len);
                std.mem.copyBackwards(u8, out[at + 1 .. len + 1], out[at..len]);
                out[at] = tokens[random.uintLessThan(usize, tokens.len)];
                len += 1;
            },
            3 => if (len > 0) {
                const at = random.uintLessThan(usize, len);
                const end = at + 1 + random.uintLessThan(usize, @min(len - at, 16));
                std.mem.copyForwards(u8, out[at .. len - (end - at)], out[end..len]);
                len -= end - at;
            },
            else => if (len > 0) {
                const from = random.uintLessThan(usize, len);
                const count = 1 + random.uintLessThan(usize, @min(len - from, 32));
                const to = random.uintLessThan(usize, len);
                const moved = @min(count, len - to);
                var chunk: [32]u8 = undefined;
                @memcpy(chunk[0..moved], out[from..][0..moved]);
                @memcpy(out[to..][0..moved], chunk[0..moved]);
            },
        }
    }
    return len;
}
