//! Sorting by unsigned integer keys.

const std = @import("std");

/// Sorts `items` ascending by `keyOf(item)`, stably: a least-significant-digit radix sort over
/// the key's `digit_bits`-bit digits, skipping each digit every key shares. `scratch` holds at
/// least `items.len` values and `counts` exactly `1 << digit_bits`; neither is read before it is
/// written.
pub fn radix(comptime T: type, comptime digit_bits: comptime_int, items: []T, scratch: []T, counts: []u32, comptime keyOf: anytype) void {
    if (items.len == 0) return;
    const Key = @typeInfo(@TypeOf(keyOf)).@"fn".return_type.?;
    const Digit = std.meta.Int(.unsigned, digit_bits);
    std.debug.assert(counts.len == 1 << digit_bits and scratch.len >= items.len and items.len <= std.math.maxInt(u32));
    var from = items;
    var to = scratch[0..items.len];
    comptime var shift = 0;
    inline while (shift < @bitSizeOf(Key)) : (shift += digit_bits) {
        @memset(counts, 0);
        for (from) |item| counts[@as(Digit, @truncate(keyOf(item) >> shift))] += 1;
        // A digit every key shares leaves the order as it is.
        if (counts[@as(Digit, @truncate(keyOf(from[0]) >> shift))] != from.len) {
            var total: u32 = 0;
            for (counts) |*count| {
                const here = count.*;
                count.* = total;
                total += here;
            }
            for (from) |item| {
                const digit = @as(Digit, @truncate(keyOf(item) >> shift));
                to[counts[digit]] = item;
                counts[digit] += 1;
            }
            std.mem.swap([]T, &from, &to);
        }
    }
    if (from.ptr != items.ptr) @memcpy(items, from);
}

/// `radix` with its scratch and counts allocated for the one call.
pub fn radixAlloc(allocator: std.mem.Allocator, comptime T: type, comptime digit_bits: comptime_int, items: []T, comptime keyOf: anytype) error{OutOfMemory}!void {
    const scratch = try allocator.alloc(T, items.len);
    defer allocator.free(scratch);
    const counts = try allocator.alloc(u32, 1 << digit_bits);
    defer allocator.free(counts);
    radix(T, digit_bits, items, scratch, counts, keyOf);
}

// --- Tests ---

test "[property] - [radix sort]: sorts as a stable comparison sort does" {
    const Pair = struct { key: u32, index: u32 };
    const Keys = struct {
        fn of(pair: Pair) u32 {
            return pair.key;
        }
        fn less(_: void, a: Pair, b: Pair) bool {
            return a.key < b.key;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x50f7);
    const random = prng.random();
    var items: [600]Pair = undefined;
    var expected: [600]Pair = undefined;
    var scratch: [600]Pair = undefined;
    var counts: [256]u32 = undefined;
    for ([_]u32{ 1, 7, 1 << 12, std.math.maxInt(u32) }) |range| {
        for (0..items.len) |len| {
            if (len % 37 != 0) continue;
            for (items[0..len], 0..) |*item, index| item.* = .{ .key = random.uintAtMost(u32, range), .index = @intCast(index) };
            @memcpy(expected[0..len], items[0..len]);
            std.sort.insertion(Pair, expected[0..len], {}, Keys.less);
            radix(Pair, 8, items[0..len], &scratch, &counts, Keys.of);
            try std.testing.expectEqualSlices(Pair, expected[0..len], items[0..len]);
        }
    }
}
