//! Sorting in place: radix sorts by unsigned integer keys, a distribution of values into numbered
//! parts, and an introsort for wide values.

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

/// Sorts `items` ascending by `keyOf(item)`, stably, for keys of any spread: insertion below
/// `SMALL_RADIX` items, else a least-significant-digit radix sort over 11-bit digits that finds
/// the bits where keys differ first and skips each digit outside them, so it neither counts nor
/// moves for a digit every key shares. Its 2,048 counts live on the stack and stay in L1, unlike
/// 16-bit digits' 65,536, whose sweep costs more than a buffer of tens of thousands of items.
/// `scratch` holds at least `items.len` values and is not read before it is written.
pub fn radixSpread(comptime T: type, items: []T, scratch: []T, comptime keyOf: anytype) void {
    std.debug.assert(scratch.len >= items.len and items.len <= std.math.maxInt(u32));
    const Key = @typeInfo(@TypeOf(keyOf)).@"fn".return_type.?;
    if (items.len < 2) return;
    if (items.len <= SMALL_RADIX) {
        for (1..items.len) |at| {
            const item = items[at];
            var to = at;
            while (to > 0 and keyOf(items[to - 1]) > keyOf(item)) : (to -= 1) items[to] = items[to - 1];
            items[to] = item;
        }
        return;
    }
    const digit_bits = 11;
    const mask: Key = (1 << digit_bits) - 1;
    var varying: Key = 0;
    const first = keyOf(items[0]);
    for (items) |item| varying |= keyOf(item) ^ first;
    var from = items;
    var to = scratch[0..items.len];
    var shift: std.math.Log2IntCeil(Key) = 0;
    while (shift < @bitSizeOf(Key)) : (shift += digit_bits) {
        const s: std.math.Log2Int(Key) = @intCast(shift);
        if ((varying >> s) & mask == 0) continue;
        var counts: [1 << digit_bits]u32 = @splat(0);
        for (from) |item| counts[@intCast((keyOf(item) >> s) & mask)] += 1;
        var total: u32 = 0;
        for (&counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |item| {
            const at = &counts[@intCast((keyOf(item) >> s) & mask)];
            to[at.*] = item;
            at.* += 1;
        }
        std.mem.swap([]T, &from, &to);
    }
    if (from.ptr != items.ptr) @memcpy(items, from);
}

/// Below this many items, `radixSpread` inserts.
pub const SMALL_RADIX = 32;

/// `radix` with its scratch and counts allocated for the one call.
pub fn radixAlloc(allocator: std.mem.Allocator, comptime T: type, comptime digit_bits: comptime_int, items: []T, comptime keyOf: anytype) error{OutOfMemory}!void {
    const scratch = try allocator.alloc(T, items.len);
    defer allocator.free(scratch);
    const counts = try allocator.alloc(u32, 1 << digit_bits);
    defer allocator.free(counts);
    radix(T, digit_bits, items, scratch, counts, keyOf);
}

/// Sorts `items` by `order.lessThan`: an introsort that moves whole values and inserts by
/// shifting. Values here are wide, and `std.sort` swaps them byte by byte.
pub fn introsort(comptime T: type, items: []T, order: anytype) void {
    if (items.len < 2) return;
    introsortDepth(T, items, order, 2 * std.math.log2_int(usize, items.len));
}

/// The most parts `distribute` takes.
pub const MAX_PARTS = 2048;

/// Moves every item to its part, `digit.of(item)`, in place, the parts in increasing order: each
/// item goes straight to its part, the one it displaces taking its turn. `ends` comes back with
/// where each part ends.
pub fn distribute(comptime T: type, items: []T, ends: []u32, digit: anytype) void {
    std.debug.assert(ends.len <= MAX_PARTS);
    @memset(ends, 0);
    for (items) |item| ends[digit.of(item)] += 1;
    var heads_buffer: [MAX_PARTS]u32 = undefined;
    const heads = heads_buffer[0..ends.len];
    var total: u32 = 0;
    for (heads, ends) |*head, *end| {
        head.* = total;
        total += end.*;
        end.* = total;
    }
    for (0..ends.len) |part| {
        while (heads[part] < ends[part]) {
            var value = items[heads[part]];
            var key = digit.of(value);
            while (key != part) {
                const displaced = items[heads[key]];
                items[heads[key]] = value;
                heads[key] += 1;
                value = displaced;
                key = digit.of(value);
            }
            items[heads[part]] = value;
            heads[part] += 1;
        }
    }
}

fn introsortDepth(comptime T: type, all: []T, order: anytype, depth_limit: usize) void {
    var items = all;
    var depth = depth_limit;
    while (items.len > 16) {
        if (depth == 0) {
            const Context = struct {
                items: []T,
                order: @TypeOf(order),

                pub fn lessThan(self: @This(), a: usize, b: usize) bool {
                    return self.order.lessThan(&self.items[a], &self.items[b]);
                }

                pub fn swap(self: @This(), a: usize, b: usize) void {
                    std.mem.swap(T, &self.items[a], &self.items[b]);
                }
            };
            std.sort.heapContext(0, items.len, Context{ .items = items, .order = order });
            return;
        }
        depth -= 1;
        // Median of three to the front as the pivot, then a Hoare partition around it.
        const middle = items.len / 2;
        const last = items.len - 1;
        if (order.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        if (order.lessThan(&items[last], &items[middle])) {
            swapValues(T, items, last, middle);
            if (order.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        }
        swapValues(T, items, 0, middle);
        var low: usize = 1;
        var high: usize = last;
        while (true) {
            while (order.lessThan(&items[low], &items[0])) low += 1;
            while (order.lessThan(&items[0], &items[high])) high -= 1;
            if (low >= high) break;
            swapValues(T, items, low, high);
            low += 1;
            high -= 1;
        }
        swapValues(T, items, 0, high);
        // Recurse into the smaller side, loop on the larger.
        if (high < items.len - high) {
            introsortDepth(T, items[0..high], order, depth);
            items = items[high + 1 ..];
        } else {
            introsortDepth(T, items[high + 1 ..], order, depth);
            items = items[0..high];
        }
    }
    if (items.len < 2) return;
    for (1..items.len) |i| {
        if (!order.lessThan(&items[i], &items[i - 1])) continue;
        const value = items[i];
        var j = i;
        while (j > 0 and order.lessThan(&value, &items[j - 1])) : (j -= 1) items[j] = items[j - 1];
        items[j] = value;
    }
}

fn swapValues(comptime T: type, items: []T, a: usize, b: usize) void {
    const value = items[a];
    items[a] = items[b];
    items[b] = value;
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

test "[property] - [radix sort]: radixSpread sorts as a stable comparison sort does, for keys of any spread" {
    const Pair = struct { key: u64, index: u64 };
    const Keys = struct {
        fn of(pair: Pair) u64 {
            return pair.key;
        }
        fn less(_: void, a: Pair, b: Pair) bool {
            return a.key < b.key;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x2b11);
    const random = prng.random();
    var items: [3000]Pair = undefined;
    var expected: [3000]Pair = undefined;
    var scratch: [3000]Pair = undefined;
    // Keys equal in every bit, in low bits only, in high bits only, spread everywhere.
    for ([_]u64{ 0, 7, 0xffff_0000_0000_0000, std.math.maxInt(u64) }) |spread| {
        for ([_]usize{ 0, 1, 2, SMALL_RADIX, SMALL_RADIX + 1, 100, 2047, 3000 }) |len| {
            for (items[0..len], 0..) |*item, index| item.* = .{ .key = random.int(u64) & spread | 0x0101, .index = index };
            @memcpy(expected[0..len], items[0..len]);
            std.sort.insertion(Pair, expected[0..len], {}, Keys.less);
            radixSpread(Pair, items[0..len], &scratch, Keys.of);
            try std.testing.expectEqualSlices(Pair, expected[0..len], items[0..len]);
        }
    }
}

test "[unit] - [introsort]: sorts any input, duplicates and runs included" {
    const Order = struct {
        fn lessThan(_: @This(), a: *const u32, b: *const u32) bool {
            return a.* < b.*;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x5017);
    const random = prng.random();
    var values: [3000]u32 = undefined;
    var expected: [3000]u32 = undefined;
    for (0..300) |trial| {
        const len = random.uintLessThan(usize, values.len);
        const spread = 1 + random.uintLessThan(u32, 50) * @as(u32, @intCast(trial % 3));
        for (values[0..len], 0..) |*value, index| value.* = switch (trial % 4) {
            0 => random.uintLessThan(u32, spread + 1),
            1 => @intCast(index),
            2 => @intCast(len - index),
            else => random.int(u32),
        };
        @memcpy(expected[0..len], values[0..len]);
        std.sort.pdq(u32, expected[0..len], {}, std.sort.asc(u32));
        introsort(u32, values[0..len], Order{});
        try std.testing.expectEqualSlices(u32, expected[0..len], values[0..len]);
    }
    // The depth limit sends a hostile input to the heap sort; it still sorts.
    for (values[0..64], 0..) |*value, index| value.* = @intCast(64 - index);
    introsortDepth(u32, values[0..64], Order{}, 0);
    for (values[0..64], 1..) |value, want| try std.testing.expectEqual(@as(u32, @intCast(want)), value);
}
