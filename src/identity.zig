//! Peptide identity: sorted sets of distinct peptides under an identity policy.
//!
//! Peptides are spans of one residue store, so a set costs 16 bytes per peptide besides the
//! residues it borrows. A set is sorted once and answers membership by binary search and overlap
//! by merging; peptides are compared by their residues, never by hashes. Peptides hold no zero
//! byte, which orders a shorter peptide before a longer one it begins.

const std = @import("std");

/// How two peptides compare.
pub const Policy = enum {
    /// Equal bytes.
    exact,
    /// Equal after mapping I to L, which mass cannot tell apart.
    il,

    inline fn fold(self: Policy, byte: u8) u8 {
        return if (self == .il and byte == 'I') 'L' else byte;
    }
};

/// A span of a residue store.
pub const Span = struct {
    offset: u32,
    len: u32,
};

/// Residues of many peptides or proteins, held once.
pub const Store = struct {
    allocator: std.mem.Allocator,
    residues: std.ArrayList(u8) = .empty,

    pub fn init(allocator: std.mem.Allocator) Store {
        return .{ .allocator = allocator };
    }

    pub fn deinit(self: *Store) void {
        self.residues.deinit(self.allocator);
    }

    /// Appends `bytes` and returns where they start. A store holds less than 4 GiB.
    pub fn append(self: *Store, bytes: []const u8) error{ OutOfMemory, InputTooLarge }!u32 {
        const start = self.residues.items.len;
        if (bytes.len > std.math.maxInt(u32) - start) return error.InputTooLarge;
        try self.residues.appendSlice(self.allocator, bytes);
        return @intCast(start);
    }
};

/// A peptide's first 8 bytes, folded, as a big-endian integer padded with zero bytes: integer
/// order is byte order, and a shorter peptide sorts before a longer one it begins.
const Key = struct {
    prefix: u64,
    span: Span,
};

/// The distinct peptides among some spans of a store, in byte order under the policy.
pub const PeptideSet = struct {
    allocator: std.mem.Allocator,
    residues: []const u8,
    policy: Policy,
    keys: []Key,

    /// Sorts `spans` of `residues` and keeps one span per distinct peptide. The set borrows
    /// `residues`, which must not change while it lives.
    pub fn init(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy) error{OutOfMemory}!PeptideSet {
        const keys = try allocator.alloc(Key, spans.len);
        errdefer allocator.free(keys);
        for (keys, spans) |*key, span| key.* = .{ .prefix = prefixOf(residues[span.offset..][0..span.len], policy), .span = span };
        try sortKeys(allocator, keys, residues, policy);
        var kept: usize = 0;
        for (keys) |key| {
            if (kept > 0 and compareKeys(residues, policy, keys[kept - 1], key) == .eq) continue;
            keys[kept] = key;
            kept += 1;
        }
        const exact = allocator.realloc(keys, kept) catch keys[0..kept];
        return .{ .allocator = allocator, .residues = residues, .policy = policy, .keys = exact };
    }

    pub fn deinit(self: *PeptideSet) void {
        self.allocator.free(self.keys);
    }

    /// The peptides of several sets over one store, under one policy, as one set: a merge of
    /// sorted sets, with no new sort.
    pub fn merge(allocator: std.mem.Allocator, sets: []const *const PeptideSet) error{OutOfMemory}!PeptideSet {
        std.debug.assert(sets.len > 0);
        var total: usize = 0;
        for (sets) |set| total += set.keys.len;
        var merged = try allocator.alloc(Key, total);
        errdefer allocator.free(merged);
        const first = sets[0];
        var len: usize = 0;
        var cursors: [8]usize = @splat(0);
        std.debug.assert(sets.len <= cursors.len);
        while (true) {
            // The smallest next key among the sets.
            var best: ?usize = null;
            for (sets, 0..) |set, index| {
                std.debug.assert(set.residues.ptr == first.residues.ptr and set.policy == first.policy);
                if (cursors[index] == set.keys.len) continue;
                if (best == null or compareKeys(first.residues, first.policy, set.keys[cursors[index]], sets[best.?].keys[cursors[best.?]]) == .lt) best = index;
            }
            const chosen = best orelse break;
            const key = sets[chosen].keys[cursors[chosen]];
            cursors[chosen] += 1;
            if (len > 0 and compareKeys(first.residues, first.policy, merged[len - 1], key) == .eq) continue;
            merged[len] = key;
            len += 1;
        }
        merged = allocator.realloc(merged, len) catch merged[0..len];
        return .{ .allocator = allocator, .residues = first.residues, .policy = first.policy, .keys = merged };
    }

    /// The spans of the set's peptides, one per peptide; the caller frees them.
    pub fn distinctSpans(self: *const PeptideSet, allocator: std.mem.Allocator) error{OutOfMemory}![]Span {
        const result = try allocator.alloc(Span, self.keys.len);
        for (result, self.keys) |*span, key| span.* = key.span;
        return result;
    }

    pub fn count(self: *const PeptideSet) usize {
        return self.keys.len;
    }

    /// The `index`th peptide in order, as stored (not folded).
    pub fn peptide(self: *const PeptideSet, index: usize) []const u8 {
        const span = self.keys[index].span;
        return self.residues[span.offset..][0..span.len];
    }

    /// Whether the set holds `query` under its policy.
    pub fn contains(self: *const PeptideSet, query: []const u8) bool {
        const probe = Key{ .prefix = prefixOf(query, self.policy), .span = undefined };
        var low: usize = 0;
        var high = self.keys.len;
        while (low < high) {
            const middle = low + (high - low) / 2;
            switch (compareTo(self.residues, self.policy, self.keys[middle], probe, query)) {
                .lt => low = middle + 1,
                .gt => high = middle,
                .eq => return true,
            }
        }
        return false;
    }

    /// How many peptides of `self` are also in `other`. Both sets must share a policy; they may
    /// borrow different stores.
    pub fn countShared(self: *const PeptideSet, other: *const PeptideSet) usize {
        std.debug.assert(self.policy == other.policy);
        var shared: usize = 0;
        var i: usize = 0;
        var j: usize = 0;
        while (i < self.keys.len and j < other.keys.len) {
            switch (compareAcross(self, i, other, j)) {
                .lt => i += 1,
                .gt => j += 1,
                .eq => {
                    shared += 1;
                    i += 1;
                    j += 1;
                },
            }
        }
        return shared;
    }
};

/// Byte order under the policy: a least-significant-digit radix sort on the prefixes, skipping
/// digits every key shares, then a comparison sort inside each run of equal prefixes where a
/// peptide is longer than its prefix.
fn sortKeys(allocator: std.mem.Allocator, keys: []Key, residues: []const u8, policy: Policy) error{OutOfMemory}!void {
    const context = SortContext{ .residues = residues, .policy = policy };
    if (keys.len < 256) return std.sort.pdq(Key, keys, context, SortContext.lessThan);
    const scratch = try allocator.alloc(Key, keys.len);
    defer allocator.free(scratch);
    var from = keys;
    var to = scratch;
    for (0..8) |digit| {
        const shift: u6 = @intCast(digit * 8);
        var counts: [256]usize = @splat(0);
        for (from) |key| counts[@as(u8, @truncate(key.prefix >> shift))] += 1;
        if (std.mem.indexOfScalar(usize, &counts, from.len) != null) continue;
        var total: usize = 0;
        for (&counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |key| {
            const bucket = @as(u8, @truncate(key.prefix >> shift));
            to[counts[bucket]] = key;
            counts[bucket] += 1;
        }
        std.mem.swap([]Key, &from, &to);
    }
    if (from.ptr != keys.ptr) @memcpy(keys, from);
    var start: usize = 0;
    while (start < keys.len) {
        var end = start + 1;
        var longer = keys[start].span.len > 8;
        while (end < keys.len and keys[end].prefix == keys[start].prefix) : (end += 1) longer = longer or keys[end].span.len > 8;
        if (end - start > 1 and longer) std.sort.pdq(Key, keys[start..end], context, SortContext.lessThan);
        start = end;
    }
}

fn prefixOf(bytes: []const u8, policy: Policy) u64 {
    var prefix: u64 = 0;
    for (0..8) |index| {
        const byte: u64 = if (index < bytes.len) policy.fold(bytes[index]) else 0;
        prefix = (prefix << 8) | byte;
    }
    return prefix;
}

/// Byte order under the policy: first by prefix, then by the bytes after the first 8.
fn compareBytes(a_prefix: u64, a: []const u8, b_prefix: u64, b: []const u8, policy: Policy) std.math.Order {
    if (a_prefix != b_prefix) return std.math.order(a_prefix, b_prefix);
    if (a.len <= 8 or b.len <= 8) return std.math.order(a.len, b.len);
    const shorter = @min(a.len, b.len);
    for (a[8..shorter], b[8..shorter]) |x, y| {
        const fx = policy.fold(x);
        const fy = policy.fold(y);
        if (fx != fy) return std.math.order(fx, fy);
    }
    return std.math.order(a.len, b.len);
}

fn compareKeys(residues: []const u8, policy: Policy, a: Key, b: Key) std.math.Order {
    return compareBytes(a.prefix, residues[a.span.offset..][0..a.span.len], b.prefix, residues[b.span.offset..][0..b.span.len], policy);
}

fn compareTo(residues: []const u8, policy: Policy, key: Key, probe: Key, query: []const u8) std.math.Order {
    return compareBytes(key.prefix, residues[key.span.offset..][0..key.span.len], probe.prefix, query, policy);
}

fn compareAcross(a: *const PeptideSet, i: usize, b: *const PeptideSet, j: usize) std.math.Order {
    return compareBytes(a.keys[i].prefix, a.peptide(i), b.keys[j].prefix, b.peptide(j), a.policy);
}

const SortContext = struct {
    residues: []const u8,
    policy: Policy,

    fn lessThan(self: SortContext, a: Key, b: Key) bool {
        return compareKeys(self.residues, self.policy, a, b) == .lt;
    }
};

// --- Tests ---

const OracleSet = struct {
    items: std.ArrayList([]u8) = .empty,

    fn deinit(self: *OracleSet, allocator: std.mem.Allocator) void {
        for (self.items.items) |item| allocator.free(item);
        self.items.deinit(allocator);
    }

    /// Folded copies, sorted and distinct: the plainest form of the set.
    fn build(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy) !OracleSet {
        var set: OracleSet = .{};
        errdefer set.deinit(allocator);
        for (spans) |span| {
            const copy = try allocator.dupe(u8, residues[span.offset..][0..span.len]);
            for (copy) |*byte| byte.* = policy.fold(byte.*);
            try set.items.append(allocator, copy);
        }
        std.mem.sort([]u8, set.items.items, {}, struct {
            fn lessThan(_: void, a: []u8, b: []u8) bool {
                return std.mem.order(u8, a, b) == .lt;
            }
        }.lessThan);
        var kept: usize = 0;
        for (set.items.items) |item| {
            if (kept > 0 and std.mem.eql(u8, set.items.items[kept - 1], item)) {
                allocator.free(item);
                continue;
            }
            set.items.items[kept] = item;
            kept += 1;
        }
        set.items.shrinkRetainingCapacity(kept);
        return set;
    }

    fn contains(self: *const OracleSet, query: []const u8, policy: Policy) bool {
        for (self.items.items) |item| {
            if (item.len != query.len) continue;
            var equal = true;
            for (item, query) |x, y| equal = equal and x == policy.fold(y);
            if (equal) return true;
        }
        return false;
    }
};

test "[property] - [identity]: sets, membership, and overlap equal sorted folded copies" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x1d);
    const random = prng.random();
    for (0..60) |_| {
        var store = Store.init(allocator);
        defer store.deinit();
        // Few letters and short lengths make equal peptides, shared prefixes, and I/L pairs common.
        const alphabet = if (random.boolean()) "ILK" else "ACDEFGHIKLMNPQRSTVWY";
        var spans: [2][]Span = undefined;
        // Up to 700 spans, so both the comparison sort and the radix sort run.
        for (&spans) |*list| list.* = try allocator.alloc(Span, random.uintLessThan(usize, 700));
        defer for (spans) |list| allocator.free(list);
        for (spans) |list| {
            for (list) |*span| {
                var bytes: [20]u8 = undefined;
                const len = 1 + random.uintLessThan(usize, if (random.boolean()) 4 else 20);
                for (bytes[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];
                span.* = .{ .offset = try store.append(bytes[0..len]), .len = @intCast(len) };
            }
        }
        for ([_]Policy{ .exact, .il }) |policy| {
            var a = try PeptideSet.init(allocator, store.residues.items, spans[0], policy);
            defer a.deinit();
            var b = try PeptideSet.init(allocator, store.residues.items, spans[1], policy);
            defer b.deinit();
            var oracle_a = try OracleSet.build(allocator, store.residues.items, spans[0], policy);
            defer oracle_a.deinit(allocator);
            var oracle_b = try OracleSet.build(allocator, store.residues.items, spans[1], policy);
            defer oracle_b.deinit(allocator);

            try std.testing.expectEqual(oracle_a.items.items.len, a.count());
            for (oracle_a.items.items, 0..) |item, index| {
                const got = a.peptide(index);
                try std.testing.expectEqual(item.len, got.len);
                for (item, got) |x, y| try std.testing.expectEqual(x, policy.fold(y));
            }
            var both = try PeptideSet.merge(allocator, &.{ &a, &b });
            defer both.deinit();
            const all_spans = try std.mem.concat(allocator, Span, &.{ spans[0], spans[1] });
            defer allocator.free(all_spans);
            var oracle_both = try OracleSet.build(allocator, store.residues.items, all_spans, policy);
            defer oracle_both.deinit(allocator);
            try std.testing.expectEqual(oracle_both.items.items.len, both.count());
            var shared: usize = 0;
            for (oracle_a.items.items) |item| shared += @intFromBool(oracle_b.contains(item, policy));
            try std.testing.expectEqual(shared, a.countShared(&b));
            for (spans[1]) |span| {
                const query = store.residues.items[span.offset..][0..span.len];
                try std.testing.expectEqual(oracle_a.contains(query, policy), a.contains(query));
            }
        }
    }
}

test "[unit] - [identity]: I and L are one peptide only under the I/L policy" {
    const allocator = std.testing.allocator;
    var store = Store.init(allocator);
    defer store.deinit();
    const spans = [_]Span{
        .{ .offset = try store.append("PEPTIDEK"), .len = 8 },
        .{ .offset = try store.append("PEPTLDEK"), .len = 8 },
        .{ .offset = try store.append("PEPTIDEKAAAAAAAAR"), .len = 17 },
        .{ .offset = try store.append("PEPTLDEKAAAAAAAAR"), .len = 17 },
    };
    var exact = try PeptideSet.init(allocator, store.residues.items, &spans, .exact);
    defer exact.deinit();
    var il = try PeptideSet.init(allocator, store.residues.items, &spans, .il);
    defer il.deinit();
    try std.testing.expectEqual(@as(usize, 4), exact.count());
    try std.testing.expectEqual(@as(usize, 2), il.count());
    try std.testing.expect(il.contains("PEPTLDEKAAAAAAAAR"));
    try std.testing.expect(!exact.contains("PEPTIDEKAAAAAAAAL"));
    try std.testing.expect(!il.contains("PEPTIDE"));
}
