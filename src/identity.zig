//! Peptide identity: sorted sets of distinct peptides under an identity policy.
//!
//! Peptides are spans of one residue store, so a set costs 16 bytes per peptide besides the
//! residues it borrows. A set is sorted once and answers membership by binary search and overlap
//! by merging; peptides are compared by their residues, never by hashes. Peptides hold no zero
//! byte, which orders a shorter peptide before a longer one it begins.

const std = @import("std");

const residue = @import("residue");
const sort = @import("sort");
const spill = @import("spill");

/// How two peptides compare.
pub const Policy = enum {
    /// Equal bytes.
    exact,
    /// Equal after mapping I to L, which mass cannot tell apart.
    il,
    /// Equal bytes, ordered first as under `il` and then by bytes, so peptides equal under I = L
    /// are neighbors: one set answers exact and I = L questions (`ilCount`, `countSharedIl`).
    il_then_exact,

    inline fn fold(self: Policy, byte: u8) u8 {
        return if (self == .exact) byte else residue.foldLetter(byte);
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

    fn prefixOf(key: Key) u64 {
        return key.prefix;
    }
};

/// The distinct peptides among some spans of a store, in byte order under the policy.
pub const PeptideSet = struct {
    allocator: std.mem.Allocator,
    residues: []const u8,
    policy: Policy,
    keys: []Key,
    /// Under `il_then_exact`: bit `i` is set when peptide `i` starts a group of peptides equal
    /// under I = L. Empty otherwise.
    groups: []u64 = &.{},
    /// From `initCounting`: for each peptide, how many spans it merged, or with owners, how many
    /// distinct owners they came from. Empty otherwise.
    counts: []u32 = &.{},

    /// Sorts `spans` of `residues` and keeps one span per distinct peptide. The set borrows
    /// `residues`, which must not change while it lives.
    pub fn init(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy) error{OutOfMemory}!PeptideSet {
        return build(allocator, residues, spans, policy, null, false);
    }

    /// As `init`, and counts for each peptide the spans it merged; with `owners`, the distinct
    /// owners of those spans instead. `owners` holds the start offsets of the owners' stretches
    /// of the store (records, say), ascending: a span belongs to the last owner starting at or
    /// before it.
    pub fn initCounting(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy, owners: ?[]const u32) error{OutOfMemory}!PeptideSet {
        return build(allocator, residues, spans, policy, owners, true);
    }

    fn build(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy, owners: ?[]const u32, counting: bool) error{OutOfMemory}!PeptideSet {
        var keys = try allocator.alloc(Key, spans.len);
        errdefer allocator.free(keys);
        for (keys, spans) |*key, span| key.* = .{ .prefix = storedPrefix(residues, span, policy), .span = span };
        const groups = try allocator.alloc(u64, if (policy == .il_then_exact) (keys.len + 63) / 64 else 0);
        errdefer allocator.free(groups);
        @memset(groups, 0);
        var counts = try allocator.alloc(u32, if (counting) keys.len else 0);
        errdefer allocator.free(counts);
        const kept = try sortUnique(allocator, keys, residues, policy, groups, .{ .counts = counts, .owners = owners });
        keys = try allocator.realloc(keys, kept);
        if (counting) counts = try allocator.realloc(counts, kept);
        return .{ .allocator = allocator, .residues = residues, .policy = policy, .keys = keys, .groups = groups, .counts = counts };
    }

    pub fn deinit(self: *PeptideSet) void {
        self.allocator.free(self.keys);
        self.allocator.free(self.groups);
        self.allocator.free(self.counts);
    }

    fn startsGroup(self: *const PeptideSet, index: usize) bool {
        return self.groups[index / 64] & (@as(u64, 1) << @intCast(index % 64)) != 0;
    }

    fn nextGroup(self: *const PeptideSet, index: usize) usize {
        var next = index + 1;
        while (next < self.keys.len and !self.startsGroup(next)) next += 1;
        return next;
    }

    /// Under `il_then_exact`: how many distinct peptides the set holds under I = L.
    pub fn ilCount(self: *const PeptideSet) usize {
        std.debug.assert(self.policy == .il_then_exact);
        var total: usize = 0;
        for (self.groups) |word| total += @popCount(word);
        return total;
    }

    /// Under `il_then_exact`: how many peptides of `self`, under I = L, are also in `other`.
    pub fn countSharedIl(self: *const PeptideSet, other: *const PeptideSet) usize {
        std.debug.assert(self.policy == .il_then_exact and other.policy == .il_then_exact);
        var shared: usize = 0;
        var i: usize = 0;
        var j: usize = 0;
        while (i < self.keys.len and j < other.keys.len) {
            switch (compareBytes(self.keys[i].prefix, self.peptide(i), other.keys[j].prefix, other.peptide(j), .il)) {
                .lt => i = self.nextGroup(i),
                .gt => j = other.nextGroup(j),
                .eq => {
                    shared += 1;
                    i = self.nextGroup(i);
                    j = other.nextGroup(j);
                },
            }
        }
        return shared;
    }

    /// The peptides of several sets over one store, under one policy, as one set: a merge of
    /// sorted sets, with no new sort. Requires at least one set, all borrowing one store under
    /// one policy.
    pub fn merge(allocator: std.mem.Allocator, sets: []const *const PeptideSet) error{OutOfMemory}!PeptideSet {
        std.debug.assert(sets.len > 0);
        var total: usize = 0;
        for (sets) |set| total += set.keys.len;
        var merged = try allocator.alloc(Key, total);
        errdefer allocator.free(merged);
        const first = sets[0];
        const groups = try allocator.alloc(u64, if (first.policy == .il_then_exact) (total + 63) / 64 else 0);
        errdefer allocator.free(groups);
        @memset(groups, 0);
        var len: usize = 0;
        const cursors = try allocator.alloc(usize, sets.len);
        defer allocator.free(cursors);
        @memset(cursors, 0);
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
            if (groups.len > 0 and (len == 0 or compareKeys(first.residues, .il, merged[len - 1], key) != .eq)) {
                groups[len / 64] |= @as(u64, 1) << @intCast(len % 64);
            }
            merged[len] = key;
            len += 1;
        }
        merged = try allocator.realloc(merged, len);
        return .{ .allocator = allocator, .residues = first.residues, .policy = first.policy, .keys = merged, .groups = groups };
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

/// Where `sortUnique` counts: `counts[i]` for the `i`th kept key, when `counts` is not empty.
const Counting = struct {
    counts: []u32,
    owners: ?[]const u32,

    fn ownerOf(self: Counting, span: Span) u32 {
        const starts = self.owners.?;
        var low: usize = 0;
        var high = starts.len;
        while (high - low > 1) {
            const middle = low + (high - low) / 2;
            if (starts[middle] <= span.offset) low = middle else high = middle;
        }
        return @intCast(low);
    }

    /// The count for equal spans `items`: how many, or how many distinct owners.
    fn of(self: Counting, allocator: std.mem.Allocator, items: []const RunKey, scratch: *std.ArrayList(u32)) !u32 {
        if (self.owners == null or items.len == 1) return @intCast(items.len);
        scratch.clearRetainingCapacity();
        for (items) |item| try scratch.append(allocator, self.ownerOf(item.key.span));
        std.sort.pdq(u32, scratch.items, {}, std.sort.asc(u32));
        var distinct: u32 = 1;
        for (scratch.items[1..], scratch.items[0 .. scratch.items.len - 1]) |owner, previous| distinct += @intFromBool(owner != previous);
        return distinct;
    }
};

/// Sorts `keys` into byte order under the policy and keeps one key per distinct peptide at the
/// front; returns how many. A least-significant-digit radix sort on the prefixes, 16 bits a
/// digit, skipping digits every key shares, orders all but runs of equal prefixes. Each run's
/// peptides then read their next 8 bytes once into a run-local array (a run is mostly a site's
/// two or three missed-cleavage peptides), so ordering and deduplicating the run compares
/// integers and touches residues again only for peptides longer than 16 that agree on all 16.
fn sortUnique(allocator: std.mem.Allocator, keys: []Key, residues: []const u8, policy: Policy, groups: []u64, counting: Counting) error{OutOfMemory}!usize {
    if (keys.len >= 256) {
        const scratch = try allocator.alloc(Key, keys.len);
        defer allocator.free(scratch);
        // Sixteen-bit digits: four passes at most, fewer where every key shares a digit.
        const counts = try allocator.alloc(u32, 1 << 16);
        defer allocator.free(counts);
        sort.radix(Key, 16, keys, scratch, counts, Key.prefixOf);
    } else {
        std.sort.pdq(Key, keys, {}, struct {
            fn lessThan(_: void, a: Key, b: Key) bool {
                return a.prefix < b.prefix;
            }
        }.lessThan);
    }

    var run: std.ArrayList(RunKey) = .empty;
    defer run.deinit(allocator);
    var owners_scratch: std.ArrayList(u32) = .empty;
    defer owners_scratch.deinit(allocator);
    const context = RunContext{ .residues = residues, .policy = policy };
    var kept: usize = 0;
    var start: usize = 0;
    while (start < keys.len) {
        var end = start + 1;
        while (end < keys.len and keys[end].prefix == keys[start].prefix) end += 1;
        if (end - start == 1) {
            if (groups.len > 0) groups[kept / 64] |= @as(u64, 1) << @intCast(kept % 64);
            if (counting.counts.len > 0) counting.counts[kept] = 1;
            keys[kept] = keys[start];
            kept += 1;
            start = end;
            continue;
        }
        run.clearRetainingCapacity();
        for (keys[start..end]) |key| try run.append(allocator, .{
            .key = key,
            .suffix = storedSuffix(residues, key.span, policy),
            .l_positions = if (policy == .il_then_exact) lPositions(residues, key.span) else 0,
        });
        if (run.items.len <= 16) {
            for (1..run.items.len) |i| {
                const item = run.items[i];
                var j = i;
                while (j > 0 and context.order(item, run.items[j - 1]) == .lt) : (j -= 1) run.items[j] = run.items[j - 1];
                run.items[j] = item;
            }
        } else std.sort.pdq(RunKey, run.items, context, RunContext.lessThan);
        var index: usize = 0;
        while (index < run.items.len) {
            var equal_end = index + 1;
            while (equal_end < run.items.len and context.order(run.items[equal_end - 1], run.items[equal_end]) == .eq) equal_end += 1;
            const item = run.items[index];
            // A run shares its prefix, so a group starts at the run's first peptide and wherever
            // the folded bytes change.
            if (groups.len > 0 and (index == 0 or context.foldedOrder(run.items[index - 1], item) != .eq)) {
                groups[kept / 64] |= @as(u64, 1) << @intCast(kept % 64);
            }
            if (counting.counts.len > 0) counting.counts[kept] = try counting.of(allocator, run.items[index..equal_end], &owners_scratch);
            keys[kept] = item.key;
            kept += 1;
            index = equal_end;
        }
        start = end;
    }
    return kept;
}

/// A key of a run sharing one prefix, with the peptide's next 8 bytes, folded, and, under
/// `il_then_exact`, which of its first 16 residues are L rather than I (position 0 the highest
/// bit): among peptides equal under I = L, byte order is the order of these bits.
const RunKey = struct {
    key: Key,
    suffix: u64,
    l_positions: u16,
};

/// Bit `15 - i` is set when residue `i` (of the first 16) is L.
fn lPositions(residues: []const u8, span: Span) u16 {
    var bits: u16 = 0;
    for (residues[span.offset..][0..@min(span.len, 16)], 0..) |byte, index| {
        if (byte == 'L') bits |= @as(u16, 1) << @intCast(15 - index);
    }
    return bits;
}

const RunContext = struct {
    residues: []const u8,
    policy: Policy,

    /// Byte order under the policy for peptides sharing a prefix, as `compareBytes`: the next 8
    /// bytes (zero past the end), then the bytes after the first 16, then length.
    fn order(self: RunContext, a: RunKey, b: RunKey) std.math.Order {
        const folded = self.foldedOrder(a, b);
        if (folded != .eq or self.policy != .il_then_exact) return folded;
        if (a.l_positions != b.l_positions) return std.math.order(a.l_positions, b.l_positions);
        const len = a.key.span.len;
        if (len <= 16) return .eq;
        return std.mem.order(u8, self.residues[a.key.span.offset + 16 ..][0 .. len - 16], self.residues[b.key.span.offset + 16 ..][0 .. len - 16]);
    }

    /// The order of the folded bytes alone.
    fn foldedOrder(self: RunContext, a: RunKey, b: RunKey) std.math.Order {
        if (a.suffix != b.suffix) return std.math.order(a.suffix, b.suffix);
        const a_len = a.key.span.len;
        const b_len = b.key.span.len;
        if (a_len <= 16 or b_len <= 16) return std.math.order(a_len, b_len);
        const x = self.residues[a.key.span.offset + 16 ..][0 .. a_len - 16];
        const y = self.residues[b.key.span.offset + 16 ..][0 .. b_len - 16];
        for (x[0..@min(x.len, y.len)], y[0..@min(x.len, y.len)]) |p, q| {
            const fp = self.policy.fold(p);
            const fq = self.policy.fold(q);
            if (fp != fq) return std.math.order(fp, fq);
        }
        return std.math.order(a_len, b_len);
    }

    fn lessThan(self: RunContext, a: RunKey, b: RunKey) bool {
        return self.order(a, b) == .lt;
    }
};

/// Bytes 8 to 15 of a stored peptide, folded, as a big-endian integer padded with zero bytes.
inline fn storedSuffix(residues: []const u8, span: Span, policy: Policy) u64 {
    if (span.len <= 8) return 0;
    return storedPrefix(residues, .{ .offset = span.offset + 8, .len = span.len - 8 }, policy);
}

/// Membership in three steps, built from a set and independent of it afterwards: a bitmap of the
/// five-letter starts the set's peptides have (1.5 MiB, small enough to stay in cache), which
/// settles about half the absent queries of a shuffled proteome at once; a table from the first three letters to the range of peptides
/// that start with them; and a branch-free search of that range in dense prefixes, with
/// peptides compared in full only where a prefix matches. It holds 16 bytes per peptide (prefix
/// and span) and borrows the set's residues. Queries not starting with three letters are searched
/// over the whole range.
pub const Index = struct {
    allocator: std.mem.Allocator,
    residues: []const u8,
    policy: Policy,
    /// The set's peptides in order: prefixes for the search, spans for full comparisons.
    prefixes: []u64,
    spans: []Span,
    /// `starts[c]` is the first peptide not below the three letters numbered `c` (base 26).
    starts: []u32,
    /// Bit `n` is set when some peptide of five or more bytes starts with the five letters
    /// numbered `n` (base 26).
    present: []u64,

    const combinations = 26 * 26 * 26;
    const fives = 26 * 26 * 26 * 26 * 26;

    pub fn init(allocator: std.mem.Allocator, set: *const PeptideSet) error{ OutOfMemory, InputTooLarge }!Index {
        if (set.keys.len > std.math.maxInt(u32)) return error.InputTooLarge;
        const prefixes = try allocator.alloc(u64, set.keys.len);
        errdefer allocator.free(prefixes);
        const spans = try allocator.alloc(Span, set.keys.len);
        errdefer allocator.free(spans);
        for (prefixes, spans, set.keys) |*prefix, *span, key| {
            prefix.* = key.prefix;
            span.* = key.span;
        }
        const starts = try allocator.alloc(u32, combinations + 1);
        errdefer allocator.free(starts);
        // Peptides are in byte order, so each combination's follow the previous one's.
        var index: usize = 0;
        for (starts, 0..) |*start, combination| {
            const bound: u64 = if (combination == combinations) std.math.maxInt(u64) else letterPrefix(combination);
            while (index < prefixes.len and prefixes[index] < bound) index += 1;
            start.* = @intCast(index);
        }
        const present = try allocator.alloc(u64, (fives + 63) / 64);
        @memset(present, 0);
        for (prefixes, spans) |prefix, span| {
            if (span.len < 5) continue;
            if (fiveOf(prefix)) |five| present[five / 64] |= @as(u64, 1) << @intCast(five % 64);
        }
        return .{ .allocator = allocator, .residues = set.residues, .policy = set.policy, .prefixes = prefixes, .spans = spans, .starts = starts, .present = present };
    }

    pub fn deinit(self: *Index) void {
        self.allocator.free(self.prefixes);
        self.allocator.free(self.spans);
        self.allocator.free(self.starts);
        self.allocator.free(self.present);
    }

    /// The prefix of the three letters numbered `combination`, followed by zero bytes.
    fn letterPrefix(combination: usize) u64 {
        const first: u64 = 'A' + combination / 676;
        const second: u64 = 'A' + combination / 26 % 26;
        const third: u64 = 'A' + combination % 26;
        return (first << 56) | (second << 48) | (third << 40);
    }

    /// The number (base 26) of a prefix's first five bytes, when they are all letters.
    fn fiveOf(prefix: u64) ?usize {
        var number: usize = 0;
        for (0..5) |index| {
            const byte: usize = @intCast(prefix >> @intCast(56 - 8 * index) & 0xff);
            if (byte -% 'A' >= 26) return null;
            number = number * 26 + (byte - 'A');
        }
        return number;
    }

    /// Whether the indexed set holds `query`, as `PeptideSet.contains`.
    pub fn contains(self: *const Index, query: []const u8) bool {
        const prefix = prefixOf(query, self.policy);
        if (query.len >= 5) {
            if (fiveOf(prefix)) |five| {
                if (self.present[five / 64] & (@as(u64, 1) << @intCast(five % 64)) == 0) return false;
            }
        }
        const first = prefix >> 56;
        const second = prefix >> 48 & 0xff;
        const third = prefix >> 40 & 0xff;
        var base: usize = 0;
        var end: usize = self.prefixes.len;
        if (query.len >= 3 and first -% 'A' < 26 and second -% 'A' < 26 and third -% 'A' < 26) {
            const combination: usize = @intCast((first - 'A') * 676 + (second - 'A') * 26 + (third - 'A'));
            base = self.starts[combination];
            end = self.starts[combination + 1];
        }
        // Halving without a branch: every prefix before `base` is below the query's, so `base`
        // ends at the first one that is not, or at the range's last.
        var len = end - base;
        while (len > 1) {
            const half = len / 2;
            base += half * @intFromBool(self.prefixes[base + half - 1] < prefix);
            len -= half;
        }
        // Peptides sharing the prefix are ordered by their remaining bytes.
        while (base < end and self.prefixes[base] == prefix) : (base += 1) {
            const span = self.spans[base];
            switch (compareBytes(prefix, self.residues[span.offset..][0..span.len], prefix, query, self.policy)) {
                .lt => continue,
                .eq => return true,
                .gt => return false,
            }
        }
        return false;
    }
};

/// `prefixOf` for a span of a store, with one 8-byte load where the store has 8 bytes left.
inline fn storedPrefix(residues: []const u8, span: Span, policy: Policy) u64 {
    if (residues.len - span.offset < 8) return prefixOf(residues[span.offset..][0..span.len], policy);
    const read = std.mem.readInt(u64, residues[span.offset..][0..8], .big);
    const word = if (policy == .exact) read else residue.foldWord(read);
    // Only the span's own bytes; the rest are zero.
    return if (span.len >= 8) word else word & ~(@as(u64, std.math.maxInt(u64)) >> @intCast(8 * span.len));
}

inline fn prefixOf(bytes: []const u8, policy: Policy) u64 {
    var prefix: u64 = 0;
    for (0..8) |index| {
        const byte: u64 = if (index < bytes.len) policy.fold(bytes[index]) else 0;
        prefix = (prefix << 8) | byte;
    }
    return prefix;
}

/// Byte order under the policy: first by prefix, then by the bytes after the first 8.
fn compareBytes(a_prefix: u64, a: []const u8, b_prefix: u64, b: []const u8, policy: Policy) std.math.Order {
    const folded = compareFolded(a_prefix, a, b_prefix, b, policy);
    if (folded != .eq or policy != .il_then_exact) return folded;
    return std.mem.order(u8, a, b);
}

fn compareFolded(a_prefix: u64, a: []const u8, b_prefix: u64, b: []const u8, policy: Policy) std.math.Order {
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

/// A duplicated identifier or sequence: the identifier, or the identifier of the first record
/// holding the sequence, and how many records hold it.
pub const Example = struct {
    identifier: []const u8,
    records: u32,
};

/// Records whose identifier, or whose sequence, equals an earlier record's, counted in fixed
/// memory through `spill`: identifiers and sequences are sorted, and each run of equal keys counts
/// beyond its first. Disk use is one copy of every identifier and sequence.
pub const Duplicates = struct {
    allocator: std.mem.Allocator,
    names: spill.Sorter,
    /// Keyed by sequence, a zero byte, the record number (big-endian), then the identifier: equal
    /// sequences sort together in input order, the first record's identifier in its key.
    /// Sequences hold only letters, so the zero byte ends the sequence.
    sequences: spill.Sorter,
    records: u64 = 0,

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Duplicates {
        return .{ .allocator = allocator, .names = .init(allocator, scratch, 0), .sequences = .init(allocator, scratch, 0) };
    }

    pub fn deinit(self: *Duplicates) void {
        self.names.deinit();
        self.sequences.deinit();
    }

    /// Adds one record. Its identifier is `prefix` followed by `identifier`, as a decoy's tag
    /// written in front of its target's identifier.
    pub fn add(self: *Duplicates, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.Error!void {
        try self.names.addParts(&.{ prefix, identifier }, "");
        var record: [9]u8 = undefined;
        record[0] = 0;
        std.mem.writeInt(u64, record[1..9], self.records, .big);
        try self.sequences.addParts(&.{ sequence, &record, prefix, identifier }, "");
        self.records += 1;
    }

    pub const Result = struct {
        identifiers: u64 = 0,
        sequences: u64 = 0,
        /// The first duplicated identifiers and sequences, in byte order; owned.
        identifier_examples: []Example = &.{},
        sequence_examples: []Example = &.{},

        pub fn deinit(self: *Result, allocator: std.mem.Allocator) void {
            for (self.identifier_examples) |example| allocator.free(example.identifier);
            for (self.sequence_examples) |example| allocator.free(example.identifier);
            allocator.free(self.identifier_examples);
            allocator.free(self.sequence_examples);
        }
    };

    /// The counts, and up to `max_examples` examples of each kind.
    pub fn finish(self: *Duplicates, max_examples: usize) spill.Error!Result {
        var result: Result = .{};
        errdefer result.deinit(self.allocator);
        var identifier_examples: std.ArrayList(Example) = .empty;
        defer identifier_examples.deinit(self.allocator);
        var sequence_examples: std.ArrayList(Example) = .empty;
        defer sequence_examples.deinit(self.allocator);
        result.identifiers = try countRuns(self.allocator, &self.names, max_examples, &identifier_examples, false);
        result.sequences = try countRuns(self.allocator, &self.sequences, max_examples, &sequence_examples, true);
        result.identifier_examples = try identifier_examples.toOwnedSlice(self.allocator);
        result.sequence_examples = try sequence_examples.toOwnedSlice(self.allocator);
        return result;
    }

    /// Counts keys beyond the first of each run of equal keys, listing the first runs of two or
    /// more. With `sequence_keys`, keys compare up to their zero byte, and an example is labeled by
    /// the identifier at the end of its first key.
    fn countRuns(allocator: std.mem.Allocator, sorter: *spill.Sorter, max_examples: usize, examples: *std.ArrayList(Example), sequence_keys: bool) spill.Error!u64 {
        var merger = try sorter.finish();
        defer merger.deinit();
        var group: std.ArrayList(u8) = .empty;
        defer group.deinit(allocator);
        var label: std.ArrayList(u8) = .empty;
        defer label.deinit(allocator);
        var size: u32 = 0;
        var duplicates: u64 = 0;
        while (true) {
            const record = try merger.next();
            const key: ?[]const u8 = if (record) |found| (if (sequence_keys) found.key[0..std.mem.indexOfScalar(u8, found.key, 0).?] else found.key) else null;
            if (key != null and size > 0 and std.mem.eql(u8, key.?, group.items)) {
                size += 1;
                continue;
            }
            if (size >= 2) {
                duplicates += size - 1;
                if (examples.items.len < max_examples) {
                    const text = try allocator.dupe(u8, if (sequence_keys) label.items else group.items);
                    errdefer allocator.free(text);
                    try examples.append(allocator, .{ .identifier = text, .records = size });
                }
            }
            const found = record orelse return duplicates;
            group.clearRetainingCapacity();
            try group.appendSlice(allocator, key.?);
            if (sequence_keys) {
                label.clearRetainingCapacity();
                try label.appendSlice(allocator, found.key[key.?.len + 9 ..]);
            }
            size = 1;
        }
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
            var index = try Index.init(allocator, &a);
            defer index.deinit();
            for (spans[1]) |span| {
                const query = store.residues.items[span.offset..][0..span.len];
                try std.testing.expectEqual(oracle_a.contains(query, policy), a.contains(query));
                try std.testing.expectEqual(oracle_a.contains(query, policy), index.contains(query));
            }
        }
    }
}

test "[property] - [identity]: one I/L-then-exact set answers exact and I/L counts, overlaps, and merges" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x11e);
    const random = prng.random();
    for (0..60) |_| {
        var store = Store.init(allocator);
        defer store.deinit();
        // I and L in most peptides, lengths across 8 and 16, so groups, ties, and tails all occur.
        const alphabet = if (random.boolean()) "ILK" else "ILKAG";
        var spans: [2][]Span = undefined;
        for (&spans) |*list| list.* = try allocator.alloc(Span, random.uintLessThan(usize, 700));
        defer for (spans) |list| allocator.free(list);
        for (spans) |list| {
            for (list) |*span| {
                var bytes: [24]u8 = undefined;
                const len = 1 + random.uintLessThan(usize, if (random.boolean()) 6 else 24);
                for (bytes[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];
                span.* = .{ .offset = try store.append(bytes[0..len]), .len = @intCast(len) };
            }
        }
        var a = try PeptideSet.init(allocator, store.residues.items, spans[0], .il_then_exact);
        defer a.deinit();
        var b = try PeptideSet.init(allocator, store.residues.items, spans[1], .il_then_exact);
        defer b.deinit();
        var both = try PeptideSet.merge(allocator, &.{ &a, &b });
        defer both.deinit();
        const all_spans = try std.mem.concat(allocator, Span, &.{ spans[0], spans[1] });
        defer allocator.free(all_spans);
        for ([_]Policy{ .exact, .il }) |policy| {
            var oracle_a = try OracleSet.build(allocator, store.residues.items, spans[0], policy);
            defer oracle_a.deinit(allocator);
            var oracle_b = try OracleSet.build(allocator, store.residues.items, spans[1], policy);
            defer oracle_b.deinit(allocator);
            var oracle_both = try OracleSet.build(allocator, store.residues.items, all_spans, policy);
            defer oracle_both.deinit(allocator);
            var shared: usize = 0;
            for (oracle_a.items.items) |item| shared += @intFromBool(oracle_b.contains(item, policy));
            if (policy == .exact) {
                try std.testing.expectEqual(oracle_a.items.items.len, a.count());
                try std.testing.expectEqual(oracle_both.items.items.len, both.count());
                try std.testing.expectEqual(shared, a.countShared(&b));
            } else {
                try std.testing.expectEqual(oracle_a.items.items.len, a.ilCount());
                try std.testing.expectEqual(oracle_both.items.items.len, both.ilCount());
                try std.testing.expectEqual(shared, a.countSharedIl(&b));
            }
        }
        // The order: under I = L first, then by bytes.
        for (1..a.count()) |index| {
            try std.testing.expect(compareBytes(a.keys[index - 1].prefix, a.peptide(index - 1), a.keys[index].prefix, a.peptide(index), .il_then_exact) == .lt);
        }
    }
}

test "[property] - [identity]: counts are the spans each peptide merged, or their distinct owners" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0xc0);
    const random = prng.random();
    for (0..80) |_| {
        var store = Store.init(allocator);
        defer store.deinit();
        var owners: std.ArrayList(u32) = .empty;
        defer owners.deinit(allocator);
        var spans: std.ArrayList(Span) = .empty;
        defer spans.deinit(allocator);
        var span_owner: std.ArrayList(u32) = .empty;
        defer span_owner.deinit(allocator);
        // Records over few letters, some empty, with substrings as peptides (repeats included).
        for (0..1 + random.uintLessThan(usize, 30)) |record| {
            var bytes: [30]u8 = undefined;
            const len = random.uintLessThan(usize, bytes.len);
            for (bytes[0..len]) |*byte| byte.* = "ILKA"[random.uintLessThan(usize, 4)];
            const offset = try store.append(bytes[0..len]);
            try owners.append(allocator, offset);
            if (len == 0) continue;
            for (0..random.uintLessThan(usize, 12)) |_| {
                const start = random.uintLessThan(usize, len);
                const end = start + 1 + random.uintLessThan(usize, @min(len - start, 4));
                try spans.append(allocator, .{ .offset = @intCast(offset + start), .len = @intCast(end - start) });
                try span_owner.append(allocator, @intCast(record));
            }
        }
        for ([_]Policy{ .exact, .il, .il_then_exact }) |policy| {
            for ([_]bool{ false, true }) |with_owners| {
                var set = try PeptideSet.initCounting(allocator, store.residues.items, spans.items, policy, if (with_owners) owners.items else null);
                defer set.deinit();
                for (0..set.count()) |index| {
                    const peptide = set.peptide(index);
                    // The naive count: matching spans, or the distinct records holding them.
                    var matched: u32 = 0;
                    var seen: [32]bool = @splat(false);
                    var distinct: u32 = 0;
                    for (spans.items, span_owner.items) |span, owner| {
                        const other = store.residues.items[span.offset..][0..span.len];
                        if (compareBytes(prefixOf(peptide, policy), peptide, prefixOf(other, policy), other, policy) != .eq) continue;
                        matched += 1;
                        if (!seen[owner]) distinct += 1;
                        seen[owner] = true;
                    }
                    try std.testing.expectEqual(if (with_owners) distinct else matched, set.counts[index]);
                }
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

test "[failure] - [identity]: a set frees what it holds after any shrink or allocation fails" {
    var store = Store.init(std.testing.allocator);
    defer store.deinit();
    const spans = [_]Span{
        .{ .offset = try store.append("PEPTIDEK"), .len = 8 },
        .{ .offset = try store.append("PEPTLDEK"), .len = 8 },
        .{ .offset = try store.append("PEPTIDEK"), .len = 8 },
        .{ .offset = try store.append("AAK"), .len = 3 },
    };
    // Every shrink fails in place, so each falls back to a new allocation; then each allocation
    // fails in turn, until a run needs no failure.
    var fail_index: usize = 0;
    while (true) : (fail_index += 1) {
        var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = fail_index, .resize_fail_index = 0 });
        const allocator = failing.allocator();
        var set = PeptideSet.initCounting(allocator, store.residues.items, &spans, .il_then_exact, null) catch |err| {
            try std.testing.expectEqual(error.OutOfMemory, err);
            continue;
        };
        defer set.deinit();
        var merged = PeptideSet.merge(allocator, &.{ &set, &set }) catch |err| {
            try std.testing.expectEqual(error.OutOfMemory, err);
            continue;
        };
        defer merged.deinit();
        try std.testing.expectEqual(@as(usize, 3), set.count());
        try std.testing.expectEqual(@as(usize, 3), merged.count());
        if (!failing.has_induced_failure) break;
    }
}
