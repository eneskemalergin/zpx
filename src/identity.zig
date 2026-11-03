//! Peptide identity: sorted sets of distinct peptides under an identity policy.
//!
//! Peptides are spans of one residue store, so a set costs 16 bytes per peptide besides the
//! residues it borrows. A set is sorted once and answers overlap by merging; an `Index` over it
//! answers membership. Peptides are compared by their residues, never by hashes. Peptides hold no zero
//! byte, which orders a shorter peptide before a longer one it begins.

const std = @import("std");

const residue = @import("residue");
const sort = @import("sort");

/// How two peptides compare. Both policies order peptides by their bytes with I read as L.
pub const Policy = enum {
    /// Equal bytes. Peptides equal under I = L are neighbors, ordered by their bytes, so one set
    /// answers exact and I = L questions (`ilCount`, `countSharedIl`).
    exact,
    /// Equal after mapping I to L, which mass cannot tell apart.
    il,
};

/// The most bytes `writeKey` writes for a peptide of `len` residues.
pub fn keyBytes(len: usize) usize {
    return len + 1 + (len + 7) / 8;
}

/// Writes the key of `peptide` to the start of `out`, which holds at least
/// `keyBytes(peptide.len)` bytes, and returns it: the residues with I written as L, a zero byte,
/// then one bit per I or L in order (0 for I, 1 for L), packed from the high bit and padded with
/// zero bits. Byte order on keys is the canonical order of peptides, by residues with I read as L
/// and then as written; `comparedLen` says how much of a key each policy compares.
pub fn writeKey(out: []u8, peptide: []const u8) []const u8 {
    var bits = KeyBits{ .out = out, .at = peptide.len + 1 };
    // Eight residues at a time, visiting only the I and L among them.
    var at: usize = 0;
    while (at + 8 <= peptide.len) : (at += 8) {
        const folded = residue.foldWord(std.mem.readInt(u64, peptide[at..][0..8], .little));
        std.mem.writeInt(u64, out[at..][0..8], folded, .little);
        const differ = folded ^ (@as(u64, 'L') * 0x0101010101010101);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        var leucines = ~(((differ & low7) +% low7) | differ) & 0x8080808080808080;
        while (leucines != 0) : (leucines &= leucines - 1) bits.push(peptide[at + @ctz(leucines) / 8] == 'L');
    }
    for (peptide[at..], out[at..peptide.len]) |letter, *folded| {
        folded.* = residue.foldLetter(letter);
        if (folded.* == 'L') bits.push(letter == 'L');
    }
    out[peptide.len] = 0;
    return out[0..bits.finish()];
}

/// The I/L bits of a key, packed from the high bit as they come.
const KeyBits = struct {
    out: []u8,
    at: usize,
    bits: u8 = 0,
    bit: u8 = 0x80,

    fn push(self: *KeyBits, leucine: bool) void {
        if (leucine) self.bits |= self.bit;
        self.bit >>= 1;
        if (self.bit == 0) {
            self.out[self.at] = self.bits;
            self.at += 1;
            self.bits = 0;
            self.bit = 0x80;
        }
    }

    /// Writes the last partial byte and returns the key's length.
    fn finish(self: *KeyBits) usize {
        if (self.bit != 0x80) {
            self.out[self.at] = self.bits;
            self.at += 1;
        }
        return self.at;
    }
};

/// How many leading bytes of a key decide equality under `policy`: under `il` the folded
/// residues and their zero byte, under `exact` the whole key.
pub fn comparedLen(key: []const u8, policy: Policy) usize {
    if (policy == .exact) return key.len;
    // The first zero byte, eight bytes at a time.
    var at: usize = 0;
    while (at + 8 <= key.len) : (at += 8) {
        const word = std.mem.readInt(u64, key[at..][0..8], .little);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        const zeros = ~(((word & low7) +% low7) | word) & 0x8080808080808080;
        if (zeros != 0) return at + @ctz(zeros) / 8 + 1;
    }
    while (key[at] != 0) at += 1;
    return at + 1;
}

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

/// The distinct peptides among some spans of a store, in the policy's order.
pub const PeptideSet = struct {
    allocator: std.mem.Allocator,
    residues: []const u8,
    policy: Policy,
    keys: []Key,
    /// Under `exact`: bit `i` is set when peptide `i` starts a group of peptides equal under
    /// I = L. Empty otherwise.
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
        for (keys, spans) |*key, span| key.* = .{ .prefix = storedPrefix(residues, span), .span = span };
        const groups = try allocator.alloc(u64, if (policy == .exact) (keys.len + 63) / 64 else 0);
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

    /// Under `exact`: how many distinct peptides the set holds under I = L.
    pub fn ilCount(self: *const PeptideSet) usize {
        std.debug.assert(self.policy == .exact);
        var total: usize = 0;
        for (self.groups) |word| total += @popCount(word);
        return total;
    }

    /// Under `exact`: how many peptides of `self`, under I = L, are also in `other`.
    pub fn countSharedIl(self: *const PeptideSet, other: *const PeptideSet) usize {
        std.debug.assert(self.policy == .exact and other.policy == .exact);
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
        const groups = try allocator.alloc(u64, if (first.policy == .exact) (total + 63) / 64 else 0);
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

    /// Whether the indexed set holds `query` under its policy.
    pub fn contains(self: *const Index, query: []const u8) bool {
        const prefix = prefixOf(query);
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

/// A peptide's first 8 bytes, folded, as a big-endian integer padded with zero bytes: integer
/// order is byte order, and a shorter peptide sorts before a longer one it begins.
const Key = struct {
    prefix: u64,
    span: Span,

    fn prefixOf(key: Key) u64 {
        return key.prefix;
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

/// Sorts `keys` into the policy's order and keeps one key per distinct peptide at the
/// front; returns how many. A least-significant-digit radix sort on the prefixes, 16 bits a
/// digit, skipping digits every key shares, orders all but runs of equal prefixes. Each run's
/// peptides then read their next 8 bytes once into a run-local array (a run is mostly a site's
/// two or three missed-cleavage peptides), so ordering and deduplicating the run compares
/// integers and touches residues again only for peptides longer than 16 that agree on all 16.
fn sortUnique(allocator: std.mem.Allocator, keys: []Key, residues: []const u8, policy: Policy, groups: []u64, counting: Counting) error{OutOfMemory}!usize {
    if (keys.len >= 256) {
        // Sixteen-bit digits: four passes at most, fewer where every key shares a digit.
        try sort.radixAlloc(allocator, Key, 16, keys, Key.prefixOf);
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
            .suffix = storedSuffix(residues, key.span),
            .l_positions = if (policy == .exact) lPositions(residues, key.span) else 0,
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
/// `exact`, which of its first 16 residues are L rather than I (position 0 the highest bit):
/// among peptides equal under I = L, byte order is the order of these bits.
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

    /// The policy's order for peptides sharing a prefix, as `compareBytes`: the next 8 bytes
    /// (zero past the end), then the bytes after the first 16, then length.
    fn order(self: RunContext, a: RunKey, b: RunKey) std.math.Order {
        const folded = self.foldedOrder(a, b);
        if (folded != .eq or self.policy != .exact) return folded;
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
            const fp = residue.foldLetter(p);
            const fq = residue.foldLetter(q);
            if (fp != fq) return std.math.order(fp, fq);
        }
        return std.math.order(a_len, b_len);
    }

    fn lessThan(self: RunContext, a: RunKey, b: RunKey) bool {
        return self.order(a, b) == .lt;
    }
};

/// Bytes 8 to 15 of a stored peptide, folded, as a big-endian integer padded with zero bytes.
inline fn storedSuffix(residues: []const u8, span: Span) u64 {
    if (span.len <= 8) return 0;
    return storedPrefix(residues, .{ .offset = span.offset + 8, .len = span.len - 8 });
}

/// `prefixOf` for a span of a store, with one 8-byte load where the store has 8 bytes left.
inline fn storedPrefix(residues: []const u8, span: Span) u64 {
    if (residues.len - span.offset < 8) return prefixOf(residues[span.offset..][0..span.len]);
    const word = residue.foldWord(std.mem.readInt(u64, residues[span.offset..][0..8], .big));
    // Only the span's own bytes; the rest are zero.
    return if (span.len >= 8) word else word & ~(@as(u64, std.math.maxInt(u64)) >> @intCast(8 * span.len));
}

inline fn prefixOf(bytes: []const u8) u64 {
    var prefix: u64 = 0;
    for (0..8) |index| {
        const byte: u64 = if (index < bytes.len) residue.foldLetter(bytes[index]) else 0;
        prefix = (prefix << 8) | byte;
    }
    return prefix;
}

/// The policy's order: by folded prefix, then by the folded bytes after the first 8, then,
/// under `exact`, by bytes.
fn compareBytes(a_prefix: u64, a: []const u8, b_prefix: u64, b: []const u8, policy: Policy) std.math.Order {
    const folded = compareFolded(a_prefix, a, b_prefix, b);
    if (folded != .eq or policy != .exact) return folded;
    return orderBytes(a, b);
}

fn compareFolded(a_prefix: u64, a: []const u8, b_prefix: u64, b: []const u8) std.math.Order {
    if (a_prefix != b_prefix) return std.math.order(a_prefix, b_prefix);
    if (a.len <= 8 or b.len <= 8) return std.math.order(a.len, b.len);
    return orderFolded(a[8..], b[8..]);
}

fn compareKeys(residues: []const u8, policy: Policy, a: Key, b: Key) std.math.Order {
    return compareBytes(a.prefix, residues[a.span.offset..][0..a.span.len], b.prefix, residues[b.span.offset..][0..b.span.len], policy);
}

fn compareAcross(a: *const PeptideSet, i: usize, b: *const PeptideSet, j: usize) std.math.Order {
    return compareBytes(a.keys[i].prefix, a.peptide(i), b.keys[j].prefix, b.peptide(j), a.policy);
}

/// Byte order of two residue strings, I read as L; eight residues at a time.
pub fn orderFolded(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = residue.foldWord(std.mem.readInt(u64, a[at..][0..8], .big));
        const y = residue.foldWord(std.mem.readInt(u64, b[at..][0..8], .big));
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        const x = residue.foldLetter(a[at]);
        const y = residue.foldLetter(b[at]);
        if (x != y) return std.math.order(x, y);
    }
    return std.math.order(a.len, b.len);
}

/// Byte order of two strings, eight bytes at a time.
pub fn orderBytes(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = std.mem.readInt(u64, a[at..][0..8], .big);
        const y = std.mem.readInt(u64, b[at..][0..8], .big);
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        if (a[at] != b[at]) return std.math.order(a[at], b[at]);
    }
    return std.math.order(a.len, b.len);
}

// --- Tests ---

const OracleSet = struct {
    items: std.ArrayList([]u8) = .empty,

    fn deinit(self: *OracleSet, allocator: std.mem.Allocator) void {
        for (self.items.items) |item| allocator.free(item);
        self.items.deinit(allocator);
    }

    /// Copies as the policy compares them, in its order and distinct: the plainest form of the
    /// set.
    fn build(allocator: std.mem.Allocator, residues: []const u8, spans: []const Span, policy: Policy) !OracleSet {
        var set: OracleSet = .{};
        errdefer set.deinit(allocator);
        for (spans) |span| {
            const copy = try allocator.dupe(u8, residues[span.offset..][0..span.len]);
            for (copy) |*byte| byte.* = compared(policy, byte.*);
            try set.items.append(allocator, copy);
        }
        std.mem.sort([]u8, set.items.items, {}, struct {
            fn lessThan(_: void, a: []u8, b: []u8) bool {
                const len = @min(a.len, b.len);
                for (a[0..len], b[0..len]) |x, y| {
                    if (residue.foldLetter(x) != residue.foldLetter(y)) return residue.foldLetter(x) < residue.foldLetter(y);
                }
                if (a.len != b.len) return a.len < b.len;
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
            for (item, query) |x, y| equal = equal and x == compared(policy, y);
            if (equal) return true;
        }
        return false;
    }

    /// A byte as `policy` compares it.
    fn compared(policy: Policy, byte: u8) u8 {
        return if (policy == .il) residue.foldLetter(byte) else byte;
    }
};

test "[property] - [identity]: sets, membership, and overlap equal sorted copies" {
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
                for (item, got) |x, y| try std.testing.expectEqual(x, OracleSet.compared(policy, y));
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
                try std.testing.expectEqual(oracle_a.contains(query, policy), index.contains(query));
            }
        }
    }
}

test "[property] - [identity]: one exact set answers exact and I/L counts, overlaps, and merges" {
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
        var a = try PeptideSet.init(allocator, store.residues.items, spans[0], .exact);
        defer a.deinit();
        var b = try PeptideSet.init(allocator, store.residues.items, spans[1], .exact);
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
            try std.testing.expect(compareBytes(a.keys[index - 1].prefix, a.peptide(index - 1), a.keys[index].prefix, a.peptide(index), .exact) == .lt);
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
        for ([_]Policy{ .exact, .il }) |policy| {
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
                        if (compareBytes(prefixOf(peptide), peptide, prefixOf(other), other, policy) != .eq) continue;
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
    var il_index = try Index.init(allocator, &il);
    defer il_index.deinit();
    var exact_index = try Index.init(allocator, &exact);
    defer exact_index.deinit();
    try std.testing.expect(il_index.contains("PEPTLDEKAAAAAAAAR"));
    try std.testing.expect(!exact_index.contains("PEPTIDEKAAAAAAAAL"));
    try std.testing.expect(!il_index.contains("PEPTIDE"));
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
        var set = PeptideSet.initCounting(allocator, store.residues.items, &spans, .exact, null) catch |err| {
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

test "[property] - [identity]: key order is the canonical order, and each policy's compared bytes decide its equality" {
    var prng = std.Random.DefaultPrng.init(0x1d3);
    const random = prng.random();
    var peptides: [300][12]u8 = undefined;
    var lens: [300]usize = undefined;
    var keys: [300][keyBytes(12)]u8 = undefined;
    var key_lens: [300]usize = undefined;
    for (&peptides, &lens, &keys, &key_lens) |*peptide, *len, *key, *key_len| {
        // Rich in I and L, with letters on both sides of them, so folded ties and short prefixes occur.
        len.* = random.uintAtMost(usize, 12);
        for (peptide[0..len.*]) |*letter| letter.* = "IILLAKY"[random.uintLessThan(usize, 7)];
        key_len.* = writeKey(key, peptide[0..len.*]).len;
    }
    for (0..peptides.len) |i| {
        const a = peptides[i][0..lens[i]];
        const a_key = keys[i][0..key_lens[i]];
        for (0..peptides.len) |j| {
            const b = peptides[j][0..lens[j]];
            const b_key = keys[j][0..key_lens[j]];
            const folded = orderFolded(a, b);
            const canonical = if (folded != .eq) folded else orderBytes(a, b);
            try std.testing.expectEqual(canonical, std.mem.order(u8, a_key, b_key));
            const il_len = comparedLen(a_key, .il);
            try std.testing.expectEqual(folded == .eq, il_len == comparedLen(b_key, .il) and std.mem.eql(u8, a_key[0..il_len], b_key[0..il_len]));
            try std.testing.expectEqual(std.mem.eql(u8, a, b), std.mem.eql(u8, a_key[0..comparedLen(a_key, .exact)], b_key[0..comparedLen(b_key, .exact)]));
        }
    }
}

test "[unit] - [identity]: byte order compares by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "", "" },                 .{ "A", "" },                 .{ "PEPTIDEK", "PEPTIDEK" },
        .{ "PEPTIDEK", "PEPTIDER" }, .{ "PEPTIDEKA", "PEPTIDEK" }, .{ "AAAAAAAAAAAB", "AAAAAAAAAAAA" },
        .{ "Z", "AAAAAAAAA" },
    };
    for (cases) |case| {
        try std.testing.expectEqual(std.mem.order(u8, case[0], case[1]), orderBytes(case[0], case[1]));
        try std.testing.expectEqual(std.mem.order(u8, case[1], case[0]), orderBytes(case[1], case[0]));
    }
}

test "[unit] - [identity]: folded order reads I as L, by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "PEPTIDEK", "PEPTLDEK" }, .{ "IIIIIIIIIK", "LLLLLLLLLK" }, .{ "IIIIIIIIIA", "LLLLLLLLLK" },
        .{ "AIK", "ALK" },           .{ "MIKE", "MLKF" },             .{ "ILILILILILIL", "LLLLLLLLLLLM" },
        .{ "", "I" },                .{ "HIJKLMNOP", "HJJKLMNOP" },
    };
    for (cases) |case| {
        var fa: [16]u8 = undefined;
        var fb: [16]u8 = undefined;
        for (case[0], 0..) |letter, at| fa[at] = residue.foldLetter(letter);
        for (case[1], 0..) |letter, at| fb[at] = residue.foldLetter(letter);
        const want = std.mem.order(u8, fa[0..case[0].len], fb[0..case[1].len]);
        try std.testing.expectEqual(want, orderFolded(case[0], case[1]));
        try std.testing.expectEqual(want.invert(), orderFolded(case[1], case[0]));
    }
}
