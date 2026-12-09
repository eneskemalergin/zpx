//! Tests the mzPithos frame (`mzpithos.zig`) against the format's own test vectors, written by
//! mzPithos's Python reference and independent of zpx, and against the placement, check, and
//! refusal rules of mzPithos's `docs/format.md`.
//!
//! The vectors pin the reader to bytes another implementation wrote; the flip property pins the
//! split of the checks between open and verify: a changed byte of the header or the tables is
//! refused at open, every other changed byte by verify. Writing the same sections to a file and to
//! memory gives the same bytes, and the writer refuses what a reader would refuse.
//!
//! mzPithos's malformed corpus (signed tag `v0.1.2`) is kept as each case's bytes changed from the
//! all-layouts vector, with the case file's length and XXH3, so a rebuilt case is that file; each
//! is refused in the phase and at the byte mzPithos names, and rows 45 and 47 at corrected bytes
//! (900 and 1160).

const std = @import("std");

const mzpithos = @import("zpx").mzpithos;

const ALL_LAYOUTS = @embedFile("data/mzpithos-all-layouts.mzpithos");
const MALFORMED = @embedFile("data/mzpithos-malformed.tsv");
const BLOCKS = @embedFile("data/mzpithos-blocks.mzpithos");

fn aligned(allocator: std.mem.Allocator, bytes: []const u8) ![]align(mzpithos.SMALL_ALIGN) u8 {
    const out = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), bytes.len);
    @memcpy(out, bytes);
    return out;
}

const Sample = struct {
    small: [100]u8,
    streamed: []u8,
    exact: []u8,
    bits: [2]u8,
    tail: [3]u16,

    fn init(allocator: std.mem.Allocator) !Sample {
        var sample: Sample = undefined;
        for (&sample.small, 0..) |*byte, at| byte.* = @truncate(at * 7 + 3);
        sample.streamed = try allocator.alloc(u8, 12 * 5000);
        for (sample.streamed, 0..) |*byte, at| byte.* = @truncate(at *% 2654435761 >> 7);
        sample.exact = try allocator.alloc(u8, mzpithos.MIN_SECTION_ALIGN);
        for (sample.exact, 0..) |*byte, at| byte.* = @truncate(at);
        sample.bits = .{ 0b1011_0101, 0b0001_1010 };
        sample.tail = .{ 1, 2, 65535 };
        return sample;
    }

    fn deinit(sample: *Sample, allocator: std.mem.Allocator) void {
        allocator.free(sample.streamed);
        allocator.free(sample.exact);
    }

    const SECTIONS = 7;

    fn write(sample: *const Sample, writer: *mzpithos.Writer, piece: usize) !void {
        try writer.section("small", .records, 100, .none, &sample.small);
        try writer.begin("streamed", .records, 12, .random);
        var at: usize = 0;
        while (at < sample.streamed.len) : (at += piece) try writer.write(sample.streamed[at..@min(at + piece, sample.streamed.len)]);
        try writer.end();
        try writer.section("exact", .bytes, 1, .none, sample.exact);
        try writer.section("empty", .unsigned, 4, .none, &.{});
        try writer.begin("bits", .bitmap, 0, .none);
        try writer.write(&sample.bits);
        try writer.endBitmap(13);
        try writer.section("tail", .unsigned, 2, .sequential, std.mem.sliceAsBytes(&sample.tail));
        try writer.section("after", .bytes, 1, .none, "end");
    }
};

const OPTIONS: mzpithos.WriterOptions = .{ .kind = "zpx.test", .kind_version = 3, .section_count = Sample.SECTIONS };

fn writeSample(allocator: std.mem.Allocator, sink: mzpithos.Sink, piece: usize) !u64 {
    var sample = try Sample.init(allocator);
    defer sample.deinit(allocator);
    var writer = try mzpithos.Writer.init(allocator, sink, OPTIONS);
    defer writer.deinit();
    try sample.write(&writer, piece);
    return writer.finish();
}

fn reseal(bytes: []u8) void {
    const sections = std.mem.readInt(u32, bytes[60..64], .little);
    const parents = std.mem.readInt(u32, bytes[72..76], .little);
    const frame: usize = @intCast(@min(mzpithos.frameBytes(sections, parents).?, bytes.len));
    std.mem.writeInt(u64, bytes[104..112], std.hash.XxHash3.hash(0, bytes[mzpithos.HEADER_BYTES..frame]), .little);
    std.mem.writeInt(u64, bytes[120..128], std.hash.XxHash3.hash(0, bytes[0..120]), .little);
}

test "[property] - [mzpithos]: mzPithos's test vectors open with their documented identities and verify" {
    const allocator = std.testing.allocator;
    for ([_]struct { []const u8, u64 }{ .{ ALL_LAYOUTS, 0x0a5fa13cebf859b6 }, .{ BLOCKS, 0xba099095485cc483 } }) |case| {
        const bytes = try aligned(allocator, case[0]);
        defer allocator.free(bytes);
        var diagnostic: mzpithos.Diagnostic = .{};
        const file = try mzpithos.open(allocator, bytes, &diagnostic);
        try std.testing.expectEqual(case[1], file.identity);
        try mzpithos.verify(file, &diagnostic);
    }
}

test "[failure] - [mzpithos]: each case of mzPithos's malformed corpus is refused in its phase at its byte" {
    const allocator = std.testing.allocator;
    var cases: usize = 0;
    var lines = std.mem.tokenizeScalar(u8, MALFORMED, '\n');
    while (lines.next()) |line| : (cases += 1) {
        var fields = std.mem.splitScalar(u8, line, '\t');
        const name = fields.next().?;
        const phase = fields.next().?;
        const byte = try std.fmt.parseInt(u64, fields.next().?, 10);
        const changes = fields.next().?;
        const appended = fields.next().?;
        const hash = try std.fmt.parseInt(u64, fields.next().?, 16);
        const len = try std.fmt.parseInt(usize, fields.next().?, 10);
        const bytes = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), len);
        defer allocator.free(bytes);
        @memcpy(bytes[0..ALL_LAYOUTS.len], ALL_LAYOUTS);
        if (!std.mem.eql(u8, appended, "-")) _ = try std.fmt.hexToBytes(bytes[ALL_LAYOUTS.len..], appended);
        var runs = std.mem.tokenizeScalar(u8, changes, ' ');
        while (runs.next()) |run| {
            const equals = std.mem.indexOfScalar(u8, run, '=').?;
            const at = try std.fmt.parseInt(usize, run[0..equals], 10);
            _ = try std.fmt.hexToBytes(bytes[at..][0 .. (run.len - equals - 1) / 2], run[equals + 1 ..]);
        }
        errdefer std.debug.print("case {s}\n", .{name});
        try std.testing.expectEqual(hash, std.hash.XxHash3.hash(0, bytes));
        var diagnostic: mzpithos.Diagnostic = .{};
        if (mzpithos.open(allocator, bytes, &diagnostic)) |file| {
            try std.testing.expectEqualStrings("verify", phase);
            if (mzpithos.verify(file, &diagnostic)) |_| return error.TestUnexpectedResult else |_| {}
        } else |_| {
            try std.testing.expectEqualStrings("open", phase);
        }
        try std.testing.expectEqual(@as(?u64, byte), diagnostic.offset);
    }
    try std.testing.expectEqual(@as(usize, 49), cases);
}

test "[property] - [mzpithos]: open refuses a changed byte of the frame, and verify every other changed byte" {
    const allocator = std.testing.allocator;
    var written: mzpithos.Bytes = .empty;
    defer written.deinit(allocator);
    _ = try writeSample(allocator, .{ .memory = &written }, 997);
    for ([_][]const u8{ ALL_LAYOUTS, BLOCKS, written.items }) |original| {
        const copy = try aligned(allocator, original);
        defer allocator.free(copy);
        const sections = std.mem.readInt(u32, original[60..64], .little);
        const parents = std.mem.readInt(u32, original[72..76], .little);
        const frame = mzpithos.frameBytes(sections, parents).?;
        const stride: usize = if (original.len > 16 << 10) 61 else 1;
        var at: usize = 0;
        while (at < original.len) : (at += if (at < frame) 1 else stride) {
            for ([_]u8{ 0x01, 0x80 }) |flip| {
                @memcpy(copy, original);
                copy[at] ^= flip;
                var diagnostic: mzpithos.Diagnostic = .{};
                if (mzpithos.open(allocator, copy, &diagnostic)) |file| {
                    try std.testing.expect(at >= frame);
                    if (mzpithos.verify(file, &diagnostic)) |_| return error.TestUnexpectedResult else |_| {}
                } else |_| {
                    try std.testing.expect(at < frame);
                }
            }
        }
    }
}

test "[unit] - [mzpithos]: sections are placed by the format's rules and read back" {
    const allocator = std.testing.allocator;
    var bytes: mzpithos.Bytes = .empty;
    defer bytes.deinit(allocator);
    const identity = try writeSample(allocator, .{ .memory = &bytes }, 997);
    var sample = try Sample.init(allocator);
    defer sample.deinit(allocator);

    var diagnostic: mzpithos.Diagnostic = .{};
    const file = try mzpithos.open(allocator, bytes.items, &diagnostic);
    try mzpithos.verify(file, &diagnostic);
    try std.testing.expectEqual(identity, file.identity);
    try std.testing.expectEqualStrings("zpx.test", mzpithos.nameText(&file.kind));
    try std.testing.expectEqual(@as(u32, 3), file.kind_version);
    try std.testing.expectEqual(@as(u32, 0), file.part_index);
    try std.testing.expectEqual(@as(u32, 1), file.part_count);

    const frame = mzpithos.frameBytes(Sample.SECTIONS, 0).?;
    const offsets = [_]u64{ 640, 4096, 65536, 69632, 69632, 69696, 69760 };
    try std.testing.expectEqual(@as(u64, 128 + 72 * 7), frame);
    for (offsets, 0..) |offset, index| try std.testing.expectEqual(offset, file.entry(@intCast(index)).offset);
    try std.testing.expectEqual(@as(u64, 69763), bytes.items.len);

    try std.testing.expectEqualSlices(u8, &sample.small, file.sectionBytes(file.find("small").?));
    try std.testing.expectEqualSlices(u8, sample.streamed, file.sectionBytes(file.find("streamed").?));
    try std.testing.expectEqualSlices(u8, sample.exact, file.sectionBytes(file.find("exact").?));
    try std.testing.expectEqual(@as(usize, 0), file.sectionBytes(file.find("empty").?).len);
    try std.testing.expectEqual(@as(u64, 13), file.entry(file.find("bits").?).count);
    try std.testing.expectEqualSlices(u16, &sample.tail, try file.column(u16, file.find("tail").?));
    try std.testing.expectEqual(mzpithos.Hint.random, file.entry(file.find("streamed").?).hint);
    try std.testing.expectError(error.WrongLayout, file.column(u32, file.find("tail").?));
    try std.testing.expectEqual(@as(?u32, null), file.find("absent"));
}

test "[unit] - [mzpithos]: an offsets section reads as signed values of its width and verifies against its bytes" {
    const allocator = std.testing.allocator;
    var bytes: mzpithos.Bytes = .empty;
    defer bytes.deinit(allocator);
    var writer = try mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = "zpx.test", .kind_version = 1, .section_count = 2 });
    defer writer.deinit();
    try writer.section("name.bytes", .bytes, 1, .none, "alphabeta");
    const offsets = [_]i64{ 0, 5, 9 };
    try writer.section("name.offsets", .offsets, 8, .none, std.mem.sliceAsBytes(&offsets));
    _ = try writer.finish();
    var diagnostic: mzpithos.Diagnostic = .{};
    const file = try mzpithos.open(allocator, bytes.items, &diagnostic);
    try mzpithos.verify(file, &diagnostic);
    try std.testing.expectEqualSlices(i64, &offsets, try file.column(i64, file.find("name.offsets").?));
    try std.testing.expectError(error.WrongLayout, file.column(u64, file.find("name.offsets").?));
}

test "[property] - [mzpithos]: the same sections give the same bytes in pieces of several sizes, to a file and to memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var expected: mzpithos.Bytes = .empty;
    defer expected.deinit(allocator);
    _ = try writeSample(allocator, .{ .memory = &expected }, 60_000);

    for ([_]usize{ 1, 12, 997, 4096, 60_000 }) |piece| {
        var bytes: mzpithos.Bytes = .empty;
        defer bytes.deinit(allocator);
        _ = try writeSample(allocator, .{ .memory = &bytes }, piece);
        try std.testing.expectEqualSlices(u8, expected.items, bytes.items);
    }

    var dir = std.testing.tmpDir(.{});
    defer dir.cleanup();
    for ([_]usize{ 1, 997, 60_000 }) |piece| {
        const file = try dir.dir.createFile(io, "sample.mzpithos", .{ .read = true, .truncate = true });
        {
            defer file.close(io);
            _ = try writeSample(allocator, .{ .file = .{ .file = file, .io = io } }, piece);
        }
        const read = try dir.dir.readFileAlloc(io, "sample.mzpithos", allocator, .limited(1 << 20));
        defer allocator.free(read);
        try std.testing.expectEqualSlices(u8, expected.items, read);
    }
}

test "[edge] - [mzpithos]: a section past the gather buffer writes to a file and reads back" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const large = try allocator.alloc(u8, mzpithos.GATHER_BYTES * 2 + 5);
    defer allocator.free(large);
    for (large, 0..) |*byte, at| byte.* = @truncate(at *% 31);

    var dir = std.testing.tmpDir(.{});
    defer dir.cleanup();
    const file = try dir.dir.createFile(io, "large.mzpithos", .{ .read = true });
    {
        defer file.close(io);
        var writer = try mzpithos.Writer.init(allocator, .{ .file = .{ .file = file, .io = io } }, .{ .kind = "zpx.test", .kind_version = 1, .section_count = 2 });
        defer writer.deinit();
        try writer.section("head", .bytes, 1, .none, "a");
        try writer.begin("large", .bytes, 1, .none);
        try writer.write(large[0..10]);
        try writer.write(large[10..]);
        try writer.end();
        _ = try writer.finish();
    }
    const read = try dir.dir.readFileAlloc(io, "large.mzpithos", allocator, .limited(4 << 20));
    defer allocator.free(read);
    const bytes = try aligned(allocator, read);
    defer allocator.free(bytes);
    var diagnostic: mzpithos.Diagnostic = .{};
    const opened = try mzpithos.open(allocator, bytes, &diagnostic);
    try mzpithos.verify(opened, &diagnostic);
    try std.testing.expectEqualSlices(u8, large, opened.sectionBytes(1));
}

test "[edge] - [mzpithos]: a file of no sections is one header and opens with no sections" {
    const allocator = std.testing.allocator;
    var empty: mzpithos.Bytes = .empty;
    defer empty.deinit(allocator);
    var writer = try mzpithos.Writer.init(allocator, .{ .memory = &empty }, .{ .kind = "zpx.test", .kind_version = 1, .section_count = 0 });
    defer writer.deinit();
    _ = try writer.finish();
    try std.testing.expectEqual(@as(usize, mzpithos.HEADER_BYTES), empty.items.len);
    var diagnostic: mzpithos.Diagnostic = .{};
    const none = try mzpithos.open(allocator, empty.items, &diagnostic);
    try std.testing.expectEqual(@as(u32, 0), none.section_count);
}

test "[failure] - [mzpithos]: the writer refuses invalid names, alignments, element sizes, bitmaps, and misordered, miscounted, or repeated sections" {
    const allocator = std.testing.allocator;
    var bytes: mzpithos.Bytes = .empty;
    defer bytes.deinit(allocator);
    try std.testing.expectError(error.InvalidName, mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = "nodot", .kind_version = 0, .section_count = 1 }));
    try std.testing.expectError(error.InvalidSectionAlign, mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = "zpx.test", .kind_version = 0, .section_count = 1, .section_align = 3000 }));

    {
        var odd = try mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = "zpx.test", .kind_version = 0, .section_count = 1 });
        defer odd.deinit();
        try odd.begin("odd", .unsigned, 4, .none);
        try odd.write("abcde");
        try std.testing.expectError(error.PartialElement, odd.end());
    }
    var writer = try mzpithos.Writer.init(allocator, .{ .memory = &bytes }, .{ .kind = "zpx.test", .kind_version = 0, .section_count = 2 });
    defer writer.deinit();
    try std.testing.expectError(error.SectionOutOfTurn, writer.write("x"));
    try std.testing.expectError(error.InvalidName, writer.begin("a name too long for thirty-one bytes", .bytes, 1, .none));
    try std.testing.expectError(error.InvalidName, writer.begin("has space", .bytes, 1, .none));
    try std.testing.expectError(error.InvalidWidth, writer.begin("w", .unsigned, 3, .none));
    try writer.begin("bits", .bitmap, 0, .none);
    try writer.write(&.{0xff});
    try std.testing.expectError(error.BitmapBits, writer.endBitmap(5));
    try std.testing.expectError(error.BitmapBits, writer.endBitmap(9));
    try writer.endBitmap(8);
    try std.testing.expectError(error.SectionCount, writer.finish());
    try writer.section("bits", .bytes, 1, .none, "again");
    try std.testing.expectError(error.RepeatedName, writer.finish());
    try std.testing.expectError(error.SectionOutOfTurn, writer.begin("more", .bytes, 1, .none));
}

test "[failure] - [mzpithos]: open names the refusal and the section of a frame whose checks still hold" {
    const allocator = std.testing.allocator;
    var written: mzpithos.Bytes = .empty;
    defer written.deinit(allocator);
    _ = try writeSample(allocator, .{ .memory = &written }, 997);
    const copy = try aligned(allocator, written.items);
    defer allocator.free(copy);
    var diagnostic: mzpithos.Diagnostic = .{};

    try std.testing.expectError(error.NotMzpithos, mzpithos.open(allocator, copy[0..100], &diagnostic));

    const Case = struct { at: usize, value: u64, width: u8, expected: mzpithos.OpenError, section: ?u32 };
    const entry = mzpithos.HEADER_BYTES;
    for ([_]Case{
        .{ .at = 60, .value = 0xffff_ffff, .width = 4, .expected = error.TableBounds, .section = null },
        .{ .at = 84, .value = 4097, .width = 4, .expected = error.BadHeader, .section = null },
        .{ .at = 76, .value = 1, .width = 4, .expected = error.BadHeader, .section = null },
        .{ .at = entry + 72 + 48, .value = 4160, .width = 8, .expected = error.SectionPlacement, .section = 1 },
        .{ .at = entry + 72 + 48, .value = 100, .width = 8, .expected = error.SectionPlacement, .section = 1 },
        .{ .at = entry + 3 * 72 + 48, .value = 69700, .width = 8, .expected = error.SectionPlacement, .section = 3 },
        .{ .at = entry + 72 + 32, .value = 9, .width = 1, .expected = error.BadEntry, .section = 1 },
        .{ .at = entry + 72 + 33, .value = 3, .width = 1, .expected = error.BadEntry, .section = 1 },
        .{ .at = entry + 72 + 36, .value = 13, .width = 4, .expected = error.BadEntry, .section = 1 },
        .{ .at = entry + 72 + 34, .value = 0xffff, .width = 2, .expected = error.BadEntry, .section = 1 },
        .{ .at = entry + 5 * 72 + 34, .value = 7, .width = 2, .expected = error.BadEntry, .section = 5 },
        .{ .at = entry + 72 + 3, .value = ' ', .width = 1, .expected = error.BadEntry, .section = 1 },
        .{ .at = 96, .value = 1, .width = 8, .expected = error.IdentityCheck, .section = null },
    }) |case| {
        @memcpy(copy, written.items);
        switch (case.width) {
            1 => copy[case.at] = @intCast(case.value),
            2 => std.mem.writeInt(u16, copy[case.at..][0..2], @intCast(case.value), .little),
            4 => std.mem.writeInt(u32, copy[case.at..][0..4], @intCast(case.value), .little),
            else => std.mem.writeInt(u64, copy[case.at..][0..8], case.value, .little),
        }
        reseal(copy);
        try std.testing.expectError(case.expected, mzpithos.open(allocator, copy, &diagnostic));
        try std.testing.expectEqual(case.section, diagnostic.section);
    }

    @memcpy(copy, written.items);
    @memcpy(copy[entry + 72 ..][0..@sizeOf(mzpithos.Name)], copy[entry..][0..@sizeOf(mzpithos.Name)]);
    reseal(copy);
    try std.testing.expectError(error.BadEntry, mzpithos.open(allocator, copy, &diagnostic));
    try std.testing.expectEqual(@as(?u32, 1), diagnostic.section);

    const longer = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), written.items.len + 1);
    defer allocator.free(longer);
    @memcpy(longer[0..written.items.len], written.items);
    longer[written.items.len] = 0;
    std.mem.writeInt(u64, longer[16..24], longer.len, .little);
    reseal(longer);
    try std.testing.expectError(error.TrailingBytes, mzpithos.open(allocator, longer, &diagnostic));
}

test "[failure] - [mzpithos]: open refuses a parent kind that is repeated or no stored name, at its byte" {
    const allocator = std.testing.allocator;
    var written: mzpithos.Bytes = .empty;
    defer written.deinit(allocator);
    var writer = try mzpithos.Writer.init(allocator, .{ .memory = &written }, .{ .kind = "zpx.test", .kind_version = 3, .section_count = 0 });
    defer writer.deinit();
    _ = try writer.finish();
    const header = mzpithos.HEADER_BYTES;
    const frame: usize = @intCast(mzpithos.frameBytes(0, 2).?);
    const parent = (frame - header) / 2;
    const Case = struct { names: [2][]const u8, at: usize };
    for ([_]Case{
        .{ .names = .{ "zpx.first", "zpx.first" }, .at = header + parent },
        .{ .names = .{ "zpx.first", " " }, .at = header + parent },
        .{ .names = .{ "", "zpx.second" }, .at = header },
    }) |case| {
        const bytes = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), frame);
        defer allocator.free(bytes);
        @memset(bytes, 0);
        @memcpy(bytes[0..header], written.items[0..header]);
        for (case.names, 0..) |name, index| @memcpy(bytes[header + index * parent ..][0..name.len], name);
        std.mem.writeInt(u64, bytes[16..24], frame, .little);
        std.mem.writeInt(u32, bytes[72..76], 2, .little);
        reseal(bytes);
        var diagnostic: mzpithos.Diagnostic = .{};
        try std.testing.expectError(error.BadParent, mzpithos.open(allocator, bytes, &diagnostic));
        try std.testing.expectEqual(@as(u64, case.at), diagnostic.offset);
    }
}

test "[failure] - [mzpithos]: verify refuses an offsets section of no rows beside bytes" {
    const allocator = std.testing.allocator;
    var written: mzpithos.Bytes = .empty;
    defer written.deinit(allocator);
    var writer = try mzpithos.Writer.init(allocator, .{ .memory = &written }, .{ .kind = "zpx.test", .kind_version = 3, .section_count = 2 });
    defer writer.deinit();
    try writer.section("rows.bytes", .bytes, 1, .none, "rows");
    try writer.section("rows.offsets", .offsets, 8, .none, &.{});
    _ = try writer.finish();
    const bytes = try aligned(allocator, written.items);
    defer allocator.free(bytes);
    var diagnostic: mzpithos.Diagnostic = .{};
    const opened = try mzpithos.open(allocator, bytes, &diagnostic);
    try std.testing.expectError(error.Offsets, mzpithos.verify(opened, &diagnostic));
    try std.testing.expectEqual(@as(?u32, 1), diagnostic.section);
}

test "[unit] - [mzpithos]: a section started over holds only what is written after, in memory and in a file" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const long: [70_000]u8 = @splat(7);
    var identities: [4]u64 = undefined;
    for (&identities, 0..) |*identity, trial| {
        var bytes: mzpithos.Bytes = .empty;
        defer bytes.deinit(allocator);
        const file = try directory.dir.createFile(io, "restarted", .{ .read = true });
        defer file.close(io);
        const sink: mzpithos.Sink = if (trial % 2 == 0) .{ .memory = &bytes } else .{ .file = .{ .file = file, .io = io } };
        var writer = try mzpithos.Writer.init(allocator, sink, .{ .kind = "test.kind", .kind_version = 1, .section_count = 2 });
        defer writer.deinit();
        try std.testing.expectError(error.SectionOutOfTurn, writer.restart());
        try writer.begin("rows", .bytes, 1, .none);
        if (trial >= 2) {
            try writer.write(long[0..100]);
            try writer.write(&long);
            try writer.restart();
        }
        try writer.write("abcdef");
        try writer.write(long[0..69_000]);
        try writer.end();
        try writer.section("rest", .bytes, 1, .none, "xyz");
        identity.* = try writer.finish();
        if (sink == .file) try bytes.resize(allocator, @intCast(try file.length(io)));
        if (sink == .file) try std.testing.expectEqual(bytes.items.len, try file.readPositionalAll(io, bytes.items, 0));
        var diagnostic: mzpithos.Diagnostic = .{};
        try mzpithos.verify(try mzpithos.open(allocator, bytes.items, &diagnostic), &diagnostic);
    }
    for (identities[1..]) |identity| try std.testing.expectEqual(identities[0], identity);
}
