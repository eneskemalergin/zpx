//! The mzPithos file format, frame version 0, as mzPithos 0.1.0 specifies it (`docs/format.md` of
//! that project): a 128-byte header, a table of named and typed sections, a table of parents, and
//! the sections, each placed so it can be used in place from a read-only map. zpx's own search
//! space is one kind of it (`space.zig`); this file knows no kind.
//!
//! - Frame: names, kinds, layouts, hints, the 72-byte section entry and the 40-byte parent, the
//!   checks (XXH3-64, seed 0, over the header, the tables, and each section), and the identity,
//!   which hashes the kind and each section's name, layout, width, count, and check, so it names
//!   content and never placement.
//! - Writer: a whole file (part 0 of 1, build 0, no parents, every merge rule unset) written one
//!   section at a time in table order, into the caller's file by positional writes or into the
//!   caller's aligned list, which grows with the writer's allocator, so the caller makes and
//!   frees it with that one. A section shorter than the section align is held in one buffer of
//!   that size until it ends and is placed at the next 64 bytes; one that reaches the section
//!   align starts at the next multiple of it and streams to its place. Writes to a file are
//!   gathered in a 1 MiB buffer, so a section written in small pieces costs one system call a
//!   mebibyte; each `write` is one update of the section's hash, so callers write pieces of a few
//!   kibibytes or more. `finish` writes the tables, then the header, and returns the identity; the
//!   caller publishes the file (`streams.Output`), since a reader must never see it half written.
//!   Memory is the two buffers and 72 bytes a declared section, whatever the file's size.
//! - Reader: `open` checks a whole file's bytes, mapped or in memory, before handing out anything,
//!   with every refusal the format lists; a refusal names its section and file offset in a
//!   `Diagnostic` where it has one. Entries and parents are decoded from the bytes on request, so
//!   an open file holds nothing but the bytes, which the caller owns and keeps unchanged until it
//!   is done; open's only allocation, an order of the section names to find a repeat, is freed
//!   before it returns. Sections are slices of the bytes, typed ones checked against their layout
//!   and width. `verify` reads what open does not: every section's check, the zero padding, the
//!   bits past a bitmap's count, and the shared conventions (`X.offsets` beside `X.bytes`,
//!   `X.valid`, `X.q`).

const std = @import("std");

pub const HEADER_BYTES = 128;
pub const ENTRY_BYTES = 72;
const PARENT_BYTES = 40;
const NAME_BYTES = 32;
pub const SMALL_ALIGN = 64;
pub const MIN_SECTION_ALIGN: u32 = 4096;
pub const MAX_SECTION_ALIGN: u32 = 1 << 21;
const MAGIC = "MZPITHOS";

pub const Layout = enum(u8) {
    unsigned = 1,
    signed = 2,
    float = 3,
    bitmap = 4,
    offsets = 5,
    bytes = 6,
    records = 7,
};

pub const Hint = enum(u8) {
    none = 0,
    sequential = 1,
    random = 2,
};

pub const Name = [NAME_BYTES]u8;

pub const Entry = struct {
    name: Name,
    layout: Layout,
    hint: Hint,
    merge: u16 = 0,
    width: u32,
    count: u64,
    offset: u64,
    length: u64,
    check: u64,
};

const NameError = error{InvalidName};

pub const Bytes = std.array_list.Aligned(u8, .fromByteUnits(SMALL_ALIGN));

// --- Frame ---

fn name(text: []const u8) NameError!Name {
    if (text.len == 0 or text.len >= NAME_BYTES) return error.InvalidName;
    var out: Name = @splat(0);
    for (text, 0..) |byte, at| {
        if (byte < 0x21 or byte > 0x7e) return error.InvalidName;
        out[at] = byte;
    }
    return out;
}

fn kind(text: []const u8) NameError!Name {
    const out = try name(text);
    if (text[0] == '.' or text[text.len - 1] == '.' or std.mem.indexOfScalar(u8, text, '.') == null) return error.InvalidName;
    return out;
}

pub fn nameText(stored: *const Name) []const u8 {
    return stored[0 .. std.mem.indexOfScalar(u8, stored, 0) orelse NAME_BYTES];
}

fn storedName(stored: *const Name) bool {
    const text = nameText(stored);
    for (stored[text.len..]) |byte| if (byte != 0) return false;
    _ = name(text) catch return false;
    return true;
}

fn storedKind(stored: *const Name) bool {
    if (!storedName(stored)) return false;
    _ = kind(nameText(stored)) catch return false;
    return true;
}

fn validWidth(layout: Layout, width: u32) bool {
    return switch (layout) {
        .unsigned, .signed => width == 1 or width == 2 or width == 4 or width == 8,
        .float, .offsets => width == 4 or width == 8,
        .bitmap => width == 0,
        .bytes => width == 1,
        .records => width >= 1,
    };
}

fn lengthOf(layout: Layout, width: u32, count: u64) ?u64 {
    if (layout == .bitmap) return count / 8 + @intFromBool(count % 8 != 0);
    return std.math.mul(u64, width, count) catch null;
}

pub fn frameBytes(sections: u64, parents: u64) ?u64 {
    const tables = std.math.add(u64, std.math.mul(u64, sections, ENTRY_BYTES) catch return null, std.math.mul(u64, parents, PARENT_BYTES) catch return null) catch return null;
    return std.math.add(u64, HEADER_BYTES, tables) catch null;
}

fn alignUp(value: u64, to: u64) ?u64 {
    const raised = std.math.add(u64, value, to - 1) catch return null;
    return raised & ~(to - 1);
}

fn hash(bytes: []const u8) u64 {
    return std.hash.XxHash3.hash(0, bytes);
}

fn little(comptime T: type, value: T) [@sizeOf(T)]u8 {
    var out: [@sizeOf(T)]u8 = undefined;
    std.mem.writeInt(T, &out, value, .little);
    return out;
}

fn int(comptime T: type, bytes: []const u8, at: usize) T {
    return std.mem.readInt(T, bytes[at..][0..@sizeOf(T)], .little);
}

fn encodeEntry(entry: Entry) [ENTRY_BYTES]u8 {
    var out: [ENTRY_BYTES]u8 = undefined;
    out[0..NAME_BYTES].* = entry.name;
    out[32] = @intFromEnum(entry.layout);
    out[33] = @intFromEnum(entry.hint);
    out[34..36].* = little(u16, entry.merge);
    out[36..40].* = little(u32, entry.width);
    out[40..48].* = little(u64, entry.count);
    out[48..56].* = little(u64, entry.offset);
    out[56..64].* = little(u64, entry.length);
    out[64..72].* = little(u64, entry.check);
    return out;
}

fn identityOf(stored_kind: *const Name, kind_version: u32, entries: anytype) u64 {
    var hasher = std.hash.XxHash3.init(0);
    hasher.update(stored_kind);
    hasher.update(&little(u32, kind_version));
    for (0..entries.entryCount()) |index| {
        const entry = entries.entryAt(index);
        var part: [NAME_BYTES + 21]u8 = undefined;
        part[0..NAME_BYTES].* = entry.name;
        part[32] = @intFromEnum(entry.layout);
        part[33..37].* = little(u32, entry.width);
        part[37..45].* = little(u64, entry.count);
        part[45..53].* = little(u64, entry.check);
        hasher.update(&part);
    }
    return hasher.final();
}

const Listed = struct {
    entries: []const Entry,

    fn entryCount(listed: Listed) usize {
        return listed.entries.len;
    }

    fn entryAt(listed: Listed, index: usize) Entry {
        return listed.entries[index];
    }

    fn nameAt(listed: Listed, index: u32) Name {
        return listed.entries[index].name;
    }
};

fn firstRepeat(allocator: std.mem.Allocator, names: anytype, count: usize) error{OutOfMemory}!?usize {
    if (count < 2) return null;
    const order = try allocator.alloc(u32, count);
    defer allocator.free(order);
    for (order, 0..) |*slot, index| slot.* = @intCast(index);
    std.mem.sortUnstable(u32, order, names, struct {
        fn less(context: @TypeOf(names), a: u32, b: u32) bool {
            return switch (std.mem.order(u8, &context.nameAt(a), &context.nameAt(b))) {
                .lt => true,
                .gt => false,
                .eq => a < b,
            };
        }
    }.less);
    for (order[1..], order[0 .. order.len - 1]) |later, earlier| {
        if (std.mem.eql(u8, &names.nameAt(later), &names.nameAt(earlier))) return @max(later, earlier);
    }
    return null;
}

// --- Writer ---

pub const WriteError = error{
    InvalidName,
    InvalidWidth,
    InvalidSectionAlign,
    SectionOutOfTurn,
    SectionCount,
    RepeatedName,
    PartialElement,
    BitmapBits,
    FileTooLarge,
} || std.mem.Allocator.Error || std.Io.File.WritePositionalError || std.Io.File.SetLengthError;

pub const WriterOptions = struct {
    kind: []const u8,
    kind_version: u32,
    section_count: u32,
    section_align: u32 = MIN_SECTION_ALIGN,
};

pub const Sink = union(enum) {
    file: struct { file: std.Io.File, io: std.Io },
    memory: *Bytes,
};

pub const GATHER_BYTES = 1 << 20;

pub const Writer = struct {
    allocator: std.mem.Allocator,
    sink: Sink,
    kind: Name,
    kind_version: u32,
    section_align: u32,
    entries: []Entry,
    done: u32 = 0,
    position: u64,
    head: []u8,
    gather: []u8,
    gather_start: u64 = 0,
    gather_len: usize = 0,
    current: ?Current = null,

    const Current = struct {
        entry: Entry,
        hasher: std.hash.XxHash3,
        held: usize = 0,
        start: ?u64 = null,
        written: u64 = 0,
        last: u8 = 0,
        stale: struct { start: u64 = 0, end: u64 = 0 } = .{},
    };

    pub fn init(allocator: std.mem.Allocator, sink: Sink, options: WriterOptions) WriteError!Writer {
        const section_align = options.section_align;
        if (section_align < MIN_SECTION_ALIGN or section_align > MAX_SECTION_ALIGN or !std.math.isPowerOfTwo(section_align)) return error.InvalidSectionAlign;
        const stored_kind = kind(options.kind) catch return error.InvalidName;
        const frame = frameBytes(options.section_count, 0).?;
        const entries = try allocator.alloc(Entry, options.section_count);
        errdefer allocator.free(entries);
        const head = try allocator.alloc(u8, section_align);
        errdefer allocator.free(head);
        const gather: []u8 = if (sink == .file) try allocator.alloc(u8, GATHER_BYTES) else &.{};
        errdefer allocator.free(gather);
        if (sink == .memory) {
            sink.memory.clearRetainingCapacity();
            try sink.memory.appendNTimes(allocator, 0, @intCast(frame));
        }
        return .{
            .allocator = allocator,
            .sink = sink,
            .kind = stored_kind,
            .kind_version = options.kind_version,
            .section_align = section_align,
            .entries = entries,
            .position = frame,
            .head = head,
            .gather = gather,
        };
    }

    pub fn deinit(writer: *Writer) void {
        writer.allocator.free(writer.gather);
        writer.allocator.free(writer.head);
        writer.allocator.free(writer.entries);
        writer.* = undefined;
    }

    pub fn begin(writer: *Writer, section_name: []const u8, layout: Layout, width: u32, hint: Hint) WriteError!void {
        if (writer.current != null or writer.done == writer.entries.len) return error.SectionOutOfTurn;
        if (!validWidth(layout, width)) return error.InvalidWidth;
        const stored = try name(section_name);
        writer.current = .{
            .entry = .{ .name = stored, .layout = layout, .hint = hint, .width = width, .count = 0, .offset = 0, .length = 0, .check = 0 },
            .hasher = std.hash.XxHash3.init(0),
        };
    }

    pub fn write(writer: *Writer, bytes: []const u8) WriteError!void {
        const current = &(writer.current orelse return error.SectionOutOfTurn);
        if (bytes.len == 0) return;
        current.hasher.update(bytes);
        current.last = bytes[bytes.len - 1];
        if (current.start) |start| {
            try writer.put(bytes, start + current.written);
            current.written += bytes.len;
        } else if (current.held + bytes.len < writer.head.len) {
            @memcpy(writer.head[current.held..][0..bytes.len], bytes);
            current.held += bytes.len;
        } else {
            const start = alignUp(writer.position, writer.section_align) orelse return error.FileTooLarge;
            current.start = start;
            try writer.put(writer.head[0..current.held], start);
            try writer.put(bytes, start + current.held);
            current.written = current.held + bytes.len;
        }
    }

    pub fn restart(writer: *Writer) WriteError!void {
        const current = &(writer.current orelse return error.SectionOutOfTurn);
        var stale = current.stale;
        if (current.start) |start| stale = .{ .start = start, .end = @max(stale.end, start + current.written) };
        current.* = .{ .entry = current.entry, .hasher = std.hash.XxHash3.init(0), .stale = stale };
    }

    pub fn end(writer: *Writer) WriteError!void {
        const current = &(writer.current orelse return error.SectionOutOfTurn);
        if (current.entry.layout == .bitmap) return error.BitmapBits;
        const length = writer.currentLength();
        if (length % current.entry.width != 0) return error.PartialElement;
        return writer.close(length / current.entry.width);
    }

    pub fn endBitmap(writer: *Writer, bits: u64) WriteError!void {
        const current = &(writer.current orelse return error.SectionOutOfTurn);
        if (current.entry.layout != .bitmap) return error.BitmapBits;
        if (lengthOf(.bitmap, 0, bits).? != writer.currentLength()) return error.BitmapBits;
        if (bits % 8 != 0 and current.last >> @intCast(bits % 8) != 0) return error.BitmapBits;
        return writer.close(bits);
    }

    pub fn section(writer: *Writer, section_name: []const u8, layout: Layout, width: u32, hint: Hint, bytes: []const u8) WriteError!void {
        try writer.begin(section_name, layout, width, hint);
        try writer.write(bytes);
        try writer.end();
    }

    pub fn finish(writer: *Writer) WriteError!u64 {
        if (writer.current != null) return error.SectionOutOfTurn;
        if (writer.done != writer.entries.len) return error.SectionCount;
        if (try firstRepeat(writer.allocator, Listed{ .entries = writer.entries }, writer.entries.len) != null) return error.RepeatedName;
        try writer.flush();
        const tables = try writer.allocator.alloc(u8, writer.entries.len * ENTRY_BYTES);
        defer writer.allocator.free(tables);
        for (writer.entries, 0..) |entry, index| tables[index * ENTRY_BYTES ..][0..ENTRY_BYTES].* = encodeEntry(entry);
        const identity = identityOf(&writer.kind, writer.kind_version, Listed{ .entries = writer.entries });
        var header: [HEADER_BYTES]u8 = @splat(0);
        header[0..8].* = MAGIC.*;
        header[16..24].* = little(u64, writer.position);
        header[24..56].* = writer.kind;
        header[56..60].* = little(u32, writer.kind_version);
        header[60..64].* = little(u32, @intCast(writer.entries.len));
        header[64..72].* = little(u64, HEADER_BYTES);
        header[80..84].* = little(u32, 1);
        header[84..88].* = little(u32, writer.section_align);
        header[96..104].* = little(u64, identity);
        header[104..112].* = little(u64, hash(tables));
        header[120..128].* = little(u64, hash(header[0..120]));
        try writer.direct(tables, HEADER_BYTES);
        try writer.direct(&header, 0);
        switch (writer.sink) {
            .file => |f| try f.file.setLength(f.io, writer.position),
            .memory => |list| list.shrinkRetainingCapacity(@intCast(writer.position)),
        }
        return identity;
    }

    fn currentLength(writer: *const Writer) u64 {
        const current = writer.current.?;
        return if (current.start == null) current.held else current.written;
    }

    fn close(writer: *Writer, count: u64) WriteError!void {
        const current = &writer.current.?;
        var entry = current.entry;
        entry.count = count;
        entry.check = current.hasher.final();
        if (current.start) |start| {
            entry.offset = start;
            entry.length = current.written;
        } else {
            entry.length = current.held;
            entry.offset = if (current.held == 0) writer.position else alignUp(writer.position, SMALL_ALIGN) orelse return error.FileTooLarge;
            try writer.put(writer.head[0..current.held], entry.offset);
        }
        writer.position = std.math.add(u64, entry.offset, entry.length) catch return error.FileTooLarge;
        // Bytes a section left behind when it started over would be padding, which is zero.
        const zeros: [512]u8 = @splat(0);
        var at = @max(writer.position, current.stale.start);
        while (at < current.stale.end) {
            const len: usize = @intCast(@min(zeros.len, current.stale.end - at));
            try writer.put(zeros[0..len], at);
            at += len;
        }
        writer.entries[writer.done] = entry;
        writer.done += 1;
        writer.current = null;
    }

    fn put(writer: *Writer, bytes: []const u8, offset: u64) WriteError!void {
        if (bytes.len == 0) return;
        switch (writer.sink) {
            .memory => |list| {
                const end_at = std.math.cast(usize, offset + bytes.len) orelse return error.FileTooLarge;
                if (list.items.len < end_at) try list.appendNTimes(writer.allocator, 0, end_at - list.items.len);
                @memcpy(list.items[@intCast(offset)..end_at], bytes);
            },
            .file => {
                if (writer.gather_len > 0) {
                    const gathered_end = writer.gather_start + writer.gather_len;
                    if (offset >= gathered_end and offset - gathered_end + bytes.len <= writer.gather.len - writer.gather_len) {
                        const gap: usize = @intCast(offset - gathered_end);
                        @memset(writer.gather[writer.gather_len..][0..gap], 0);
                        @memcpy(writer.gather[writer.gather_len + gap ..][0..bytes.len], bytes);
                        writer.gather_len += gap + bytes.len;
                        return;
                    }
                    try writer.flush();
                }
                if (bytes.len >= writer.gather.len) return writer.direct(bytes, offset);
                @memcpy(writer.gather[0..bytes.len], bytes);
                writer.gather_start = offset;
                writer.gather_len = bytes.len;
            },
        }
    }

    fn flush(writer: *Writer) WriteError!void {
        if (writer.gather_len == 0) return;
        const pending = writer.gather[0..writer.gather_len];
        writer.gather_len = 0;
        try writer.direct(pending, writer.gather_start);
    }

    fn direct(writer: *Writer, bytes: []const u8, offset: u64) WriteError!void {
        switch (writer.sink) {
            .file => |f| try f.file.writePositionalAll(f.io, bytes, offset),
            .memory => |list| @memcpy(list.items[@intCast(offset)..][0..bytes.len], bytes),
        }
    }
};

// --- Reader ---

pub const OpenError = error{
    NotMzpithos,
    UnknownFrameVersion,
    BadHeader,
    HeaderCheck,
    FileLength,
    TableBounds,
    TableCheck,
    BadEntry,
    SectionPlacement,
    BadParent,
    TrailingBytes,
    IdentityCheck,
    OutOfMemory,
};

pub const Diagnostic = struct {
    section: ?u32 = null,
    offset: ?u64 = null,
};

pub const File = struct {
    bytes: []align(SMALL_ALIGN) const u8,
    kind: Name,
    kind_version: u32,
    section_count: u32,
    parent_count: u32,
    part_index: u32,
    part_count: u32,
    identity: u64,

    pub fn entry(file: File, index: u32) Entry {
        const raw = file.bytes[HEADER_BYTES + @as(usize, index) * ENTRY_BYTES ..][0..ENTRY_BYTES];
        return .{
            .name = raw[0..NAME_BYTES].*,
            .layout = @enumFromInt(raw[32]),
            .hint = @enumFromInt(raw[33]),
            .merge = int(u16, raw, 34),
            .width = int(u32, raw, 36),
            .count = int(u64, raw, 40),
            .offset = int(u64, raw, 48),
            .length = int(u64, raw, 56),
            .check = int(u64, raw, 64),
        };
    }

    pub fn find(file: File, text: []const u8) ?u32 {
        const wanted = name(text) catch return null;
        for (0..file.section_count) |index| {
            if (std.mem.eql(u8, file.bytes[HEADER_BYTES + index * ENTRY_BYTES ..][0..NAME_BYTES], &wanted)) return @intCast(index);
        }
        return null;
    }

    pub fn sectionBytes(file: File, index: u32) []const u8 {
        const found = file.entry(index);
        return file.bytes[@intCast(found.offset)..][0..@intCast(found.length)];
    }

    pub fn column(file: File, comptime T: type, index: u32) error{WrongLayout}![]const T {
        const found = file.entry(index);
        const expected = layoutOf(T);
        if (found.width != @sizeOf(T) or (found.layout != expected and !(found.layout == .offsets and expected == .signed))) return error.WrongLayout;
        if (found.length == 0) return &.{};
        const bytes: []align(SMALL_ALIGN) const u8 = @alignCast(file.bytes[@intCast(found.offset)..][0..@intCast(found.length)]);
        return std.mem.bytesAsSlice(T, bytes);
    }

    fn nameAt(file: File, index: u32) Name {
        return file.bytes[HEADER_BYTES + @as(usize, index) * ENTRY_BYTES ..][0..NAME_BYTES].*;
    }

    fn parentKindAt(file: File, index: u32) Name {
        const at = HEADER_BYTES + @as(usize, file.section_count) * ENTRY_BYTES + @as(usize, index) * PARENT_BYTES;
        return file.bytes[at..][0..NAME_BYTES].*;
    }

    fn entryCount(file: File) usize {
        return file.section_count;
    }

    fn entryAt(file: File, index: usize) Entry {
        return file.entry(@intCast(index));
    }
};

fn layoutOf(comptime T: type) Layout {
    return switch (@typeInfo(T)) {
        .int => |info| if (info.signedness == .unsigned) .unsigned else .signed,
        .float => .float,
        else => .records,
    };
}

pub fn open(allocator: std.mem.Allocator, bytes: []align(SMALL_ALIGN) const u8, diagnostic: *Diagnostic) OpenError!File {
    diagnostic.* = .{};
    if (bytes.len < HEADER_BYTES or !std.mem.eql(u8, bytes[0..8], MAGIC)) return fail(diagnostic, error.NotMzpithos, null, 0);
    if (int(u32, bytes, 8) != 0) return fail(diagnostic, error.UnknownFrameVersion, null, 8);
    if (int(u64, bytes, 120) != hash(bytes[0..120])) return fail(diagnostic, error.HeaderCheck, null, 120);
    if (int(u32, bytes, 12) != 0) return fail(diagnostic, error.BadHeader, null, 12);
    if (int(u64, bytes, 112) != 0) return fail(diagnostic, error.BadHeader, null, 112);
    if (int(u64, bytes, 16) != bytes.len) return fail(diagnostic, error.FileLength, null, 16);
    if (int(u64, bytes, 64) != HEADER_BYTES) return fail(diagnostic, error.TableBounds, null, 64);
    const file: File = .{
        .bytes = bytes,
        .kind = bytes[24..56].*,
        .kind_version = int(u32, bytes, 56),
        .section_count = int(u32, bytes, 60),
        .parent_count = int(u32, bytes, 72),
        .part_index = int(u32, bytes, 76),
        .part_count = int(u32, bytes, 80),
        .identity = int(u64, bytes, 96),
    };
    const frame = frameBytes(file.section_count, file.parent_count).?;
    if (frame > bytes.len) return fail(diagnostic, error.TableBounds, null, 60);
    if (!storedKind(&file.kind)) return fail(diagnostic, error.BadHeader, null, 24);
    if (file.part_index >= file.part_count) return fail(diagnostic, error.BadHeader, null, 76);
    const section_align = int(u32, bytes, 84);
    if (section_align < MIN_SECTION_ALIGN or section_align > MAX_SECTION_ALIGN or !std.math.isPowerOfTwo(section_align)) return fail(diagnostic, error.BadHeader, null, 84);
    if (int(u64, bytes, 104) != hash(bytes[HEADER_BYTES..@intCast(frame)])) return fail(diagnostic, error.TableCheck, null, 104);

    var previous_end = frame;
    var data_end = frame;
    for (0..file.section_count) |position| {
        const index: u32 = @intCast(position);
        const raw = bytes[HEADER_BYTES + position * ENTRY_BYTES ..][0..ENTRY_BYTES];
        const entry_at = HEADER_BYTES + position * ENTRY_BYTES;
        const stored: Name = raw[0..NAME_BYTES].*;
        if (!storedName(&stored)) return fail(diagnostic, error.BadEntry, index, entry_at);
        const layout = std.enums.fromInt(Layout, raw[32]) orelse return fail(diagnostic, error.BadEntry, index, entry_at + 32);
        if (std.enums.fromInt(Hint, raw[33]) == null) return fail(diagnostic, error.BadEntry, index, entry_at + 33);
        const merge = int(u16, raw, 34);
        const width = int(u32, raw, 36);
        const count = int(u64, raw, 40);
        const offset = int(u64, raw, 48);
        const length = int(u64, raw, 56);
        if (!validWidth(layout, width)) return fail(diagnostic, error.BadEntry, index, entry_at + 36);
        if (lengthOf(layout, width, count) != length) return fail(diagnostic, error.BadEntry, index, entry_at + 56);
        const merge_allowed = switch (merge) {
            0, 0xFFFD, 0xFFFE => true,
            0xFFFF => layout == .unsigned,
            else => layout == .unsigned and merge - 1 < position,
        };
        if (!merge_allowed) return fail(diagnostic, error.BadEntry, index, entry_at + 34);
        const end_at = std.math.add(u64, offset, length) catch return fail(diagnostic, error.SectionPlacement, index, entry_at + 48);
        if (offset < previous_end or end_at > bytes.len) return fail(diagnostic, error.SectionPlacement, index, entry_at + 48);
        if (length == 0) {
            if (offset != previous_end) return fail(diagnostic, error.SectionPlacement, index, entry_at + 48);
        } else {
            const unit: u64 = if (length < section_align) SMALL_ALIGN else section_align;
            if (offset % unit != 0) return fail(diagnostic, error.SectionPlacement, index, entry_at + 48);
            data_end = end_at;
        }
        previous_end = end_at;
    }
    if (try firstRepeat(allocator, file, file.section_count)) |repeat| {
        return fail(diagnostic, error.BadEntry, @intCast(repeat), HEADER_BYTES + @as(u64, repeat) * ENTRY_BYTES);
    }
    for (0..file.parent_count) |position| {
        const at = HEADER_BYTES + @as(u64, file.section_count) * ENTRY_BYTES + position * PARENT_BYTES;
        const parent_kind: Name = bytes[@intCast(at)..][0..NAME_BYTES].*;
        if (!storedKind(&parent_kind)) return fail(diagnostic, error.BadParent, null, at);
    }
    if (try firstRepeat(allocator, ParentKinds{ .file = file }, file.parent_count)) |repeat| {
        return fail(diagnostic, error.BadParent, null, HEADER_BYTES + @as(u64, file.section_count) * ENTRY_BYTES + @as(u64, repeat) * PARENT_BYTES);
    }
    if (data_end != bytes.len) return fail(diagnostic, error.TrailingBytes, null, 16);
    if (file.identity != identityOf(&file.kind, file.kind_version, file)) return fail(diagnostic, error.IdentityCheck, null, 96);
    return file;
}

const ParentKinds = struct {
    file: File,

    fn nameAt(kinds: ParentKinds, index: u32) Name {
        return kinds.file.parentKindAt(index);
    }
};

fn fail(diagnostic: *Diagnostic, err: OpenError, section_index: ?u32, offset: u64) OpenError {
    diagnostic.* = .{ .section = section_index, .offset = offset };
    return err;
}

pub const VerifyError = error{
    SectionCheck,
    Padding,
    BitmapBits,
    Offsets,
    Valid,
    Quantization,
};

pub fn verify(file: File, diagnostic: *Diagnostic) VerifyError!void {
    diagnostic.* = .{};
    var previous_end = frameBytes(file.section_count, file.parent_count).?;
    for (0..file.section_count) |position| {
        const index: u32 = @intCast(position);
        const found = file.entry(index);
        if (std.mem.indexOfNone(u8, file.bytes[@intCast(previous_end)..@intCast(found.offset)], &.{0})) |at| {
            return verifyFail(diagnostic, error.Padding, index, previous_end + at);
        }
        const bytes = file.sectionBytes(index);
        if (hash(bytes) != found.check) return verifyFail(diagnostic, error.SectionCheck, index, found.offset);
        if (found.layout == .bitmap and found.count % 8 != 0 and bytes[bytes.len - 1] >> @intCast(found.count % 8) != 0) {
            return verifyFail(diagnostic, error.BitmapBits, index, found.offset + found.length - 1);
        }
        previous_end = found.offset + found.length;
    }
    for (0..file.section_count) |position| {
        const index: u32 = @intCast(position);
        const found = file.entry(index);
        const text = nameText(&found.name);
        if (found.layout == .offsets) try checkOffsets(file, index, found, text, diagnostic);
        if (std.mem.endsWith(u8, text, ".valid")) try checkValid(file, index, found, text, diagnostic);
        if (std.mem.endsWith(u8, text, ".q") and (found.layout != .float or found.width != 8 or found.count != 2)) {
            return verifyFail(diagnostic, error.Quantization, index, entryAt(index));
        }
    }
}

fn checkOffsets(file: File, index: u32, found: Entry, text: []const u8, diagnostic: *Diagnostic) VerifyError!void {
    if (!std.mem.endsWith(u8, text, ".offsets")) return verifyFail(diagnostic, error.Offsets, index, found.offset);
    var paired: [NAME_BYTES]u8 = undefined;
    const stem = text[0 .. text.len - ".offsets".len];
    const bytes_name = std.fmt.bufPrint(&paired, "{s}.bytes", .{stem}) catch return verifyFail(diagnostic, error.Offsets, index, found.offset);
    const bytes_index = file.find(bytes_name) orelse return verifyFail(diagnostic, error.Offsets, index, found.offset);
    const bytes_entry = file.entry(bytes_index);
    if (bytes_entry.layout != .bytes) return verifyFail(diagnostic, error.Offsets, index, found.offset);
    if (found.count == 0) {
        if (bytes_entry.length != 0) return verifyFail(diagnostic, error.Offsets, index, found.offset);
        return;
    }
    const values = file.sectionBytes(index);
    var previous: i64 = 0;
    for (0..@intCast(found.count)) |at| {
        const value: i64 = if (found.width == 8) int(i64, values, at * 8) else int(i32, values, at * 4);
        if ((at == 0 and value != 0) or value < previous) return verifyFail(diagnostic, error.Offsets, index, found.offset + at * found.width);
        previous = value;
    }
    if (previous != bytes_entry.length) return verifyFail(diagnostic, error.Offsets, index, found.offset + found.length - found.width);
}

fn checkValid(file: File, index: u32, found: Entry, text: []const u8, diagnostic: *Diagnostic) VerifyError!void {
    const column_name = text[0 .. text.len - ".valid".len];
    const column_index = file.find(column_name) orelse return;
    if (found.layout != .bitmap) return verifyFail(diagnostic, error.Valid, index, entryAt(index) + 32);
    if (found.count != file.entry(column_index).count) return verifyFail(diagnostic, error.Valid, index, entryAt(index) + 40);
}

fn entryAt(index: u32) u64 {
    return HEADER_BYTES + @as(u64, index) * ENTRY_BYTES;
}

fn verifyFail(diagnostic: *Diagnostic, err: VerifyError, section_index: u32, offset: u64) VerifyError {
    diagnostic.* = .{ .section = section_index, .offset = offset };
    return err;
}
