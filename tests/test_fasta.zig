//! The FASTA format: reading records strictly and leniently, failure locations, normalization,
//! the alphabet, writing records, and opening an input as a reader.

const std = @import("std");

const fasta = @import("zpx").fasta;
const streams = @import("zpx").streams;
const cli = @import("main").cli;
const fuzz = @import("fuzz");
const command = @import("command");

// --- Tests ---

test "[property] - [protein reader]: preserves records across buffered and unbuffered short reads" {
    const input = ">first description\r\n aaK \r\n\n>second\nRRk";
    for ([_]usize{ 0, 1, 2, 64 }) |capacity| {
        for ([_]usize{ 1, 17 }) |chunk_size| {
            var backing: [64]u8 = undefined;
            const calls = [_]std.testing.Reader.Call{.{ .buffer = input }};
            var chunked = std.testing.Reader.init(backing[0..capacity], &calls);
            chunked.artificial_limit = .limited(chunk_size);

            var reader = fasta.Reader.init(std.testing.allocator, &chunked.interface, 0, .strict);
            defer reader.deinit();

            const first = (try reader.next()).?;
            try std.testing.expectEqual(@as(u32, 0), first.number);
            try std.testing.expectEqualStrings("first", first.identifier);
            try std.testing.expectEqualStrings("description", first.description);
            try std.testing.expectEqualStrings("AAK", first.sequence);

            const second = (try reader.next()).?;
            try std.testing.expectEqual(@as(u32, 1), second.number);
            try std.testing.expectEqualStrings("second", second.identifier);
            try std.testing.expectEqualStrings("RRK", second.sequence);
            try std.testing.expect((try reader.next()) == null);
        }
    }
}

test "[property] - [protein writer]: written records read back with the tag, description, and sequence" {
    const input = ">first  two\twords \naa\nK\n>second\n\n>third\tdesc\nRR\n";
    var source = std.Io.Reader.fixed(input);
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    var written: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&written);
    while (try reader.next()) |record| try fasta.writeRecord(&writer, &.{ "rev_", record.identifier }, record.description, record.sequence);
    try std.testing.expectEqualStrings(">rev_first two\twords\nAAK\n>rev_second\n\n>rev_third desc\nRR\n", writer.buffered());

    var again = std.Io.Reader.fixed(writer.buffered());
    var second_reader = fasta.Reader.init(std.testing.allocator, &again, 0, .strict);
    defer second_reader.deinit();
    for ([_][3][]const u8{ .{ "rev_first", "two\twords", "AAK" }, .{ "rev_second", "", "" }, .{ "rev_third", "desc", "RR" } }) |expected| {
        const record = (try second_reader.next()).?;
        try std.testing.expectEqualStrings(expected[0], record.identifier);
        try std.testing.expectEqualStrings(expected[1], record.description);
        try std.testing.expectEqualStrings(expected[2], record.sequence);
    }
    try std.testing.expect((try second_reader.next()) == null);
}

test "[unit] - [protein reader]: records and logged issues carry the reader's input, and failure is null until a read fails" {
    var log: fasta.IssueLog = .{};
    var lenient_input = std.Io.Reader.fixed(">a\nA1K\n>b\nR\n");
    var lenient = fasta.Reader.init(std.testing.allocator, &lenient_input, 3, .{ .lenient = &log });
    defer lenient.deinit();
    const first = (try lenient.next()).?;
    try std.testing.expectEqual(@as(u16, 3), first.input);
    try std.testing.expectEqual(@as(u32, 0), first.number);
    try std.testing.expectEqualStrings("AK", first.sequence);
    try std.testing.expectEqual(@as(u32, 1), (try lenient.next()).?.number);
    try std.testing.expect((try lenient.next()) == null);
    try std.testing.expectEqual(@as(usize, 1), log.total());
    try std.testing.expectEqual(fasta.Issue{ .kind = .invalid_sequence_byte, .input = 3, .line = 2, .column = 2, .byte = '1' }, log.first[0]);
    try std.testing.expectEqual(@as(?fasta.Location, null), lenient.failedAt());
    try std.testing.expectEqual(@as(u32, 2), lenient.count());

    var strict_input = std.Io.Reader.fixed(">a\nA1K\n");
    var strict = fasta.Reader.init(std.testing.allocator, &strict_input, 3, .strict);
    defer strict.deinit();
    try std.testing.expectEqual(@as(?fasta.Location, null), strict.failedAt());
    try std.testing.expectError(error.InvalidSequenceByte, strict.next());
    try std.testing.expectEqual(fasta.Location{ .line = 2, .column = 2, .byte = '1' }, strict.failedAt().?);
    try std.testing.expectEqual(@as(u32, 0), strict.count());
}

test "[edge] - [protein reader]: lenient numbering counts records with an empty identifier or an empty sequence" {
    var log: fasta.IssueLog = .{};
    var input = std.Io.Reader.fixed(">a\n>\nK\n>c\n\n>d\nR\n");
    var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .{ .lenient = &log });
    defer reader.deinit();
    for ([_][2][]const u8{ .{ "a", "" }, .{ "", "K" }, .{ "c", "" }, .{ "d", "R" } }, 0..) |expected, number| {
        const record = (try reader.next()).?;
        try std.testing.expectEqual(number, record.number);
        try std.testing.expectEqualStrings(expected[0], record.identifier);
        try std.testing.expectEqualStrings(expected[1], record.sequence);
    }
    try std.testing.expect((try reader.next()) == null);
}

test "[edge] - [protein reader]: a byte-order mark at the start is skipped in both modes, and only there" {
    const plain = ">a desc\nACDK\n>b\nRR\n";
    var log: fasta.IssueLog = .{};
    for ([_]fasta.Mode{ .strict, .{ .lenient = &log } }) |mode| {
        var marked_input = std.Io.Reader.fixed("\xEF\xBB\xBF" ++ plain);
        var marked = fasta.Reader.init(std.testing.allocator, &marked_input, 0, mode);
        defer marked.deinit();
        var plain_input = std.Io.Reader.fixed(plain);
        var unmarked = fasta.Reader.init(std.testing.allocator, &plain_input, 0, mode);
        defer unmarked.deinit();
        while (try unmarked.next()) |want| {
            const got = (try marked.next()).?;
            try std.testing.expectEqualStrings(want.identifier, got.identifier);
            try std.testing.expectEqualStrings(want.description, got.description);
            try std.testing.expectEqualStrings(want.sequence, got.sequence);
        }
        try std.testing.expect((try marked.next()) == null);
        try std.testing.expect(marked.byteOrderMark());
        try std.testing.expect(!unmarked.byteOrderMark());
    }
    try std.testing.expectEqual(@as(usize, 0), log.total());

    var alone_input = std.Io.Reader.fixed("\xEF\xBB\xBF");
    var alone = fasta.Reader.init(std.testing.allocator, &alone_input, 0, .strict);
    defer alone.deinit();
    try std.testing.expect((try alone.next()) == null);
    try std.testing.expect(alone.byteOrderMark());
    var before_input = std.Io.Reader.fixed("\xEF\xBB\xBF AC\n>a\nK\n");
    var before = fasta.Reader.init(std.testing.allocator, &before_input, 0, .strict);
    defer before.deinit();
    try std.testing.expectError(error.SequenceBeforeHeader, before.next());
    try std.testing.expectEqual(fasta.Location{ .line = 1, .column = 2, .byte = null }, before.failedAt().?);

    var later_input = std.Io.Reader.fixed(">a\nK\n\xEF\xBB\xBFK\n");
    var later = fasta.Reader.init(std.testing.allocator, &later_input, 0, .strict);
    defer later.deinit();
    try std.testing.expectError(error.InvalidSequenceByte, later.next());
    try std.testing.expectEqual(fasta.Location{ .line = 3, .column = 1, .byte = 0xEF }, later.failedAt().?);
    try std.testing.expect(!later.byteOrderMark());
}

test "[unit] - [protein reader]: a stop at the end of a protein is read past, one inside it reads as X, and both are counted" {
    const Case = struct { text: []const u8, sequences: []const []const u8, ending: u64 = 0, inside: u64 = 0 };
    const cases = [_]Case{
        .{ .text = ">a\nMKAAK*\n>b\nMR\n", .sequences = &.{ "MKAAK", "MR" }, .ending = 1 },
        .{ .text = ">a\nMKAAK\n*\n>b\nmr*", .sequences = &.{ "MKAAK", "MR" }, .ending = 2 },
        .{ .text = ">a\r\nMKAAK*\r\n\r\n>b\r\nMR* \t\r\n", .sequences = &.{ "MKAAK", "MR" }, .ending = 2 },
        .{ .text = ">a\nMK**AAK\nR*\nMK***\n", .sequences = &.{"MKXXAAKRXMK"}, .ending = 1, .inside = 3 },
        .{ .text = ">a\n*MK\n>b\n*\n>c\n\n", .sequences = &.{ "XMK", "", "" }, .ending = 1, .inside = 1 },
        .{ .text = ">a\n" ++ "K" ** 100 ++ "*" ++ "r" ** 100 ++ "*\n>b\n" ++ "A" ** 60 ++ "\n*\n" ++ "A" ** 60 ++ "\n", .sequences = &.{ "K" ** 100 ++ "X" ++ "R" ** 100, "A" ** 60 ++ "X" ++ "A" ** 60 }, .ending = 1, .inside = 2 },
    };
    for (cases) |case| for ([_]usize{ 0, 64, 4096 }) |capacity| for ([_]bool{ false, true }) |lenient| {
        var backing: [4096]u8 = undefined;
        var source = std.testing.Reader.init(backing[0..capacity], &.{.{ .buffer = case.text }});
        var log: fasta.IssueLog = .{};
        var reader = fasta.Reader.init(std.testing.allocator, &source.interface, 0, if (lenient) .{ .lenient = &log } else .strict);
        defer reader.deinit();
        for (case.sequences) |sequence| try std.testing.expectEqualStrings(sequence, (try reader.next()).?.sequence);
        try std.testing.expect((try reader.next()) == null);
        try std.testing.expectEqual(fasta.Stops{ .ending = case.ending, .inside = case.inside }, reader.stops);
        try std.testing.expectEqual(@as(usize, 0), log.total());
    };
}

test "[unit] - [protein reader]: the 0x01 between the merged headers of an NCBI nr record stays in its description, and is refused in an identifier" {
    const merged = "kinase [Escherichia coli]\x01WP_2.1 kinase [Salmonella enterica]\x01WP_3.1 kinase";
    for ([_][]const u8{ merged, "a\x01b" }) |description| {
        const text = try std.mem.concat(std.testing.allocator, u8, &.{ ">WP_1.1 ", description, "\nMK\n" });
        defer std.testing.allocator.free(text);
        var input = std.Io.Reader.fixed(text);
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        const record = (try reader.next()).?;
        try std.testing.expectEqualStrings("WP_1.1", record.identifier);
        try std.testing.expectEqualStrings(description, record.description);
    }
    const Refused = struct { text: []const u8, err: fasta.Error, column: usize, byte: u8 };
    for ([_]Refused{
        .{ .text = ">WP_1.1\x01WP_2.1 " ++ merged ++ "\nMK\n", .err = error.InvalidIdentifierByte, .column = 8, .byte = 0x01 },
        .{ .text = ">WP_1.1 a\x01b\x02\nMK\n", .err = error.InvalidDescriptionByte, .column = 12, .byte = 0x02 },
        .{ .text = ">WP_1.1 " ++ merged ++ "\x7f\nMK\n", .err = error.InvalidDescriptionByte, .column = 9 + merged.len, .byte = 0x7f },
    }) |case| {
        var input = std.Io.Reader.fixed(case.text);
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        try std.testing.expectError(case.err, reader.next());
        try std.testing.expectEqual(fasta.Location{ .line = 1, .column = case.column, .byte = case.byte }, reader.failedAt().?);
    }
}

test "[failure] - [protein reader]: a control byte in a description is refused strictly and logged leniently; a tab is not one" {
    var tabbed_input = std.Io.Reader.fixed(">a one\ttwo\nK\n");
    var tabbed = fasta.Reader.init(std.testing.allocator, &tabbed_input, 0, .strict);
    defer tabbed.deinit();
    try std.testing.expectEqualStrings("one\ttwo", (try tabbed.next()).?.description);

    for ([_]u8{ 0x02, 0x0b, 0x1f, 0x7f }) |byte| {
        const text = [_]u8{ '>', 'a', ' ', 'o', byte, 'k', '\n', 'K', '\n', '>', 'b', '\n', 'R', '\n' };
        var strict_input = std.Io.Reader.fixed(&text);
        var strict = fasta.Reader.init(std.testing.allocator, &strict_input, 0, .strict);
        defer strict.deinit();
        try std.testing.expectError(error.InvalidDescriptionByte, strict.next());
        try std.testing.expectEqual(fasta.Location{ .line = 1, .column = 5, .byte = byte }, strict.failedAt().?);

        var log: fasta.IssueLog = .{};
        var lenient_input = std.Io.Reader.fixed(&text);
        var lenient = fasta.Reader.init(std.testing.allocator, &lenient_input, 2, .{ .lenient = &log });
        defer lenient.deinit();
        const first = (try lenient.next()).?;
        try std.testing.expectEqualStrings(&.{ 'o', byte, 'k' }, first.description);
        try std.testing.expectEqualStrings("R", (try lenient.next()).?.sequence);
        try std.testing.expectEqual(fasta.Issue{ .kind = .invalid_description_byte, .input = 2, .line = 1, .column = 5, .byte = byte }, log.first[0]);
        try std.testing.expectEqual(@as(usize, 1), log.total());
    }
}

test "[failure] - [protein reader]: a control byte anywhere in a long description is found where it is, and a long description without one reads whole" {
    var text: [90]u8 = undefined;
    for ([_]u8{ 0x02, 0x1f, 0x7f }) |byte| {
        for (0..80) |position| {
            @memcpy(text[0..3], ">a ");
            for (text[3..83], 0..) |*slot, at| slot.* = if (at == position) byte else if (at % 7 == 3) '\t' else 'a' + @as(u8, @intCast(at % 26));
            @memcpy(text[83..90], "\nKAAAK\n");
            var input = std.Io.Reader.fixed(&text);
            var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
            defer reader.deinit();
            try std.testing.expectError(error.InvalidDescriptionByte, reader.next());
            try std.testing.expectEqual(fasta.Location{ .line = 1, .column = 4 + position, .byte = byte }, reader.failedAt().?);
        }
    }
    for (text[3..83], 0..) |*slot, at| slot.* = if (at % 2 == 0) '\t' else 'x';
    var input = std.Io.Reader.fixed(&text);
    var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
    defer reader.deinit();
    try std.testing.expectEqualStrings(text[4..83], (try reader.next()).?.description);
}

test "[failure] - [protein reader]: keeps byte locations across short reads and retries" {
    const input = ">first\r\nAK\r\n>next\r\n  " ++ "A" ** 40 ++ "-\r\n>last\nR\n";
    for ([_]usize{ 0, 1, 2, 64 }) |capacity| {
        var backing: [64]u8 = undefined;
        const calls = [_]std.testing.Reader.Call{.{ .buffer = input }};
        var chunked = std.testing.Reader.init(backing[0..capacity], &calls);
        chunked.artificial_limit = .limited(17);
        var reader = fasta.Reader.init(std.testing.allocator, &chunked.interface, 0, .strict);
        defer reader.deinit();
        try std.testing.expectEqualStrings("first", (try reader.next()).?.identifier);
        for (0..3) |_| {
            try std.testing.expectError(error.InvalidSequenceByte, reader.next());
            try std.testing.expectEqual(fasta.Location{ .line = 4, .column = 43, .byte = '-' }, reader.failedAt().?);
        }
    }
}

test "[failure] - [protein reader]: a blank inside a sequence line is refused at its own column, after a short or a long run of residues" {
    inline for (.{ 2, 40, 80 }) |run| {
        var input = std.Io.Reader.fixed(">a\n" ++ "K" ** run ++ " " ++ "A" ** 70 ++ "\n");
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        try std.testing.expectError(error.InvalidSequenceByte, reader.next());
        try std.testing.expectEqual(fasta.Location{ .line = 2, .column = run + 1, .byte = ' ' }, reader.failedAt().?);
    }
}

test "[failure] - [protein reader]: a read that fails halfway names the record it was in and ends the reading" {
    var bytes = ">a\nK\n>b\nRR".*;
    var source: std.Io.Reader = .{ .vtable = std.Io.Reader.failing.vtable, .buffer = &bytes, .seek = 0, .end = bytes.len };
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    try std.testing.expectEqualStrings("K", (try reader.next()).?.sequence);
    for (0..2) |_| try std.testing.expectError(error.ReadFailed, reader.next());
    const found = reader.failureIn("input.fa", null).?;
    try std.testing.expectEqual(@as(?u64, 1), found.record);
    try std.testing.expectEqual(null, found.position);
    try std.testing.expectEqualStrings("b", found.identifier.?.bytes[0..found.identifier.?.len]);
}

test "[edge] - [protein reader]: returns no records for empty input" {
    var reader = std.Io.Reader.fixed("");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    try std.testing.expect((try fasta_reader.next()) == null);
    try std.testing.expect((try fasta_reader.next()) == null);
}

test "[property] - [protein reader]: random line layouts read back as the generated sequence" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0xfa57a);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    var expected: std.ArrayList(u8) = .empty;
    defer expected.deinit(allocator);

    for (0..300) |round| {
        text.clearRetainingCapacity();
        expected.clearRetainingCapacity();
        const crlf = random.boolean();
        const newline: []const u8 = if (crlf) "\r\n" else "\n";
        try text.appendSlice(allocator, ">protein description");
        try text.appendSlice(allocator, newline);
        const bad_line = if (round % 3 == 0) random.uintLessThan(usize, 6) else std.math.maxInt(usize);
        var bad_column: usize = 0;
        for (0..6) |line_index| {
            const len = random.uintLessThan(usize, 100);
            const pad_front = random.uintLessThan(usize, 3);
            const bad_at = if (line_index == bad_line and len > 0) random.uintLessThan(usize, len) else std.math.maxInt(usize);
            const mixed_case = random.uintLessThan(usize, 10) < 3;
            for (0..pad_front) |_| try text.append(allocator, if (random.boolean()) ' ' else '\t');
            for (0..len) |index| {
                const upper = 'A' + random.uintLessThan(u8, 26);
                if (index == bad_at) {
                    bad_column = pad_front + index + 1;
                    try text.append(allocator, "1+-.@[`{"[random.uintLessThan(usize, 8)]);
                } else if (mixed_case and random.uintLessThan(usize, 10) == 0) {
                    try text.append(allocator, upper + ('a' - 'A'));
                } else {
                    try text.append(allocator, upper);
                }
                try expected.append(allocator, upper);
            }
            if (random.boolean()) try text.append(allocator, ' ');
            try text.appendSlice(allocator, newline);
        }

        for ([_]usize{ 64, 65, 100, 4096 }) |capacity| {
            const buffer = try allocator.alloc(u8, capacity);
            defer allocator.free(buffer);
            var limited = std.testing.Reader.init(buffer, &.{.{ .buffer = text.items }});
            var reader = fasta.Reader.init(allocator, &limited.interface, 0, .strict);
            defer reader.deinit();
            if (bad_line != std.math.maxInt(usize) and bad_column != 0) {
                try std.testing.expectError(error.InvalidSequenceByte, reader.next());
                try std.testing.expectEqual(bad_line + 2, reader.failedAt().?.line);
                try std.testing.expectEqual(bad_column, reader.failedAt().?.column);
                continue;
            }
            const record = (try reader.next()).?;
            try std.testing.expectEqualStrings(expected.items, record.sequence);
            try std.testing.expect((try reader.next()) == null);
        }
    }
}

test "[property] - [protein reader]: buffered reads, which take whole letter lines a chunk at a time, read like unbuffered ones" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x1e77e5);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);

    for (0..120) |round| {
        text.clearRetainingCapacity();
        const crlf = round % 4 == 0;
        const faults = round % 4 != 1;
        for (0..1 + random.uintLessThan(usize, 6)) |record| {
            try text.append(allocator, '>');
            if (faults and random.uintLessThan(usize, 8) == 0) try text.append(allocator, ' ');
            const header_len = random.uintLessThan(usize, 150);
            for (0..header_len) |index| {
                const pick = random.uintLessThan(usize, 40);
                const byte: u8 = if (index == 0 and pick < 30) 'p' else switch (pick) {
                    0...2 => ' ',
                    3 => '\t',
                    4 => if (faults and random.uintLessThan(usize, 20) == 0) 0x01 else '|',
                    else => 'a' + random.uintLessThan(u8, 26),
                };
                try text.append(allocator, byte);
            }
            if (header_len == 0) try text.print(allocator, "r{d}", .{record});
            try text.appendSlice(allocator, if (crlf) "\r\n" else "\n");
            for (0..random.uintLessThan(usize, 12)) |_| {
                const len = if (random.boolean()) 60 else random.uintLessThan(usize, 130);
                const lower = random.uintLessThan(usize, 4) == 0;
                for (0..len) |_| {
                    const upper = 'A' + random.uintLessThan(u8, 26);
                    const pick = random.uintLessThan(usize, 400);
                    const byte: u8 = if (faults and pick == 0) '*' else if (faults and pick == 1) ' ' else if (lower and pick < 80) upper + ('a' - 'A') else upper;
                    try text.append(allocator, byte);
                }
                if (faults and random.uintLessThan(usize, 10) == 0) try text.append(allocator, '\t');
                try text.appendSlice(allocator, if (crlf) "\r\n" else "\n");
            }
        }
        if (random.boolean()) _ = text.pop();

        for ([_]bool{ false, true }) |lenient| {
            var unbuffered_log: fasta.IssueLog = .{};
            var unbuffered_source = std.testing.Reader.init(&.{}, &.{.{ .buffer = text.items }});
            var unbuffered = try readEverything(allocator, &unbuffered_source.interface, if (lenient) &unbuffered_log else null);
            defer unbuffered.records.deinit(allocator);

            for ([_]usize{ 64, 97, 128, 1000, 1 << 16 }) |capacity| {
                const buffer = try allocator.alloc(u8, capacity);
                defer allocator.free(buffer);
                var log: fasta.IssueLog = .{};
                var source = std.testing.Reader.init(buffer, &.{.{ .buffer = text.items }});
                var buffered = try readEverything(allocator, &source.interface, if (lenient) &log else null);
                defer buffered.records.deinit(allocator);
                try std.testing.expectEqualStrings(unbuffered.records.items, buffered.records.items);
                try std.testing.expectEqual(unbuffered.failure, buffered.failure);
                try std.testing.expectEqual(unbuffered.line, buffered.line);
                try std.testing.expectEqual(unbuffered.column, buffered.column);
                try std.testing.expectEqual(unbuffered_log.total(), log.total());
                try std.testing.expectEqualSlices(fasta.Issue, unbuffered_log.first[0..unbuffered_log.len], log.first[0..log.len]);
            }
        }
    }
}

test "[property] - [protein reader]: lenient reading logs every fault where it is and keeps the rest" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x1e9);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    var issues: std.ArrayList(fasta.Issue) = .empty;
    defer issues.deinit(allocator);
    var names: std.ArrayList(u8) = .empty;
    defer names.deinit(allocator);
    var residues: std.ArrayList(u8) = .empty;
    defer residues.deinit(allocator);
    var bounds: std.ArrayList([4]usize) = .empty;
    defer bounds.deinit(allocator);

    for (0..200) |_| {
        text.clearRetainingCapacity();
        issues.clearRetainingCapacity();
        names.clearRetainingCapacity();
        residues.clearRetainingCapacity();
        bounds.clearRetainingCapacity();
        var line: usize = 0;
        for (0..random.uintLessThan(usize, 3)) |_| {
            line += 1;
            if (random.boolean()) {
                try text.appendSlice(allocator, "  \t\n");
            } else {
                try text.appendSlice(allocator, " AC\n");
                try issues.append(allocator, .{ .kind = .sequence_before_header, .input = 0, .line = line, .column = 2, .byte = null });
            }
        }
        for (0..1 + random.uintLessThan(usize, 5)) |record| {
            line += 1;
            const name_start = names.items.len;
            switch (random.uintLessThan(u8, 5)) {
                0 => {
                    try text.appendSlice(allocator, "> \t\n");
                    try issues.append(allocator, .{ .kind = .empty_identifier, .input = 0, .line = line, .column = 4, .byte = null });
                },
                1 => {
                    try text.appendSlice(allocator, ">id\x01x desc\n");
                    try names.appendSlice(allocator, "id\x01x");
                    try issues.append(allocator, .{ .kind = .invalid_identifier_byte, .input = 0, .line = line, .column = 4, .byte = 0x01 });
                },
                2 => {
                    try text.print(allocator, ">p{d} de\tx\x7fsc\n", .{record});
                    try names.print(allocator, "p{d}", .{record});
                    const column = std.fmt.count(">p{d} de\tx", .{record}) + 1;
                    try issues.append(allocator, .{ .kind = .invalid_description_byte, .input = 0, .line = line, .column = column, .byte = 0x7f });
                },
                else => {
                    try text.print(allocator, ">p{d} desc\n", .{record});
                    try names.print(allocator, "p{d}", .{record});
                },
            }
            const residue_start = residues.items.len;
            for (0..random.uintLessThan(usize, 4)) |_| {
                line += 1;
                const len = random.uintLessThan(usize, 70);
                const pad = random.uintLessThan(usize, 2);
                for (0..pad) |_| try text.append(allocator, ' ');
                for (0..len) |column| {
                    if (random.uintLessThan(usize, 25) == 0) {
                        const bad = "1+-.@[`{"[random.uintLessThan(usize, 8)];
                        try text.append(allocator, bad);
                        try issues.append(allocator, .{ .kind = .invalid_sequence_byte, .input = 0, .line = line, .column = pad + column + 1, .byte = bad });
                    } else {
                        const upper = 'A' + random.uintLessThan(u8, 26);
                        try text.append(allocator, if (random.uintLessThan(usize, 5) == 0) upper + ('a' - 'A') else upper);
                        try residues.append(allocator, upper);
                    }
                }
                try text.append(allocator, '\n');
            }
            try bounds.append(allocator, .{ name_start, names.items.len, residue_start, residues.items.len });
        }
        var source = std.Io.Reader.fixed(text.items);
        var log: fasta.IssueLog = .{};
        var reader = fasta.Reader.init(allocator, &source, 0, .{ .lenient = &log });
        defer reader.deinit();
        for (bounds.items) |b| {
            const got = (try reader.next()).?;
            try std.testing.expectEqualStrings(names.items[b[0]..b[1]], got.identifier);
            try std.testing.expectEqualStrings(residues.items[b[2]..b[3]], got.sequence);
        }
        try std.testing.expect((try reader.next()) == null);
        try std.testing.expectEqual(issues.items.len, log.total());
        try std.testing.expectEqual(@min(issues.items.len, fasta.IssueLog.CAPACITY), log.len);
        try std.testing.expectEqualSlices(fasta.Issue, issues.items[0..log.len], log.first[0..log.len]);
        var tally = std.enums.EnumArray(fasta.IssueKind, usize).initFill(0);
        for (issues.items) |issue| tally.getPtr(issue.kind).* += 1;
        for (std.enums.values(fasta.IssueKind)) |kind| try std.testing.expectEqual(tally.get(kind), log.counts.get(kind));
    }
}

test "[edge] - [protein reader]: lenient logging keeps the first IssueLog.CAPACITY issues and counts all 150" {
    var log: fasta.IssueLog = .{};
    var input = std.Io.Reader.fixed(">a\n" ++ "-" ** 150 ++ "\n");
    var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .{ .lenient = &log });
    defer reader.deinit();
    try std.testing.expectEqualStrings("", (try reader.next()).?.sequence);
    try std.testing.expect((try reader.next()) == null);
    try std.testing.expectEqual(@as(usize, 150), log.total());
    try std.testing.expectEqual(@as(usize, fasta.IssueLog.CAPACITY), log.len);
    try std.testing.expectEqual(fasta.Issue{ .kind = .invalid_sequence_byte, .input = 0, .line = 2, .column = 1, .byte = '-' }, log.first[0]);
    try std.testing.expectEqual(fasta.Issue{ .kind = .invalid_sequence_byte, .input = 0, .line = 2, .column = fasta.IssueLog.CAPACITY, .byte = '-' }, log.first[fasta.IssueLog.CAPACITY - 1]);
}

fn readPathWithAllocator(allocator: std.mem.Allocator, path: []const u8) !void {
    var opened = try streams.openPath(allocator, std.testing.io, path, 0, .strict);
    defer opened.deinit();
    try std.testing.expectEqualStrings("AAK" ** 40, (try opened.reader.next()).?.sequence);
    const last = (try opened.reader.next()).?;
    try std.testing.expectEqualStrings("next", last.identifier);
    try std.testing.expectEqualStrings("MK", last.sequence);
    try std.testing.expect((try opened.reader.next()) == null);
}

test "[integration] - [protein reader]: releases owned file buffers on allocation failure" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">id\n" ++ "aak" ** 40 ++ "\n>next\nmk\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);

    try std.testing.checkAllAllocationFailures(std.testing.allocator, readPathWithAllocator, .{path});
}

test "[failure] - [protein reader]: repeats the first error without consuming more input" {
    const cases = [_]struct { input: []const u8, err: anyerror }{
        .{ .input = ">first\nAK\n>\nAA\n>third\nR\n", .err = error.EmptyIdentifier },
        .{ .input = ">first\nAK-\nAA\n>third\nR\n", .err = error.InvalidSequenceByte },
        .{ .input = "AK\n>next\nAA\n", .err = error.SequenceBeforeHeader },
        .{ .input = ">bad\x01\nAA\n>next\nR\n", .err = error.InvalidIdentifierByte },
        .{ .input = "ACD\n>id\nK\n", .err = error.SequenceBeforeHeader },
        .{ .input = "  >id\nACD\n", .err = error.SequenceBeforeHeader },
        .{ .input = ">id\nAC-\n", .err = error.InvalidSequenceByte },
        .{ .input = ">   \n", .err = error.EmptyIdentifier },
    };
    for (cases) |case| {
        var input = std.Io.Reader.fixed(case.input);
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        try std.testing.expectError(case.err, reader.next());
        const consumed = input.seek;
        for (0..3) |_| {
            try std.testing.expectError(case.err, reader.next());
            try std.testing.expectEqual(consumed, input.seek);
        }
    }
}

test "[failure] - [protein reader]: refuses a record past the 2^32 - 1 records of one input" {
    var input = std.Io.Reader.fixed(">first\nAK\n");
    var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
    defer reader.deinit();
    reader.restart(std.math.maxInt(u32), 0);
    try std.testing.expectError(error.TooManyRecords, reader.next());

    var last_input = std.Io.Reader.fixed(">first\nAK\n>second\nR\n");
    var last = fasta.Reader.init(std.testing.allocator, &last_input, 0, .strict);
    defer last.deinit();
    last.restart(std.math.maxInt(u32) - 1, 0);
    try std.testing.expectEqual(@as(u32, 4294967294), (try last.next()).?.number);
    try std.testing.expectError(error.TooManyRecords, last.next());
}

test "[edge] - [protein reader]: preserves sequence bytes across line and buffer boundaries" {
    const pattern = "ACDEFGHIKLMNPQRSTVWYBXZ";
    const expected = pattern ** ((64 * 1024 + 1) / pattern.len + 1);
    var input: std.ArrayList(u8) = .empty;
    defer input.deinit(std.testing.allocator);
    for ([_]usize{ 31, 32, 33, 4095, 4096, 4097, 65535, 65536, 65537 }) |length| {
        for ([_][]const u8{ "\n", "\r\n", "" }) |ending| {
            for ([_]bool{ false, true }) |lowercase| {
                input.clearRetainingCapacity();
                try input.appendSlice(std.testing.allocator, ">long\r\n");
                for (expected[0..length]) |byte| {
                    try input.append(std.testing.allocator, if (lowercase) std.ascii.toLower(byte) else byte);
                }
                try input.appendSlice(std.testing.allocator, ending);

                var reader_buffer: [4096]u8 = undefined;
                var calls = [_]std.testing.Reader.Call{.{ .buffer = input.items }};
                var reader = std.testing.Reader.init(&reader_buffer, &calls);
                var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader.interface, 0, .strict);
                defer fasta_reader.deinit();

                const record = (try fasta_reader.next()).?;
                try std.testing.expectEqualStrings("long", record.identifier);
                try std.testing.expectEqualStrings(expected[0..length], record.sequence);
                try std.testing.expect((try fasta_reader.next()) == null);
            }
        }
    }
}

test "[edge] - [protein reader]: preserves long headers across buffers and subsequent records" {
    const identifier_pattern = "protein_0123456789";
    const description_pattern = "description_9876543210";
    const identifier = identifier_pattern ** ((64 * 1024 + 1) / identifier_pattern.len + 1);
    const description = description_pattern ** ((64 * 1024 + 1) / description_pattern.len + 1);
    const reader_buffer = try std.testing.allocator.alloc(u8, 64 * 1024);
    defer std.testing.allocator.free(reader_buffer);
    var input: std.ArrayList(u8) = .empty;
    defer input.deinit(std.testing.allocator);
    try input.ensureTotalCapacity(std.testing.allocator, 2 * (64 * 1024 + 1) + 64);

    for ([_]usize{ 4096, 65536 }) |buffer_size| {
        for ([_]usize{ buffer_size - 2, buffer_size - 1, buffer_size, buffer_size + 1 }) |length| {
            for ([_][]const u8{ "\n", "\r\n" }) |ending| {
                errdefer std.debug.print("buffer={d}, header field={d}, CRLF={}\n", .{
                    buffer_size, length, ending.len == 2,
                });
                input.clearRetainingCapacity();
                for ([_][]const u8{
                    ">",                       identifier[0..length],  ending, "aaK", ending,
                    ">second ",                description[0..length], ending, "rR",  ending,
                    ">last short description", ending,                 "mK",
                }) |part| try input.appendSlice(std.testing.allocator, part);

                var calls = [_]std.testing.Reader.Call{.{ .buffer = input.items }};
                var reader = std.testing.Reader.init(reader_buffer[0..buffer_size], &calls);
                var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader.interface, 0, .strict);
                defer fasta_reader.deinit();

                const records = [_]struct {
                    identifier: []const u8,
                    description: []const u8,
                    sequence: []const u8,
                }{
                    .{ .identifier = identifier[0..length], .description = "", .sequence = "AAK" },
                    .{ .identifier = "second", .description = description[0..length], .sequence = "RR" },
                    .{ .identifier = "last", .description = "short description", .sequence = "MK" },
                };
                for (records, 0..) |expected, number| {
                    const record = (try fasta_reader.next()) orelse return error.MissingRecord;
                    try std.testing.expectEqual(@as(u16, 0), record.input);
                    try std.testing.expectEqual(number, record.number);
                    try std.testing.expectEqualStrings(expected.identifier, record.identifier);
                    try std.testing.expectEqualStrings(expected.description, record.description);
                    try std.testing.expectEqualStrings(expected.sequence, record.sequence);
                }
                try std.testing.expect((try fasta_reader.next()) == null);
            }
        }
    }
}

test "[property] - [protein reader]: accepts exactly the alphabet, in either case" {
    for (0..256) |value| {
        const byte: u8 = @intCast(value);
        if (byte == '\n' or byte == '\r' or byte == '>' or byte == ' ' or byte == '\t' or byte == '*') continue;
        const text = [_]u8{ '>', 'p', '\n', 'A', byte, 'A', '\n' };
        var input = std.Io.Reader.fixed(&text);
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        const upper = std.ascii.toUpper(byte);
        if (upper >= 'A' and upper <= 'Z') {
            const record = (try reader.next()) orelse return error.MissingRecord;
            try std.testing.expectEqualStrings(&.{ 'A', upper, 'A' }, record.sequence);
        } else {
            try std.testing.expectError(error.InvalidSequenceByte, reader.next());
        }
    }
}

test "[fuzz] - [protein reader]: any bytes read alike through short reads, and lenient reading keeps what strict reading returns" {
    try fuzz.run(fuzzReader, &.{
        &.{">p1 desc\nACDK\nmk\n\n>p2\r\nRR\r\n"},
        &.{"AC\n>\n>x\x01 y\nA1C\n>z\n  W*W  \n"},
        &.{" \t\n>only"},
        &.{@embedFile("data/check-malformed.fa")},
    });
}

fn fuzzReader(_: void, smith: *std.testing.Smith) !void {
    const allocator = std.testing.allocator;
    var input: [fuzz.MAX_PART]u8 = undefined;
    const bytes = input[0..smith.slice(&input)];

    var whole = std.Io.Reader.fixed(bytes);
    var strict = try readEverything(allocator, &whole, null);
    defer strict.records.deinit(allocator);

    var buffer: [64]u8 = undefined;
    var pieces = std.testing.Reader.init(&buffer, &.{.{ .buffer = bytes }});
    var short = try readEverything(allocator, &pieces.interface, null);
    defer short.records.deinit(allocator);
    try std.testing.expectEqualStrings(strict.records.items, short.records.items);
    try std.testing.expectEqual(strict.failure, short.failure);
    try std.testing.expectEqual(strict.line, short.line);
    try std.testing.expectEqual(strict.column, short.column);

    var log: fasta.IssueLog = .{};
    var again = std.Io.Reader.fixed(bytes);
    var lenient = try readEverything(allocator, &again, &log);
    defer lenient.records.deinit(allocator);
    try std.testing.expectEqual(null, lenient.failure);
    try std.testing.expect(std.mem.startsWith(u8, lenient.records.items, strict.records.items));
    if (strict.failure == null) {
        try std.testing.expectEqualStrings(strict.records.items, lenient.records.items);
        try std.testing.expectEqual(0, log.total());
    } else {
        try std.testing.expect(log.total() > 0);
    }
}

const ReadOutcome = struct {
    records: std.ArrayList(u8) = .empty,
    failure: ?anyerror = null,
    line: usize = 0,
    column: usize = 0,
};

fn readEverything(allocator: std.mem.Allocator, source: *std.Io.Reader, log: ?*fasta.IssueLog) !ReadOutcome {
    var reader = fasta.Reader.init(allocator, source, 0, if (log) |issues| .{ .lenient = issues } else .strict);
    defer reader.deinit();
    var outcome: ReadOutcome = .{};
    errdefer outcome.records.deinit(allocator);
    while (true) {
        const record = reader.next() catch |err| switch (err) {
            error.SequenceBeforeHeader, error.EmptyIdentifier, error.InvalidIdentifierByte, error.InvalidDescriptionByte, error.InvalidSequenceByte => {
                outcome.failure = err;
                outcome.line = reader.failedAt().?.line;
                outcome.column = reader.failedAt().?.column;
                return outcome;
            },
            else => return err,
        } orelse return outcome;
        for (record.sequence) |byte| try std.testing.expect(byte >= 'A' and byte <= 'Z');
        try outcome.records.print(allocator, "{d}@{d}:{s}{d}:{s}{d}:{s}", .{ record.number, record.offset, record.identifier, record.description.len, record.description, record.sequence.len, record.sequence });
    }
}

test "[cli] - [protein reader]: names each input error with its line and column, and a missing input with its path" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = "" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    const cases = [_]struct { input: []const u8, line: []const u8 }{
        .{ .input = "\n \tAC\n", .line = ":2:3: input error: sequence before the first header [input.sequence-before-header]\n" },
        .{ .input = ">id\r\n \tAc- \r\n", .line = ":2:5: input error: byte '-' is not a residue, in record 1 (id) [input.sequence-byte]\n" },
        .{ .input = ">bad\x7f\nA\n", .line = ":1:5: input error: identifier byte 0x7f, in record 1 (bad\\x7f) [input.identifier-byte]\n" },
        .{ .input = "\n> \t\n", .line = ":2:4: input error: record 1 has an empty identifier [input.empty-identifier]\n" },
        .{ .input = ">a\nK\n>b c\x02\nR\n", .line = ":3:5: input error: description byte 0x02, in record 2 (b) [input.description-byte]\n" },
        .{ .input = ">first\r\nAK\r\n>next\r\nAT\x00\r\n", .line = ":4:3: input error: byte 0x00 is not a residue, in record 2 (next) [input.sequence-byte]\n" },
        .{ .input = ">id\nA\xc3", .line = ":2:2: input error: byte 0xc3 is not a residue, in record 1 (id) [input.sequence-byte]\n" },
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [1024]u8 = undefined;
    var expected_buffer: [1024]u8 = undefined;
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = case.input });
        const result = try command.run(&.{ "digest", input_path, "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}{s}", .{ input_path, case.line });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }

    try directory.dir.deleteFile(std.testing.io, "input.fa");
    for ([_][]const []const u8{ &.{ "digest", input_path, "--digest", "trypsin" }, &.{ "rules", "--explain", "--rule-file", input_path } }) |args| {
        const result = try command.run(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}: system error: cannot open: no such file [system.open]\n", .{input_path});
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}
