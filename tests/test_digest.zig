//! Tests the digest command across input, cleavage, and output.

const std = @import("std");

const fasta = @import("fasta");
const digest = @import("digest");
const cleavage = @import("cleavage");
const rules = @import("rules");

const VALID_FIXTURE = @embedFile("data/digest.fa");
const PROFILE_FIXTURE = @embedFile("data/digest-profiles.fa");

fn scalarSites(resolved: rules.Profile, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    for (sequence, 0..) |residue, index| {
        const next = if (index + 1 < sequence.len) sequence[index + 1] else null;
        const previous = if (index > 0) sequence[index - 1] else null;
        const cuts = scalarCut(resolved.identity, residue, previous, next);
        if (!cuts or index + 1 == sequence.len) continue;
        out[count] = index + 1;
        count += 1;
    }
    return count;
}

fn scalarCut(
    identity: []const u8,
    residue: u8,
    previous: ?u8,
    next: ?u8,
) bool {
    if (std.mem.eql(u8, identity, "expasy:lysc")) return residue == 'K';
    if (std.mem.eql(u8, identity, "expasy:trypsin_p")) return residue == 'K' or residue == 'R';
    if (std.mem.eql(u8, identity, "expasy:trypsin")) {
        if ((residue == 'K' or residue == 'R') and next != null and next.? != 'P') return true;
        return previous != null and next != null and
            ((residue == 'K' and previous.? == 'W' and next.? == 'P') or
                (residue == 'R' and previous.? == 'M' and next.? == 'P'));
    }

    const cut_after = if (std.mem.eql(u8, identity, "openms:Trypsin") or
        std.mem.eql(u8, identity, "openms:Trypsin/P"))
        "KRX"
    else if (std.mem.eql(u8, identity, "openms:Lys-C") or
        std.mem.eql(u8, identity, "openms:Lys-C/P"))
        "KX"
    else
        return false;
    const restrict_next = if (std.mem.endsWith(u8, identity, "/P")) "" else "P";
    return std.mem.indexOfScalar(u8, cut_after, residue) != null and
        next != null and std.mem.indexOfScalar(u8, restrict_next, next.?) == null;
}

fn expectSitePrefixes(resolved: rules.Profile, sequence: []const u8) !void {
    var optimized: [128]usize = undefined;
    var expected: [128]usize = undefined;
    for (0..sequence.len + 1) |length| {
        errdefer std.debug.print("profile={s}, length={d}, sequence={s}\n", .{
            resolved.identity, length, sequence[0..length],
        });
        const optimized_count = cleavage.findSites(resolved, sequence[0..length], &optimized);
        const expected_count = scalarSites(resolved, sequence[0..length], &expected);
        try std.testing.expectEqualSlices(usize, expected[0..expected_count], optimized[0..optimized_count]);
    }
}

fn scalarWindows(
    sites: []const usize,
    sequence_len: usize,
    missed: usize,
    min_len: usize,
    max_len: usize,
    out: []cleavage.Window,
) usize {
    if (sequence_len == 0 or min_len == 0 or min_len > max_len) return 0;

    var count: usize = 0;
    for (0..sequence_len) |start| {
        if (start != 0 and std.mem.indexOfScalar(usize, sites, start) == null) continue;
        for (start + 1..sequence_len + 1) |end| {
            if (end != sequence_len and std.mem.indexOfScalar(usize, sites, end) == null) continue;
            var internal: usize = 0;
            for (sites) |site| {
                if (site > start and site < end) internal += 1;
            }
            if (internal > missed or end - start < min_len or end - start > max_len) continue;
            out[count] = .{ .start = start, .end = end, .missed = internal };
            count += 1;
        }
    }
    return count;
}

test "[integration] - [digest]: emits ordered coordinates and borrowed peptides" {
    var reader = std.Io.Reader.fixed(">protein description\nAAKRR\n");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
    defer fasta_reader.deinit();

    var output_buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, .{
        .input = "fixture",
        .profile = try rules.resolve("expasy:trypsin_p"),
        .missed = 1,
        .min_len = 1,
        .max_len = 5,
        .format = .tsv,
    }, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 1, .residues = 5, .sites = 2, .peptides = 5 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\tprotein\t0\t3\t0\tAAK\n" ++
            "0\tprotein\t0\t4\t1\tAAKR\n" ++
            "0\tprotein\t3\t4\t0\tR\n" ++
            "0\tprotein\t3\t5\t1\tRR\n" ++
            "0\tprotein\t4\t5\t0\tR\n",
        writer.buffered(),
    );
}

test "[integration] - [digest]: count mode matches occurrence totals without row output" {
    var reader = std.Io.Reader.fixed(">protein\nAAKRR\n>empty\n");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
    defer fasta_reader.deinit();

    var output_buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, .{
        .input = "fixture",
        .profile = try rules.resolve("expasy:trypsin_p"),
        .missed = 1,
        .min_len = 2,
        .max_len = 4,
        .format = .count,
    }, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 2, .residues = 5, .sites = 2, .peptides = 3 }, stats);
    try std.testing.expectEqualStrings(
        "records=2\tresidues=5\tsites=2\tpeptides=3\n",
        writer.buffered(),
    );
}

test "[property] - [windows]: every short site layout matches independent spans" {
    var sites: [8]usize = undefined;
    var expected: [36]cleavage.Window = undefined;
    for (0..9) |length| {
        const layouts = @as(usize, 1) << @intCast(length -| 1);
        for (0..layouts) |layout| {
            var site_count: usize = 0;
            for (1..@max(length, 1)) |site| {
                if (layout & (@as(usize, 1) << @intCast(site - 1)) != 0) {
                    sites[site_count] = site;
                    site_count += 1;
                }
            }
            const internal_sites = sites[0..site_count];
            for ([_]usize{ 0, 1, 2, 8, std.math.maxInt(usize) }) |missed| {
                for (1..10) |min_len| {
                    for (min_len..10) |max_len| {
                        const count = scalarWindows(internal_sites, length, missed, min_len, max_len, &expected);
                        var cursor = try cleavage.WindowCursor.init(internal_sites, length, missed, min_len, max_len);
                        for (expected[0..count]) |window| {
                            try std.testing.expectEqual(window, cursor.next() orelse return error.MissingWindow);
                        }
                        try std.testing.expect(cursor.next() == null);
                        try std.testing.expect(cursor.next() == null);
                        try std.testing.expectEqual(count, try cleavage.countAcceptedWindows(
                            internal_sites,
                            length,
                            missed,
                            min_len,
                            max_len,
                        ));
                    }
                }
            }
        }
    }
}

test "[unit] - [windows]: emits the expected window order with length filtering" {
    const sites = [_]usize{ 3, 6, 9 };
    var cursor = try cleavage.WindowCursor.init(&sites, 12, 2, 3, 9);
    const expected = [_]cleavage.Window{
        .{ .start = 0, .end = 3, .missed = 0 },
        .{ .start = 0, .end = 6, .missed = 1 },
        .{ .start = 0, .end = 9, .missed = 2 },
        .{ .start = 3, .end = 6, .missed = 0 },
        .{ .start = 3, .end = 9, .missed = 1 },
        .{ .start = 3, .end = 12, .missed = 2 },
        .{ .start = 6, .end = 9, .missed = 0 },
        .{ .start = 6, .end = 12, .missed = 1 },
        .{ .start = 9, .end = 12, .missed = 0 },
    };
    for (expected) |window| {
        try std.testing.expectEqual(window, cursor.next() orelse return error.MissingWindow);
    }
    try std.testing.expect(cursor.next() == null);
    try std.testing.expectEqual(expected.len, try cleavage.countAcceptedWindows(&sites, 12, 2, 3, 9));
}

test "[failure] - [windows]: rejects zero and inverted length filters" {
    const cases = [_]struct { min: usize, max: usize }{
        .{ .min = 0, .max = 1 },
        .{ .min = 2, .max = 1 },
    };
    for (cases) |case| {
        try std.testing.expectError(error.InvalidLength, cleavage.WindowCursor.init(&.{}, 1, 0, case.min, case.max));
        try std.testing.expectError(error.InvalidLength, cleavage.countAcceptedWindows(&.{}, 1, 0, case.min, case.max));
    }
}

test "[integration] - [digest]: preserves duplicate records and normalizes sequence lines" {
    var reader = std.Io.Reader.fixed(VALID_FIXTURE);
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
    defer fasta_reader.deinit();

    var output_buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, .{
        .input = "fixture",
        .profile = try rules.resolve("expasy:lysc"),
        .format = .tsv,
    }, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 4, .residues = 19, .sites = 4, .peptides = 7 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\talpha\t0\t2\t0\tMK\n" ++
            "0\talpha\t2\t4\t0\tWK\n" ++
            "0\talpha\t4\t9\t0\tRPAAK\n" ++
            "2\tlowercase\t0\t3\t0\tAAK\n" ++
            "2\tlowercase\t3\t5\t0\tRP\n" ++
            "3\tlowercase\t0\t3\t0\tAAK\n" ++
            "3\tlowercase\t3\t5\t0\tRP\n",
        writer.buffered(),
    );
}

test "[integration] - [digest]: propagates failures in headers, rows, and count output" {
    const cases = [_]struct { format: digest.Format, capacity: usize }{
        .{ .format = .tsv, .capacity = 32 },
        .{ .format = .tsv, .capacity = 80 },
        .{ .format = .count, .capacity = 8 },
    };
    for (cases) |case| {
        var reader = std.Io.Reader.fixed(">protein\nAAKRR\n");
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
        defer fasta_reader.deinit();

        var output_buffer: [80]u8 = undefined;
        var writer = std.Io.Writer.fixed(output_buffer[0..case.capacity]);
        try std.testing.expectError(error.WriteFailed, digest.runReader(std.testing.allocator, &fasta_reader, .{
            .input = "fixture",
            .profile = try rules.resolve("expasy:trypsin_p"),
            .format = case.format,
        }, &writer));
        const expected = if (case.format == .count)
            "records=1\tresidues=5\tsites=2\tpeptides=3\n"
        else
            "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
                "0\tprotein\t0\t3\t0\tAAK\n" ++
                "0\tprotein\t3\t4\t0\tR\n" ++
                "0\tprotein\t4\t5\t0\tR\n";
        try std.testing.expectEqualStrings(expected[0..case.capacity], writer.buffered());
    }
}

fn runDigestWithAllocator(allocator: std.mem.Allocator, format: digest.Format) !void {
    var reader = std.Io.Reader.fixed(">protein description\nAAKRR\n>second\n" ++ "KR" ** 128 ++ "\n");
    var fasta_reader = fasta.Reader.init(allocator, &reader, "fixture");
    defer fasta_reader.deinit();

    var output_buffer: [32768]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    _ = try digest.runReader(allocator, &fasta_reader, .{
        .input = "fixture",
        .profile = try rules.resolve("expasy:trypsin_p"),
        .missed = 1,
        .min_len = 1,
        .max_len = 8,
        .format = format,
    }, &writer);
}

test "[integration] - [digest]: releases reader and growing scratch on allocation failure" {
    for ([_]digest.Format{ .count, .tsv }) |format| {
        try std.testing.checkAllAllocationFailures(
            std.testing.allocator,
            runDigestWithAllocator,
            .{format},
        );
    }
}

fn readPathWithAllocator(allocator: std.mem.Allocator, path: []const u8) !void {
    var reader = try fasta.Reader.open(allocator, std.testing.io, path);
    defer reader.deinit();
    const record = (try reader.next()).?;
    try std.testing.expectEqualStrings("AAK", record.sequence);
    try std.testing.expect((try reader.next()) == null);
}

test "[integration] - [protein reader]: releases owned file buffers on allocation failure" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">id\naak\n" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(path);

    try std.testing.checkAllAllocationFailures(std.testing.allocator, readPathWithAllocator, .{path});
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
                var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader.interface, "fixture");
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
                var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader.interface, "fixture");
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
                for (records, 0..) |expected, ordinal| {
                    const record = (try fasta_reader.next()) orelse return error.MissingRecord;
                    try std.testing.expectEqualStrings("fixture", record.source_id);
                    try std.testing.expectEqual(ordinal, record.ordinal);
                    try std.testing.expectEqualStrings(expected.identifier, record.identifier);
                    try std.testing.expectEqualStrings(expected.description, record.description);
                    try std.testing.expectEqualStrings(expected.sequence, record.sequence);
                }
                try std.testing.expect((try fasta_reader.next()) == null);
                try std.testing.expect((try fasta_reader.next()) == null);
            }
        }
    }
}

test "[integration] - [digest]: propagates a read failure after a complete record" {
    for ([_]digest.Format{ .count, .tsv }) |format| {
        var reader_buffer = ">first\nAK\n>second\nRR".*;
        var reader = std.Io.Reader.failing;
        reader.buffer = &reader_buffer;
        reader.end = reader_buffer.len;
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
        defer fasta_reader.deinit();

        var output_buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&output_buffer);
        try std.testing.expectError(error.ReadFailed, digest.runReader(std.testing.allocator, &fasta_reader, .{
            .input = "fixture",
            .profile = try rules.resolve("expasy:trypsin_p"),
            .format = format,
        }, &writer));
        const expected = if (format == .count) "" else "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tfirst\t0\t2\t0\tAK\n";
        try std.testing.expectEqualStrings(expected, writer.buffered());
    }
}

test "[integration] - [digest]: rejects malformed later records without a success count" {
    const cases = [_]struct { tail: []const u8, err: anyerror }{
        .{ .tail = ">\r\nKKKK\r\n", .err = error.EmptyIdentifier },
        .{ .tail = "> \t\r\nKKKK", .err = error.EmptyIdentifier },
        .{ .tail = ">bad\x00id\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\x7fid\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\nAC*\n", .err = error.InvalidSequenceByte },
        .{ .tail = ">bad\nAC D\n", .err = error.InvalidSequenceByte },
        .{ .tail = ">bad\nAC1\n", .err = error.InvalidSequenceByte },
    };
    for (cases) |case| {
        for ([_]digest.Format{ .count, .tsv }) |format| {
            var input: [128]u8 = undefined;
            const bytes = try std.fmt.bufPrint(&input, ">first\nAK\n>empty\n{s}", .{case.tail});
            var reader = std.Io.Reader.fixed(bytes);
            var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
            defer fasta_reader.deinit();

            var output_buffer: [128]u8 = undefined;
            var writer = std.Io.Writer.fixed(&output_buffer);
            try std.testing.expectError(case.err, digest.runReader(std.testing.allocator, &fasta_reader, .{
                .input = "fixture",
                .profile = try rules.resolve("expasy:trypsin_p"),
                .format = format,
            }, &writer));
            const expected = if (format == .count) "" else "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tfirst\t0\t2\t0\tAK\n";
            try std.testing.expectEqualStrings(expected, writer.buffered());
        }
    }
}

test "[integration] - [digest]: empty or filtered records emit no TSV header" {
    const cases = [_]struct { input: []const u8, records: usize, residues: usize }{
        .{ .input = "", .records = 0, .residues = 0 },
        .{ .input = " \t\r\n>empty\n", .records = 1, .residues = 0 },
        .{ .input = ">one\nak\r\n>empty", .records = 2, .residues = 2 },
    };
    for (cases) |case| {
        for ([_]digest.Format{ .count, .tsv }) |format| {
            var reader = std.Io.Reader.fixed(case.input);
            var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
            defer fasta_reader.deinit();
            var output_buffer: [128]u8 = undefined;
            var writer = std.Io.Writer.fixed(&output_buffer);
            const counts = try digest.runReader(std.testing.allocator, &fasta_reader, .{
                .input = "fixture",
                .profile = try rules.resolve("expasy:trypsin_p"),
                .min_len = 3,
                .format = format,
            }, &writer);
            try std.testing.expectEqual(digest.Counts{ .records = case.records, .residues = case.residues }, counts);
            var expected_buffer: [128]u8 = undefined;
            const expected = if (format == .tsv) "" else try std.fmt.bufPrint(
                &expected_buffer,
                "records={d}\tresidues={d}\tsites=0\tpeptides=0\n",
                .{ case.records, case.residues },
            );
            try std.testing.expectEqualStrings(expected, writer.buffered());
        }
    }
}

test "[integration] - [digest profiles]: preserves proline, ambiguity, and terminal differences" {
    const cases = [_]struct { name: []const u8, sequence: []const u8, sites: []const usize }{
        .{ .name = "openms:Trypsin", .sequence = "AAKPAKRXPAA", .sites = &.{ 6, 7 } },
        .{ .name = "openms:Trypsin/P", .sequence = "AAKPAKRXPAA", .sites = &.{ 3, 6, 7, 8 } },
        .{ .name = "openms:Lys-C", .sequence = "AAKPAKRXPAA", .sites = &.{6} },
        .{ .name = "openms:Lys-C/P", .sequence = "AAKPAKRXPAA", .sites = &.{ 3, 6, 8 } },
        .{ .name = "expasy:trypsin", .sequence = "WKPA", .sites = &.{2} },
        .{ .name = "expasy:trypsin", .sequence = "MRPA", .sites = &.{2} },
        .{ .name = "openms:Trypsin", .sequence = "WKPA", .sites = &.{} },
        .{ .name = "openms:Trypsin", .sequence = "MRPA", .sites = &.{} },
        .{ .name = "expasy:trypsin_p", .sequence = "AAAK", .sites = &.{} },
    };
    for (cases) |case| {
        var sites: [32]usize = undefined;
        const count = cleavage.findSites(try rules.resolve(case.name), case.sequence, &sites);
        try std.testing.expectEqualSlices(usize, case.sites, sites[0..count]);
    }
}

test "[property] - [digest profiles]: sites match a scalar oracle across dense cuts and boundaries" {
    const profile_names = [_][]const u8{
        "expasy:trypsin",
        "expasy:trypsin_p",
        "expasy:lysc",
        "openms:Trypsin",
        "openms:Trypsin/P",
        "openms:Lys-C",
        "openms:Lys-C/P",
    };
    const sequences = [_][]const u8{
        "WAKRPAKXRMKRPWKRPAK" ** 4,
        "A" ** 96,
        "K" ** 96,
        "R" ** 96,
        "KR" ** 48,
        "X" ** 96,
    };

    for (profile_names) |name| {
        const resolved = try rules.resolve(name);
        for (sequences) |sequence| try expectSitePrefixes(resolved, sequence);

        for ([_]usize{ 30, 31, 32, 62, 63, 64 }) |cut_index| {
            for ([_][]const u8{ "AKA", "ARA", "AXA", "AKP", "ARP", "AXP", "WKP", "MRP" }) |context| {
                var sequence: [96]u8 = @splat('A');
                @memcpy(sequence[cut_index - 1 ..][0..context.len], context);
                try expectSitePrefixes(resolved, &sequence);
            }
        }
    }
}

test "[integration] - [digest profiles]: preserves private profile differences end to end" {
    const cases = [_]struct {
        name: []const u8,
        sites: usize,
        peptides: usize,
    }{
        .{ .name = "expasy:trypsin", .sites = 4, .peptides = 7 },
        .{ .name = "expasy:trypsin_p", .sites = 5, .peptides = 8 },
        .{ .name = "expasy:lysc", .sites = 3, .peptides = 6 },
        .{ .name = "openms:Trypsin", .sites = 3, .peptides = 6 },
        .{ .name = "openms:Trypsin/P", .sites = 7, .peptides = 10 },
        .{ .name = "openms:Lys-C", .sites = 2, .peptides = 5 },
        .{ .name = "openms:Lys-C/P", .sites = 5, .peptides = 8 },
    };

    for (cases) |case| {
        var reader = std.Io.Reader.fixed(PROFILE_FIXTURE);
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, "fixture");
        defer fasta_reader.deinit();

        var output_buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&output_buffer);
        const stats = try digest.runReader(std.testing.allocator, &fasta_reader, .{
            .input = "fixture",
            .profile = try rules.resolve(case.name),
            .format = .count,
        }, &writer);

        try std.testing.expectEqual(
            digest.Counts{ .records = 3, .residues = 23, .sites = case.sites, .peptides = case.peptides },
            stats,
        );
    }
}
