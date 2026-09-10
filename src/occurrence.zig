//! Protein coordinates used by peptide output.

const std = @import("std");

const fasta = @import("fasta");

/// A zero-based half-open interval into a normalized protein sequence.
pub const Span = struct {
    start: usize,
    end: usize,

    /// Checks the interval against `sequence` and returns the selected bytes.
    pub fn slice(self: Span, sequence: []const u8) error{InvalidSpan}![]const u8 {
        if (self.start > self.end or self.end > sequence.len) return error.InvalidSpan;
        return sequence[self.start..self.end];
    }
};

/// A protein record paired with a borrowed coordinate span.
pub const RecordSpan = struct {
    record: fasta.ProteinRecord,
    span: Span,
};

// --- Tests ---

test "[edge] - [span]: accepts an empty half-open interval at sequence end" {
    const span = Span{ .start = 3, .end = 3 };
    const bytes = try span.slice("ABC");
    try std.testing.expectEqualStrings("", bytes);
}

test "[failure] - [span]: rejects reversed and out-of-range intervals" {
    try std.testing.expectError(
        error.InvalidSpan,
        (Span{ .start = 2, .end = 1 }).slice("ABC"),
    );
    try std.testing.expectError(
        error.InvalidSpan,
        (Span{ .start = 1, .end = 4 }).slice("ABC"),
    );
}
