//! Canonical semantic digestion rules and their source evidence.

const std = @import("std");

/// Fixed-width membership set for residue bytes.
pub const ByteSet = struct {
    words: [4]u64 = .{ 0, 0, 0, 0 },

    /// Builds a membership set from byte values.
    pub fn init(bytes: []const u8) ByteSet {
        var result: ByteSet = .{};
        for (bytes) |byte| {
            result.words[byte >> 6] |= @as(u64, 1) << @intCast(byte & 63);
        }
        return result;
    }

    /// Reports whether `byte` belongs to the set.
    pub inline fn contains(self: *const ByteSet, byte: u8) bool {
        return self.words[byte >> 6] & (@as(u64, 1) << @intCast(byte & 63)) != 0;
    }

    /// Reports whether both sets contain the same bytes.
    pub inline fn eql(self: ByteSet, other: ByteSet) bool {
        return self.words[0] == other.words[0] and
            self.words[1] == other.words[1] and
            self.words[2] == other.words[2] and
            self.words[3] == other.words[3];
    }

    /// Reports whether no byte is present in the set.
    pub inline fn isEmpty(self: ByteSet) bool {
        return self.words[0] == 0 and self.words[1] == 0 and
            self.words[2] == 0 and self.words[3] == 0;
    }

    /// Returns this set with every byte in `excluded` removed.
    pub fn without(self: ByteSet, excluded: ByteSet) ByteSet {
        return .{ .words = .{
            self.words[0] & ~excluded.words[0],
            self.words[1] & ~excluded.words[1],
            self.words[2] & ~excluded.words[2],
            self.words[3] & ~excluded.words[3],
        } };
    }
};

/// The side of a residue on which a cleavage bond occurs.
pub const Direction = enum {
    after,
    before,
};

/// Execution shape selected for a rule.
pub const RuleShape = enum {
    residue_set,
    fixed_context,
    no_cleavage,
};

/// Fast kernels available for recognized residue-set shapes.
pub const ResidueKernel = enum {
    generic,
    after_single,
    after_pair,
};

/// A residue-set rule before execution-kernel selection.
pub const ResidueSpec = struct {
    direction: Direction,
    cut: ByteSet,
    restrict: ByteSet = .{},
};

/// A residue-set rule with its selected execution kernel.
pub const ResidueRule = struct {
    direction: Direction,
    cut: ByteSet,
    restrict: ByteSet = .{},
    kernel: ResidueKernel = .generic,
};

/// Boundary anchor applied to a fixed-width context pattern.
pub const PatternAnchor = enum {
    none,
    start,
};

/// A fixed-width predicate around a candidate cleavage bond.
pub const Pattern = struct {
    /// Membership sets nearest-to-farthest on the left side of the bond.
    before: []const ByteSet = &.{},
    /// Membership sets nearest-to-farthest on the right side of the bond.
    after: []const ByteSet = &.{},
    /// Requires the left context to begin at the sequence start.
    anchor: PatternAnchor = .none,
};

/// One accepted context alternative and its local exclusions.
pub const ContextAlternative = struct {
    match: Pattern,
    reject: []const Pattern = &.{},
};

/// A bounded context rule before execution-kernel selection.
pub const ContextSpec = struct {
    alternatives: []const ContextAlternative,
    reject: []const Pattern = &.{},
};

/// Shape-based kernels available for fixed-context rules.
pub const ContextKernel = enum {
    generic,
    single_and_pair_alternatives,
};

/// A fixed-width context rule with its selected execution data.
pub const ContextRule = struct {
    alternatives: []const ContextAlternative,
    reject: []const Pattern = &.{},
    kernel: ContextKernel = .generic,
};

/// A semantic rule independent of source identity and execution strategy.
pub const SemanticRule = union(enum) {
    residue: ResidueSpec,
    context: ContextSpec,
    no_cleavage,

    /// Returns the semantic shape selected for this rule.
    pub fn shape(self: SemanticRule) RuleShape {
        return switch (self) {
            .residue => .residue_set,
            .context => .fixed_context,
            .no_cleavage => .no_cleavage,
        };
    }
};

/// A compiled execution rule independent of profile identity and provenance.
pub const CompiledRule = union(enum) {
    residue: ResidueRule,
    context: ContextRule,
    no_cleavage,

    /// Returns the execution shape selected for this rule.
    pub fn shape(self: CompiledRule) RuleShape {
        return switch (self) {
            .residue => .residue_set,
            .context => .fixed_context,
            .no_cleavage => .no_cleavage,
        };
    }
};

/// The state of a canonical rule definition in the root registry.
pub const ProfileStatus = enum {
    supported,
    deferred,
};

/// Identifies why a source or peer record is attached to a rule.
pub const EvidenceClass = enum {
    primary_semantic,
    implementation_exact,
    project_owned,
    peer_comparator,
};

/// Describes how the evidence relates to the canonical semantic rule.
pub const EvidenceRelation = enum {
    exact,
    equivalent,
    variant,
};

/// A source or peer mapping attached to one canonical semantic rule.
pub const Evidence = struct {
    class: EvidenceClass,
    relation: EvidenceRelation,
    source: []const u8,
    selector: []const u8,
    revision: []const u8,
    expression: []const u8,
    note: []const u8 = "",
};

/// One catalogued source rule; different definitions may produce the same internal sites.
pub const RuleDefinition = struct {
    canonical_id: []const u8,
    display_name: []const u8,
    status: ProfileStatus,
    summary: []const u8,
    semantic: ?SemanticRule,
    evidence: []const Evidence,
};

/// A resolved rule view. Catalog profiles borrow static storage; custom profiles
/// borrow their owning `OwnedRule` and remain valid only while that owner lives.
pub const Profile = struct {
    canonical_id: []const u8,
    definition: *const RuleDefinition,
    rule: CompiledRule,
};

/// Owns one parsed custom rule file and its compiled execution rule.
pub const OwnedRule = struct {
    arena: std.heap.ArenaAllocator,
    label: []const u8,
    semantic: SemanticRule,
    rule: CompiledRule,

    /// Returns a borrowed profile valid until `deinit` is called.
    pub fn profile(self: *const OwnedRule) Profile {
        return .{
            .canonical_id = self.label,
            .definition = &CUSTOM_DEFINITION,
            .rule = self.rule,
        };
    }

    /// Releases the parsed rule and all compiled rule storage.
    pub fn deinit(self: *OwnedRule) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

pub const ResolveError = error{
    UnknownProfile,
    ProfileDeferred,
    EmptyCustomRule,
    ConflictingRuleDirections,
    InvalidRuleResidue,
    RuleTooLong,
    InvalidRuleFile,
};

// --- Built-in rule definitions ---

const CUSTOM_DEFINITION = RuleDefinition{
    .canonical_id = "custom",
    .display_name = "Custom bounded rule",
    .status = .supported,
    .summary = "user-supplied bounded rule",
    .semantic = null,
    .evidence = &.{.{
        .class = .project_owned,
        .relation = .exact,
        .source = "project",
        .selector = "custom",
        .revision = "private",
        .expression = "bounded residue sets, fixed contexts, or no cleavage",
        .note = "executable custom input; no comparator is implied",
    }},
};

const ALL_RESIDUES = ByteSet.init("ABCDEFGHIJKLMNOPQRSTUVWXYZ");
const NOT_P = ALL_RESIDUES.without(ByteSet.init("P"));
const NOT_R = ALL_RESIDUES.without(ByteSet.init("R"));
const NOT_HKR = ALL_RESIDUES.without(ByteSet.init("HKR"));
const NOT_DE = ALL_RESIDUES.without(ByteSet.init("DE"));
const NOT_E = ALL_RESIDUES.without(ByteSet.init("E"));
const NOT_MP = ALL_RESIDUES.without(ByteSet.init("MP"));
const NOT_PY = ALL_RESIDUES.without(ByteSet.init("PY"));
const NOT_DMPW = ALL_RESIDUES.without(ByteSet.init("DMPW"));
const NOT_PEDQKR = ALL_RESIDUES.without(ByteSet.init("PEDQKR"));

const TRYPSIN_BLOCK_P = [_]Pattern{
    .{
        .before = &.{ByteSet.init("KR")},
        .after = &.{ByteSet.init("P")},
    },
};

const TRYPSIN_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{ .before = &.{ByteSet.init("KR")} },
        .reject = TRYPSIN_BLOCK_P[0..],
    },
    .{
        .match = .{
            .before = &.{ ByteSet.init("K"), ByteSet.init("W") },
            .after = &.{ByteSet.init("P")},
        },
    },
    .{
        .match = .{
            .before = &.{ ByteSet.init("R"), ByteSet.init("M") },
            .after = &.{ByteSet.init("P")},
        },
    },
};

const TRYPSIN_EXCEPTIONS = [_]Pattern{
    .{
        .before = &.{ ByteSet.init("K"), ByteSet.init("CD") },
        .after = &.{ByteSet.init("D")},
    },
    .{
        .before = &.{ ByteSet.init("K"), ByteSet.init("C") },
        .after = &.{ByteSet.init("HY")},
    },
    .{
        .before = &.{ ByteSet.init("R"), ByteSet.init("C") },
        .after = &.{ByteSet.init("K")},
    },
    .{
        .before = &.{ ByteSet.init("R"), ByteSet.init("R") },
        .after = &.{ByteSet.init("HR")},
    },
};

const FORMIC_ACID_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{
            .before = &.{ByteSet.init("DBX")},
            .after = &.{ByteSet.init("DBX")},
        },
    },
};

const PROLINE_ENDOPEPTIDASE_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{
            .before = &.{ ByteSet.init("PX"), ByteSet.init("HKRX") },
            .after = &.{NOT_P},
        },
    },
};

const TRYPSIN_SEMANTIC = SemanticRule{ .context = .{
    .alternatives = TRYPSIN_ALTERNATIVES[0..],
} };

const TRYPSIN_EXCEPTION_SEMANTIC = SemanticRule{ .context = .{
    .alternatives = TRYPSIN_ALTERNATIVES[0..],
    .reject = TRYPSIN_EXCEPTIONS[0..],
} };

const FORMIC_ACID_SEMANTIC = SemanticRule{ .context = .{
    .alternatives = FORMIC_ACID_ALTERNATIVES[0..],
} };

const PROLINE_ENDOPEPTIDASE_SEMANTIC = SemanticRule{ .context = .{
    .alternatives = PROLINE_ENDOPEPTIDASE_ALTERNATIVES[0..],
} };

/// A trypsin and Lys-C mix: Lys-C cuts after every K, trypsin after every R not followed by P.
const TRYPSIN_LYS_C_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{ .before = &.{ByteSet.init("K")} } },
        .{ .match = .{
            .before = &.{ByteSet.init("R")},
            .after = &.{NOT_P},
        } },
    },
    &.{},
);

const ARG_C_AFTER_R_SEMANTIC = residueSemantic(.after, "R", "");

const ASP_N_BEFORE_D_SEMANTIC = residueSemantic(.before, "D", "");

const CHYMOTRYPSIN_HIGH_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("FY")},
            .after = &.{NOT_P},
        } },
        .{ .match = .{
            .before = &.{ByteSet.init("W")},
            .after = &.{NOT_MP},
        } },
    },
    &.{},
);

const CHYMOTRYPSIN_LOW_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("FLY")},
            .after = &.{NOT_P},
        } },
        .{ .match = .{
            .before = &.{ByteSet.init("W")},
            .after = &.{NOT_MP},
        } },
        .{ .match = .{
            .before = &.{ByteSet.init("M")},
            .after = &.{NOT_PY},
        } },
        .{ .match = .{
            .before = &.{ByteSet.init("H")},
            .after = &.{NOT_DMPW},
        } },
    },
    &.{},
);

const CNBR_AFTER_M_SEMANTIC = residueSemantic(.after, "M", "");

const ENTEROKINASE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("K"), ByteSet.init("DE"), ByteSet.init("DE"), ByteSet.init("DE") },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const FACTOR_XA_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("R"), ByteSet.init("G"), ByteSet.init("DE"), ByteSet.init("AFGILTVM") },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const FORMIC_ACID_AFTER_D_SEMANTIC = residueSemantic(.after, "D", "");

const GLUTAMYL_AFTER_E_SEMANTIC = residueSemantic(.after, "E", "");

const GRANZYME_B_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("P"), ByteSet.init("E"), ByteSet.init("I") },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const HYDROXYLAMINE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("N")},
            .after = &.{ByteSet.init("G")},
        } },
    },
    &.{},
);

const LYSN_BEFORE_K_SEMANTIC = residueSemantic(.before, "K", "");

const TRYPSIN_SIMPLE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("KR")},
        } },
    },
    &.{},
);

const LYS_C_FOLLOWED_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("K")},
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const LYSARGINASE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ALL_RESIDUES},
            .after = &.{ByteSet.init("KR")},
        } },
    },
    &.{},
);

const NEUTROPHIL_ELASTASE_AFTER_AV_SEMANTIC = residueSemantic(.after, "AV", "");

const NTCB_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ALL_RESIDUES},
            .after = &.{ByteSet.init("C")},
        } },
    },
    &.{},
);

const IODOSOBENZOATE_FOLLOWED_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ByteSet.init("W")},
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const PEPSIN_PH2_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P, NOT_HKR },
            .after = &.{ ByteSet.init("FLWY"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ ByteSet.init("FLWY"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
    },
    &.{},
);

const PEPSIN_PH2_CLEAVER_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P, NOT_HKR },
            .after = &.{ ByteSet.init("FLWY"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P },
            .after = &.{ ByteSet.init("FLWY"), NOT_P },
            .anchor = .start,
        } },
        .{ .match = .{
            .before = &.{ ByteSet.init("FLWY"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
        .{ .match = .{
            .before = &.{ ByteSet.init("FLWY"), NOT_P },
            .after = &.{ ALL_RESIDUES, NOT_P },
            .anchor = .start,
        } },
    },
    &.{},
);

const PEPSIN_13_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P, NOT_HKR },
            .after = &.{ ByteSet.init("FL"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P },
            .after = &.{ ByteSet.init("FL"), NOT_P },
            .anchor = .start,
        } },
        .{ .match = .{
            .before = &.{ ByteSet.init("FL"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
        .{ .match = .{
            .before = &.{ ByteSet.init("FL"), NOT_P },
            .after = &.{ ALL_RESIDUES, NOT_P },
            .anchor = .start,
        } },
    },
    &.{},
);

const PROLINE_CLASSIC_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("P"), ByteSet.init("HKR") },
            .after = &.{NOT_P},
        } },
    },
    &.{},
);

const PROTEINASE_K_AFTER_AEFILTVWY_SEMANTIC = residueSemantic(.after, "AEFILTVWY", "");

const STAPHYLOCOCCAL_PEPTIDASE_I_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("E"), NOT_E },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const THERMOLYSIN_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{NOT_DE},
            .after = &.{ByteSet.init("AFILMV")},
        } },
    },
    &.{},
);

const TRYPSIN_LOW_SEMANTIC = residueSemantic(.after, "KR", "P");

const THROMBIN_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("R"), ByteSet.init("G") },
            .after = &.{ByteSet.init("G")},
        } },
        .{ .match = .{
            .before = &.{
                ByteSet.init("R"),
                ByteSet.init("P"),
                ByteSet.init("AFGILTVW"),
                ByteSet.init("AFGILTVM"),
            },
            .after = &.{ NOT_DE, NOT_DE },
        } },
    },
    &.{},
);

const CASPASE_1_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("HAT"), ALL_RESIDUES, ByteSet.init("FWYL") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_2_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("A"), ByteSet.init("V"), ByteSet.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_3_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("Q"), ByteSet.init("M"), ByteSet.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_4_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("V"), ByteSet.init("E"), ByteSet.init("L") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_5_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("H"), ByteSet.init("E"), ByteSet.init("LW") },
            .after = &.{},
        } },
    },
    &.{},
);

const CASPASE_6_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("HI"), ByteSet.init("E"), ByteSet.init("V") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_7_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("V"), ByteSet.init("E"), ByteSet.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_8_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("T"), ByteSet.init("E"), ByteSet.init("IL") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_9_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("H"), ByteSet.init("E"), ByteSet.init("L") },
            .after = &.{},
        } },
    },
    &.{},
);

const CASPASE_10_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ ByteSet.init("D"), ByteSet.init("A"), ByteSet.init("E"), ByteSet.init("I") },
            .after = &.{},
        } },
    },
    &.{},
);

const OPENMS_REVISION = "release/3.5.0@c49149d";

// --- Rule catalog ---

const RULE_CATALOG = [_]RuleDefinition{
    define(
        "trypsin",
        "Trypsin",
        "after KR; block P; allow WKP and MRP",
        TRYPSIN_SEMANTIC,
        &.{
            pyteomicsEvidence(
                "pyteomics:trypsin",
                "([KR](?=[^P]))|((?<=W)K(?=P))|((?<=M)R(?=P))",
                .equivalent,
                "root terminal policy is separate from Pyteomics wrapper behavior",
            ),
            sageEvidence(
                "sage:trypsin",
                "cut after KR; restrict next residue P",
                .variant,
                "Sage has no WKP or MRP positive branches",
            ),
        },
    ),
    define(
        "trypsin-with-exceptions",
        "Trypsin with exceptions",
        "after KR; block P; allow WKP and MRP; reject four exception patterns",
        TRYPSIN_EXCEPTION_SEMANTIC,
        &.{
            peptideCutterEvidence(
                "peptidecutter:trypsin",
                "trypsin table plus C/D-K-D, C-K-[H/Y], C-R-K, and R-R-[H/R] exceptions",
            ),
            cleaverEvidence(
                "cleaver:trypsin",
                "([KR](?=[^P]))|((?<=W)K(?=P))|((?<=M)R(?=P)); exceptions=((?<=[CD])K(?=D))|((?<=C)K(?=[HY]))|((?<=C)R(?=K))|((?<=R)R(?=[HR]))",
                "terminal matches are filtered by Cleaver's wrapper",
            ),
            cleaverEvidence(
                "cleaver:trypsin-high",
                "([KR](?=[^P]))|((?<=W)K(?=P))|((?<=M)R(?=P)); exceptions=((?<=[CD])K(?=D))|((?<=C)K(?=[HY]))|((?<=C)R(?=K))|((?<=R)R(?=[HR]))",
                "source row is an exact semantic alias",
            ),
        },
    ),
    define(
        "trypsin-no-proline",
        "Trypsin without proline restriction",
        "after KR; no next-residue restriction",
        residueSemantic(.after, "KR", ""),
        &.{
            projectEvidence("project:trypsin_p", "cut after KR"),
            makeEvidence(
                .implementation_exact,
                .equivalent,
                "Pyteomics psims_rules",
                "Trypsin/P",
                "5.0.1",
                "(?<=[KR])",
                "root terminal policy is explicit",
            ),
            sageEvidence(
                "sage:trypsin_p",
                "cut after KR; no suffix restriction",
                .equivalent,
                "Sage additionally deduplicates peptide strings per protein",
            ),
        },
    ),
    define(
        "trypsin-simple",
        "Trypsin simple",
        "after KR; same internal sites as trypsin-no-proline; Cleaver source expression",
        TRYPSIN_SIMPLE_SEMANTIC,
        &.{cleaverEvidence(
            "cleaver:trypsin-simple",
            "[KR]",
            "source rule is kept separate from Pyteomics Trypsin/P; Cleaver filters terminal matches in its wrapper",
        )},
    ),
    define(
        "trypsin-with-x",
        "Trypsin with X",
        "after KRX; block P",
        residueSemantic(.after, "KRX", "P"),
        &.{openmsEvidence("Trypsin", "(?<=[KRX])(?!P)", .exact, "")},
    ),
    define(
        "trypsin-with-x-no-proline",
        "Trypsin with X without proline restriction",
        "after KRX; no next-residue restriction",
        residueSemantic(.after, "KRX", ""),
        &.{openmsEvidence("Trypsin/P", "(?<=[KRX])", .exact, "")},
    ),
    define(
        "lys-c",
        "Lys-C",
        "after K; no next-residue restriction",
        residueSemantic(.after, "K", ""),
        &.{
            pyteomicsEvidence("pyteomics:lysc", "K", .equivalent, ""),
            sageEvidence(
                "sage:lysc_p",
                "cut after K; no suffix restriction",
                .equivalent,
                "Sage additionally deduplicates peptide strings per protein",
            ),
        },
    ),
    define(
        "lys-c-proline-blocked",
        "Lys-C, proline blocked",
        "after K; block P",
        residueSemantic(.after, "K", "P"),
        &.{
            makeEvidence(
                .implementation_exact,
                .equivalent,
                "Pyteomics psims_rules",
                "Lys-C",
                "5.0.1",
                "(?<=K)(?!P)",
                "root terminal policy is explicit",
            ),
            sageEvidence(
                "sage:lysc",
                "cut after K; restrict next residue P",
                .equivalent,
                "Sage additionally deduplicates peptide strings per protein",
            ),
        },
    ),
    define(
        "trypsin-lys-c",
        "Trypsin and Lys-C mix",
        "after K; after R unless P",
        TRYPSIN_LYS_C_SEMANTIC,
        &.{projectEvidence(
            "project:trypsin_lys_c",
            "(?<=K)|(?<=R)(?!P): Lys-C cuts every K, trypsin every R not followed by P",
        )},
    ),
    define(
        "lys-c-followed-by-residue",
        "Lys-C followed by residue",
        "after K; require a following A-Z residue; same internal sites as lys-c",
        LYS_C_FOLLOWED_SEMANTIC,
        &.{cleaverEvidence(
            "cleaver:lysc",
            "K(?=\\w)",
            "source next-residue guard is represented explicitly",
        )},
    ),
    define(
        "arg-c-after-r",
        "Arg-C after R",
        "after R; no next-residue restriction",
        ARG_C_AFTER_R_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:arg-c proteinase", "R(?=\\w)", "root internal boundary normalizes \\w to A-Z"),
            cleaverEvidence("cleaver:clostripain", "R(?=\\w)", "same normalized semantic rule"),
        },
    ),
    define(
        "asp-n-before-d",
        "Asp-N before D",
        "before D; no residue restriction",
        ASP_N_BEFORE_D_SEMANTIC,
        &.{cleaverEvidence("cleaver:asp-n endopeptidase", "\\w(?=D)", "root internal boundary is explicit")},
    ),
    define(
        "chymotrypsin-high",
        "Chymotrypsin high specificity",
        "after F or Y unless P; after W unless M or P",
        CHYMOTRYPSIN_HIGH_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:chymotrypsin-high", "([FY](?=[^P]))|(W(?=[^MP]))", "fixed-width context normalization"),
            pyteomicsEvidence("pyteomics:chymotrypsin high specificity", "([FY](?=[^P]))|(W(?=[^MP]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "chymotrypsin-low",
        "Chymotrypsin low specificity",
        "after FLY unless P; after W unless MP; after M unless PY; after H unless DMPW",
        CHYMOTRYPSIN_LOW_SEMANTIC,
        &.{cleaverEvidence("cleaver:chymotrypsin-low", "([FLY](?=[^P]))|(W(?=[^MP]))|(M(?=[^PY]))|(H(?=[^DMPW]))", "fixed-width context normalization")},
    ),
    define(
        "cnbr-after-m",
        "CNBr after M",
        "after M; no next-residue restriction",
        CNBR_AFTER_M_SEMANTIC,
        &.{cleaverEvidence("cleaver:cnbr", "M(?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "enterokinase",
        "Enterokinase",
        "after K with DE-DE-DE prefix; require a following residue",
        ENTEROKINASE_SEMANTIC,
        &.{cleaverEvidence("cleaver:enterokinase", "(?<=[DE][DE][DE])K(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "factor-xa",
        "Factor Xa",
        "after R with AFGILTVM-DE-G prefix; require a following residue",
        FACTOR_XA_SEMANTIC,
        &.{cleaverEvidence("cleaver:factor xa", "(?<=[AFGILTVM][DE]G)R(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "formic-acid-after-d",
        "Formic acid after D",
        "after D; no next-residue restriction",
        FORMIC_ACID_AFTER_D_SEMANTIC,
        &.{cleaverEvidence("cleaver:formic acid", "D(?=\\w)", "distinct from OpenMS Formic_acid adjacency rule")},
    ),
    define(
        "glutamyl-after-e",
        "Glutamyl endopeptidase after E",
        "after E; no next-residue restriction",
        GLUTAMYL_AFTER_E_SEMANTIC,
        &.{cleaverEvidence("cleaver:glutamyl endopeptidase", "E(?=\\w)", "distinct from OpenMS DBEZX pocket")},
    ),
    define(
        "granzyme-b",
        "Granzyme B",
        "after D with I-E-P prefix; require a following residue",
        GRANZYME_B_SEMANTIC,
        &.{cleaverEvidence("cleaver:granzyme-b", "(?<=IEP)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "hydroxylamine",
        "Hydroxylamine",
        "after N only when followed by G",
        HYDROXYLAMINE_SEMANTIC,
        &.{cleaverEvidence("cleaver:hydroxylamine", "N(?=G)", "fixed-width context normalization")},
    ),
    define(
        "lys-n-before-k",
        "Lys-N before K",
        "before K; no residue restriction",
        LYSN_BEFORE_K_SEMANTIC,
        &.{cleaverEvidence("cleaver:lysn", "\\w(?=K)", "root internal boundary is explicit")},
    ),
    define(
        "lysarginase",
        "Lysarginase",
        "after any residue when followed by K or R",
        LYSARGINASE_SEMANTIC,
        &.{cleaverEvidence("cleaver:lysarginase", "\\w(?=[KR])", "fixed-width context normalization")},
    ),
    define(
        "neutrophil-elastase-after-av",
        "Neutrophil elastase after AV",
        "after A or V; no next-residue restriction",
        NEUTROPHIL_ELASTASE_AFTER_AV_SEMANTIC,
        &.{cleaverEvidence("cleaver:neutrophil elastase", "[AV](?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "ntcb-before-c",
        "NTCB before C",
        "before C with any preceding residue",
        NTCB_SEMANTIC,
        &.{cleaverEvidence("cleaver:ntcb", "\\w(?=C)", "fixed-width context normalization")},
    ),
    define(
        "pepsin-ph2",
        "Pepsin pH 2",
        "pepsin pH 2 fixed-width context rule",
        PEPSIN_PH2_SEMANTIC,
        &.{
            pyteomicsEvidence("pyteomics:pepsin ph2.0", "((?<=[^HKR][^P])[^R](?=[FLWY][^P]))|((?<=[^HKR][^P])[FLWY](?=\\w[^P]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "pepsin-ph2-start-anchored",
        "Pepsin pH 2 start-anchored",
        "pepsin pH 2 with Cleaver start-of-sequence alternatives",
        PEPSIN_PH2_CLEAVER_SEMANTIC,
        &.{cleaverEvidence(
            "cleaver:pepsin",
            "((?<=([^HKR][^P])|(^[^P]))[^R](?=[FLWY][^P]))|((?<=([^HKR][^P])|(^[^P]))[FLWY](?=\\w[^P]))",
            "start-of-sequence alternatives are represented explicitly",
        )},
    ),
    define(
        "pepsin-1-3",
        "Pepsin pH 1.3",
        "pepsin pH 1.3 with Cleaver start-of-sequence alternatives",
        PEPSIN_13_SEMANTIC,
        &.{cleaverEvidence(
            "cleaver:pepsin1.3",
            "((?<=([^HKR][^P])|(^[^P]))[^R](?=[FL][^P]))|((?<=([^HKR][^P])|(^[^P]))[FL](?=\\w[^P]))",
            "start-of-sequence alternatives are represented explicitly",
        )},
    ),
    define(
        "proline-endopeptidase-classic",
        "Proline endopeptidase classic",
        "after P with HKR prefix; block P after the cut",
        PROLINE_CLASSIC_SEMANTIC,
        &.{cleaverEvidence("cleaver:proline endopeptidase", "(?<=[HKR])P(?=[^P])", "distinct from OpenMS PX/HKR rule")},
    ),
    define(
        "proteinase-k-after-aefiltvwy",
        "Proteinase K after AEFILTVWY",
        "after AEFILTVWY; no next-residue restriction",
        PROTEINASE_K_AFTER_AEFILTVWY_SEMANTIC,
        &.{cleaverEvidence("cleaver:proteinase k", "[AEFILTVWY](?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "staphylococcal-peptidase-after-non-e",
        "Staphylococcal peptidase I",
        "after E when preceded by a non-E residue",
        STAPHYLOCOCCAL_PEPTIDASE_I_SEMANTIC,
        &.{cleaverEvidence("cleaver:staphylococcal peptidase i", "(?<=[^E])E(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "thermolysin",
        "Thermolysin",
        "after a residue other than DE when followed by AFILMV",
        THERMOLYSIN_SEMANTIC,
        &.{cleaverEvidence("cleaver:thermolysin", "[^DE](?=[AFILMV])", "fixed-width context normalization")},
    ),
    define(
        "trypsin-low",
        "Trypsin low specificity",
        "after KR; block P",
        TRYPSIN_LOW_SEMANTIC,
        &.{cleaverEvidence("cleaver:trypsin-low", "[KR](?=[^P])", "distinct from classic trypsin positive exceptions")},
    ),
    define(
        "thrombin",
        "Thrombin",
        "after R in G-R-G or extended thrombin context",
        THROMBIN_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:thrombin", "((?<=G)R(?=G))|((?<=[AFGILTVM][AFGILTVW]P)R(?=[^DE][^DE]))", "fixed-width context normalization"),
            pyteomicsEvidence("pyteomics:thrombin", "((?<=G)R(?=G))|((?<=[AFGILTVM][AFGILTVWA]P)R(?=[^DE][^DE]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "caspase-1",
        "Caspase 1",
        "after D with FWYL-HAT context; block PEDQKR",
        CASPASE_1_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase1", "(?<=[FWYL]\\w[HAT])D(?=[^PEDQKR])", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "caspase-2",
        "Caspase 2",
        "after D with DVA context; block PEDQKR",
        CASPASE_2_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase2", "(?<=DVA)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-3",
        "Caspase 3",
        "after D with DMQ context; block PEDQKR",
        CASPASE_3_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase3", "(?<=DMQ)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-4",
        "Caspase 4",
        "after D with LEV context; block PEDQKR",
        CASPASE_4_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase4", "(?<=LEV)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-5",
        "Caspase 5",
        "after D with LEH or WEH context",
        CASPASE_5_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase5", "(?<=[LW]EH)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "caspase-6",
        "Caspase 6",
        "after D with VE[HI] context; block PEDQKR",
        CASPASE_6_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase6", "(?<=VE[HI])D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-7",
        "Caspase 7",
        "after D with DEV context; block PEDQKR",
        CASPASE_7_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase7", "(?<=DEV)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-8",
        "Caspase 8",
        "after D with [IL]ET context; block PEDQKR",
        CASPASE_8_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase8", "(?<=[IL]ET)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-9",
        "Caspase 9",
        "after D with LEH context",
        CASPASE_9_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase9", "(?<=LEH)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "caspase-10",
        "Caspase 10",
        "after D with IEA context",
        CASPASE_10_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase10", "(?<=IEA)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "lys-c-with-x",
        "Lys-C with X",
        "after KX; block P",
        residueSemantic(.after, "KX", "P"),
        &.{openmsEvidence("Lys-C", "(?<=[KX])(?!P)", .exact, "")},
    ),
    define(
        "lys-c-with-x-no-proline",
        "Lys-C with X without proline restriction",
        "after KX; no next-residue restriction",
        residueSemantic(.after, "KX", ""),
        &.{openmsEvidence("Lys-C/P", "(?<=[KX])", .exact, "")},
    ),
    define(
        "iodosobenzoate-with-x",
        "Iodosobenzoate with X",
        "after WX; no next-residue restriction",
        residueSemantic(.after, "WX", ""),
        &.{openmsEvidence("2-iodobenzoate", "(?<=[WX])", .exact, "")},
    ),
    define(
        "alpha-lytic-protease",
        "Alpha-lytic protease",
        "after TASVX; no next-residue restriction",
        residueSemantic(.after, "TASVX", ""),
        &.{openmsEvidence("Alpha-lytic protease", "(?<=[TASVX])", .exact, "")},
    ),
    define(
        "arg-c-with-x",
        "Arg-C with X",
        "after RX; block P",
        residueSemantic(.after, "RX", "P"),
        &.{openmsEvidence("Arg-C", "(?<=[RX])(?!P)", .exact, "")},
    ),
    define(
        "arg-c-with-x-no-proline",
        "Arg-C with X without proline restriction",
        "after RX; no next-residue restriction",
        residueSemantic(.after, "RX", ""),
        &.{
            openmsEvidence("Arg-C/P", "(?<=[RX])", .exact, ""),
            openmsEvidence(
                "Clostripain/P",
                "(?<=[RX])",
                .equivalent,
                "OpenMS aliases this semantic rule under two enzyme names",
            ),
        },
    ),
    define(
        "asp-n",
        "Asp-N",
        "before DBX; no residue restriction",
        residueSemantic(.before, "DBX", ""),
        &.{openmsEvidence("Asp-N", "(?=[DBX])", .exact, "")},
    ),
    define(
        "asp-n-without-b",
        "Asp-N without B",
        "before DX; no residue restriction",
        residueSemantic(.before, "DX", ""),
        &.{openmsEvidence("Asp-N/B", "(?=[DX])", .exact, "")},
    ),
    define(
        "asp-n-with-e-z-x",
        "Asp-N with E, Z, and X",
        "before DBEZX; no residue restriction",
        residueSemantic(.before, "DBEZX", ""),
        &.{openmsEvidence("Asp-N_ambic", "(?=[DBEZX])", .exact, "")},
    ),
    define(
        "cnbr-with-x",
        "CNBr with X",
        "after MX; no next-residue restriction",
        residueSemantic(.after, "MX", ""),
        &.{
            openmsEvidence("CNBr", "(?<=[MX])", .exact, ""),
            openmsEvidence(
                "cyanogen-bromide",
                "(?<=[MX])",
                .equivalent,
                "OpenMS stores two names for the same regex",
            ),
        },
    ),
    define(
        "chymotrypsin-with-x",
        "Chymotrypsin with X",
        "after FYWLJX; block P",
        residueSemantic(.after, "FYWLJX", "P"),
        &.{openmsEvidence("Chymotrypsin", "(?<=[FYWLJX])(?!P)", .exact, "")},
    ),
    define(
        "chymotrypsin-with-x-no-proline",
        "Chymotrypsin with X without proline restriction",
        "after FYWLJX; no next-residue restriction",
        residueSemantic(.after, "FYWLJX", ""),
        &.{openmsEvidence("Chymotrypsin/P", "(?<=[FYWLJX])", .exact, "")},
    ),
    define(
        "formic-acid",
        "Formic acid",
        "after DBX and before DBX",
        FORMIC_ACID_SEMANTIC,
        &.{openmsEvidence("Formic_acid", "(?<=[DBX])(?=[DBX])", .exact, "")},
    ),
    define(
        "acidic-cleavage-with-proline-block",
        "Acidic cleavage with proline block",
        "after DBEZX; block P",
        residueSemantic(.after, "DBEZX", "P"),
        &.{
            openmsEvidence("Glu-C+P", "(?<=[DBEZX])(?!P)", .exact, ""),
            openmsEvidence(
                "V8-DE",
                "(?<=[DBEZX])(?!P)",
                .equivalent,
                "OpenMS stores two names for the same regex",
            ),
        },
    ),
    define(
        "lys-n-with-x",
        "Lys-N with X",
        "before KX; no residue restriction",
        residueSemantic(.before, "KX", ""),
        &.{openmsEvidence("Lys-N", "(?=[KX])", .exact, "")},
    ),
    define(
        "pepsin-a-with-x",
        "Pepsin A with X",
        "after FLJX; no next-residue restriction",
        residueSemantic(.after, "FLJX", ""),
        &.{openmsEvidence("PepsinA", "(?<=[FLJX])", .exact, "")},
    ),
    define(
        "pepsin-a-with-x-proline-blocked",
        "Pepsin A with X and proline block",
        "after FLJX; block P",
        residueSemantic(.after, "FLJX", "P"),
        &.{openmsEvidence("PepsinA + P", "(?<=[FLJX])(?!P)", .exact, "")},
    ),
    define(
        "trypsin-chymotrypsin-with-x",
        "Trypsin and chymotrypsin with X",
        "after FYWLJKRX; block P",
        residueSemantic(.after, "FYWLJKRX", "P"),
        &.{openmsEvidence("TrypChymo", "(?<=[FYWLJKRX])(?!P)", .exact, "")},
    ),
    define(
        "v8-e-with-proline-block",
        "V8-E with proline block",
        "after EZX; block P",
        residueSemantic(.after, "EZX", "P"),
        &.{openmsEvidence("V8-E", "(?<=[EZX])(?!P)", .exact, "")},
    ),
    define(
        "elastase-trypsin-chymotrypsin",
        "Elastase, trypsin, and chymotrypsin",
        "after ALIVKRWFYX; block P",
        residueSemantic(.after, "ALIVKRWFYX", "P"),
        &.{openmsEvidence(
            "elastase-trypsin-chymotrypsin",
            "(?<=[ALIVKRWFYX])(?!P)",
            .exact,
            "",
        )},
    ),
    define(
        "glutamyl-with-x",
        "Glutamyl endopeptidase with X",
        "after DBEZX; no next-residue restriction",
        residueSemantic(.after, "DBEZX", ""),
        &.{openmsEvidence("glutamyl endopeptidase", "(?<=[DBEZX])", .exact, "")},
    ),
    define(
        "iodosobenzoate",
        "Iodosobenzoate",
        "after W; no next-residue restriction",
        residueSemantic(.after, "W", ""),
        &.{openmsEvidence("iodosobenzoate", "(?<=W)", .exact, "")},
    ),
    define(
        "iodosobenzoate-followed-by-residue",
        "Iodosobenzoate followed by residue",
        "after W; require a following A-Z residue; same internal sites as iodosobenzoate",
        IODOSOBENZOATE_FOLLOWED_SEMANTIC,
        &.{
            cleaverEvidence(
                "cleaver:bnps-skatole",
                "W(?=\\w)",
                "source next-residue guard is represented explicitly",
            ),
            cleaverEvidence(
                "cleaver:iodosobenzoic acid",
                "W(?=\\w)",
                "source row is an exact semantic alias",
            ),
        },
    ),
    define(
        "leukocyte-elastase-with-x",
        "Leukocyte elastase with X",
        "after ALIJVX; block P",
        residueSemantic(.after, "ALIJVX", "P"),
        &.{openmsEvidence("leukocyte elastase", "(?<=[ALIJVX])(?!P)", .exact, "")},
    ),
    define(
        "no-cleavage",
        "No cleavage",
        "no internal cleavage sites",
        .no_cleavage,
        &.{openmsEvidence("no cleavage", "()", .exact, "segmentation rule, not an enzyme")},
    ),
    define(
        "unspecific-cleavage",
        "Unspecific cleavage",
        "after every internal residue",
        residueSemantic(.after, "ABCDEFGHIJKLMNOPQRSTUVWXYZ", ""),
        &.{openmsEvidence(
            "unspecific cleavage",
            "(?<=[A-Z])",
            .exact,
            "cutting sites match the enzyme table; root honors --missed, while OpenMS unspecific digestion allows all internal positions to be skipped",
        )},
    ),
    define(
        "proline-endopeptidase",
        "Proline endopeptidase",
        "after PX with HKRX context; block P after the cut",
        PROLINE_ENDOPEPTIDASE_SEMANTIC,
        &.{openmsEvidence(
            "proline endopeptidase",
            "(?<=[HKRX][PX])(?!P)",
            .exact,
            "",
        )},
    ),
    define(
        "proline-endopeptidase-with-hkr",
        "Proline endopeptidase /HKR source rule",
        "after PX; no preceding HKR requirement or next-residue restriction",
        residueSemantic(.after, "PX", ""),
        &.{openmsEvidence("proline-endopeptidase/HKR", "(?<=[PX])", .exact, "HKR is part of the source name, not a preceding-residue condition")},
    ),
    define(
        "staphylococcal-protease-with-x",
        "Staphylococcal protease with X",
        "after EZX; no next-residue restriction",
        residueSemantic(.after, "EZX", ""),
        &.{openmsEvidence("staphylococcal protease/D", "(?<=[EZX])", .exact, "")},
    ),
};

// --- Rule construction and resolution ---

fn define(
    canonical_id: []const u8,
    display_name: []const u8,
    summary: []const u8,
    semantic: SemanticRule,
    evidence: []const Evidence,
) RuleDefinition {
    return .{
        .canonical_id = canonical_id,
        .display_name = display_name,
        .status = .supported,
        .summary = summary,
        .semantic = semantic,
        .evidence = evidence,
    };
}

fn makeEvidence(
    class: EvidenceClass,
    relation: EvidenceRelation,
    source: []const u8,
    selector: []const u8,
    revision: []const u8,
    expression: []const u8,
    note: []const u8,
) Evidence {
    return .{
        .class = class,
        .relation = relation,
        .source = source,
        .selector = selector,
        .revision = revision,
        .expression = expression,
        .note = note,
    };
}

fn pyteomicsEvidence(
    selector: []const u8,
    expression: []const u8,
    relation: EvidenceRelation,
    note: []const u8,
) Evidence {
    return makeEvidence(
        .implementation_exact,
        relation,
        "Pyteomics expasy_rules",
        selector,
        "5.0.1",
        expression,
        note,
    );
}

fn peptideCutterEvidence(selector: []const u8, expression: []const u8) Evidence {
    return makeEvidence(
        .primary_semantic,
        .equivalent,
        "ExPASy PeptideCutter",
        selector,
        "unversioned",
        expression,
        "terminal cuts are excluded by the internal-boundary policy",
    );
}

fn cleaverEvidence(
    selector: []const u8,
    expression: []const u8,
    note: []const u8,
) Evidence {
    return makeEvidence(
        .implementation_exact,
        .equivalent,
        "Bioconductor cleaver",
        selector,
        "1.50.0@cdc76db",
        expression,
        note,
    );
}

fn openmsEvidence(
    selector: []const u8,
    expression: []const u8,
    relation: EvidenceRelation,
    note: []const u8,
) Evidence {
    return makeEvidence(
        .implementation_exact,
        relation,
        "OpenMS Enzymes.xml",
        selector,
        OPENMS_REVISION,
        expression,
        note,
    );
}

fn projectEvidence(selector: []const u8, expression: []const u8) Evidence {
    return makeEvidence(
        .project_owned,
        .exact,
        "project",
        selector,
        "private",
        expression,
        "",
    );
}

fn sageEvidence(
    selector: []const u8,
    expression: []const u8,
    relation: EvidenceRelation,
    note: []const u8,
) Evidence {
    return makeEvidence(
        .peer_comparator,
        relation,
        "Sage adapter",
        selector,
        "v0.14.7@99407db6",
        expression,
        note,
    );
}

fn residueSemantic(direction: Direction, cut: []const u8, restrict: []const u8) SemanticRule {
    return .{ .residue = .{
        .direction = direction,
        .cut = ByteSet.init(cut),
        .restrict = ByteSet.init(restrict),
    } };
}

fn contextSemantic(
    comptime alternatives: []const ContextAlternative,
    comptime reject: []const Pattern,
) SemanticRule {
    return .{ .context = .{
        .alternatives = alternatives,
        .reject = reject,
    } };
}

fn compileRule(semantic: SemanticRule) CompiledRule {
    return switch (semantic) {
        .residue => |spec| .{ .residue = .{
            .direction = spec.direction,
            .cut = spec.cut,
            .restrict = spec.restrict,
            .kernel = selectResidueKernel(spec),
        } },
        .context => |spec| .{ .context = .{
            .alternatives = spec.alternatives,
            .reject = spec.reject,
            .kernel = selectContextKernel(spec),
        } },
        .no_cleavage => .no_cleavage,
    };
}

fn selectResidueKernel(spec: ResidueSpec) ResidueKernel {
    if (spec.direction != .after or !spec.restrict.isEmpty()) return .generic;
    if (spec.cut.eql(ByteSet.init("K"))) return .after_single;
    if (spec.cut.eql(ByteSet.init("KR"))) return .after_pair;
    return .generic;
}

fn selectContextKernel(spec: ContextSpec) ContextKernel {
    if (spec.alternatives.len != 3) return .generic;
    const first = spec.alternatives[0];
    if (first.match.before.len != 1 or first.match.after.len != 0 or
        first.match.anchor != .none) return .generic;
    for (spec.alternatives[1..]) |alternative| {
        if (alternative.match.before.len != 2 or alternative.match.after.len != 1) {
            return .generic;
        }
        if (alternative.match.anchor != .none) return .generic;
        if (alternative.reject.len != 0) return .generic;
    }
    return .single_and_pair_alternatives;
}

const catalog_ids = ids: {
    var ids: [RULE_CATALOG.len][]const u8 = undefined;
    for (RULE_CATALOG, 0..) |definition, index| ids[index] = definition.canonical_id;
    break :ids ids;
};

/// Every built-in profile's canonical name, in catalog order, deferred ones included.
pub fn catalogIds() []const []const u8 {
    return &catalog_ids;
}

/// Resolves one canonical rule name exactly as listed by the catalog.
pub fn resolve(name: []const u8) ResolveError!Profile {
    for (RULE_CATALOG[0..]) |*definition| {
        if (!std.mem.eql(u8, name, definition.canonical_id)) continue;
        if (definition.status == .deferred) return error.ProfileDeferred;
        const semantic = definition.semantic orelse return error.ProfileDeferred;
        return .{
            .canonical_id = definition.canonical_id,
            .definition = definition,
            .rule = compileRule(semantic),
        };
    }
    return error.UnknownProfile;
}

/// Compiles a bounded after- or before-residue rule once before digestion.
pub fn compileCustom(
    cut_after: []const u8,
    cut_before: []const u8,
    restrict: []const u8,
) ResolveError!Profile {
    if (cut_after.len > 0 and cut_before.len > 0) return error.ConflictingRuleDirections;
    if (cut_after.len == 0 and cut_before.len == 0) return error.EmptyCustomRule;
    try validateResidues(cut_after);
    try validateResidues(cut_before);
    try validateResidues(restrict);
    const direction: Direction = if (cut_after.len > 0) .after else .before;
    const cut = if (cut_after.len > 0) cut_after else cut_before;
    const semantic = residueSemantic(direction, cut, restrict);
    return .{
        .canonical_id = CUSTOM_DEFINITION.canonical_id,
        .definition = &CUSTOM_DEFINITION,
        .rule = compileRule(semantic),
    };
}

// --- Rule-file parsing ---

const RULE_FILE_SCHEMA = "zpx.rule.v1";
const RULE_FILE_ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const MAX_RULE_FILE_ALTERNATIVES: usize = 64;
const MAX_RULE_FILE_PATTERNS: usize = 128;
const MAX_RULE_FILE_WIDTH: usize = 8;

const RULE_FILE_POCKET_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
    "direction",
    "cut",
    "restrict",
};
const RULE_FILE_CONTEXT_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
    "accept",
    "reject",
};
const RULE_FILE_NO_CLEAVAGE_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
};

/// Rule-file failure details that do not borrow the JSON input.
/// Syntax positions are one-based; zero means unavailable. Field paths may be truncated.
/// Paths use dotted keys and zero-based array indices; unusual keys use JSON string brackets.
pub const RuleFileDiagnostic = struct {
    line: u64 = 0,
    column: u64 = 0,
    cause: ?anyerror = null,
    message: ?[]const u8 = null,
    field_bytes: [128]u8 = undefined,
    field_len: ?usize = null,
    field_truncated: bool = false,

    pub fn field(self: *const RuleFileDiagnostic) ?[]const u8 {
        return self.field_bytes[0 .. self.field_len orelse return null];
    }
};

/// Parses and compiles one bounded `zpx.rule.v1` JSON rule.
/// Resets `diagnostic` and fills it on invalid input when supplied.
pub fn compileRuleFile(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!OwnedRule {
    if (diagnostic) |detail| detail.* = .{};
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const rule_allocator = arena.allocator();

    var scanner = std.json.Scanner.initCompleteInput(rule_allocator, bytes);
    defer scanner.deinit();
    var position: std.json.Diagnostics = .{};
    if (diagnostic != null) scanner.enableDiagnostics(&position);
    const value = std.json.parseFromTokenSourceLeaky(
        std.json.Value,
        rule_allocator,
        &scanner,
        .{},
    ) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => {
            if (diagnostic) |detail| {
                detail.line = position.getLine();
                detail.column = position.getColumn();
                detail.cause = err;
            }
            return error.InvalidRuleFile;
        },
    };
    const document = try compileRuleDocument(rule_allocator, &value, diagnostic);
    return .{
        .arena = arena,
        .label = document.label,
        .semantic = document.semantic,
        .rule = compileRule(document.semantic),
    };
}

/// Compiles one `zpx.rule.v1` rule from an already parsed JSON value, such as a rule
/// embedded in another document. The result owns copies of everything it keeps; `value`
/// stays borrowed only for the call. Resets `diagnostic` and fills it on invalid input.
pub fn compileRuleValue(
    allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!OwnedRule {
    if (diagnostic) |detail| detail.* = .{};
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const rule_allocator = arena.allocator();
    const document = try compileRuleDocument(rule_allocator, value, diagnostic);
    const label = try rule_allocator.dupe(u8, document.label);
    return .{
        .arena = arena,
        .label = label,
        .semantic = document.semantic,
        .rule = compileRule(document.semantic),
    };
}

/// Prefixes the recorded field path with `key`, for a rule embedded under that key.
pub fn prependRuleKey(diagnostic: ?*RuleFileDiagnostic, key: []const u8) void {
    const detail = diagnostic orelse return;
    const previous = detail.*;
    const recorded = previous.field() orelse "";
    const suffix = if (std.mem.eql(u8, recorded, "$")) "" else recorded;
    const separator = if (suffix.len != 0 and suffix[0] != '[') "." else "";
    var writer = std.Io.Writer.fixed(&detail.field_bytes);
    writer.print("{s}{s}{s}", .{ key, separator, suffix }) catch {
        detail.field_truncated = true;
    };
    detail.field_len = writer.end;
}

const RuleDocument = struct {
    label: []const u8,
    semantic: SemanticRule,
};

// Validates one rule object. Context patterns are allocated with `rule_allocator`;
// the returned label borrows `value`.
fn compileRuleDocument(
    rule_allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!RuleDocument {
    const object = try ruleFileObject(value, "$", diagnostic);

    const schema = try ruleFileString(&object, "schema", true, diagnostic);
    if (!std.mem.eql(u8, schema, RULE_FILE_SCHEMA)) return invalidRuleField(diagnostic, "schema", "expected zpx.rule.v1");

    const label = try ruleFileString(&object, "name", true, diagnostic);
    validateRuleLabel(label) catch return invalidRuleField(diagnostic, "name", "expected 1 through 128 bytes without ASCII whitespace or control bytes");

    const alphabet = try ruleFileString(&object, "alphabet", true, diagnostic);
    if (!std.mem.eql(u8, alphabet, RULE_FILE_ALPHABET)) return invalidRuleField(diagnostic, "alphabet", "expected ABCDEFGHIJKLMNOPQRSTUVWXYZ");

    const boundary = try ruleFileString(&object, "boundary", true, diagnostic);
    if (!std.mem.eql(u8, boundary, "internal")) return invalidRuleField(diagnostic, "boundary", "expected internal");

    const kind = try ruleFileString(&object, "kind", true, diagnostic);
    try validateRuleFileKeysForKind(&object, kind, diagnostic);
    const semantic = if (std.mem.eql(u8, kind, "pockets"))
        try parsePocketRule(&object, diagnostic)
    else if (std.mem.eql(u8, kind, "context"))
        try parseContextRule(rule_allocator, &object, diagnostic)
    else if (std.mem.eql(u8, kind, "no_cleavage"))
        SemanticRule.no_cleavage
    else
        return invalidRuleField(diagnostic, "kind", "expected pockets, context, or no_cleavage");

    return .{ .label = label, .semantic = semantic };
}

fn invalidRuleField(diagnostic: ?*RuleFileDiagnostic, key: ?[]const u8, message: []const u8) error{InvalidRuleFile} {
    recordRuleField(diagnostic, key, message);
    return error.InvalidRuleFile;
}

/// Records `message` for field `key`, or for no field when `key` is null.
pub fn recordRuleField(diagnostic: ?*RuleFileDiagnostic, key: ?[]const u8, message: []const u8) void {
    if (diagnostic) |detail| {
        detail.message = message;
        detail.field_len = null;
        detail.field_truncated = false;
        if (key) |name| {
            var writer = std.Io.Writer.fixed(&detail.field_bytes);
            writeRuleField(&writer, name) catch {
                detail.field_truncated = true;
            };
            detail.field_len = writer.end;
        }
    }
}

fn writeRuleField(writer: *std.Io.Writer, key: []const u8) std.Io.Writer.Error!void {
    const plain = blk: {
        if (std.mem.eql(u8, key, "$")) break :blk true;
        if (key.len == 0 or !(std.ascii.isAlphabetic(key[0]) or key[0] == '_')) break :blk false;
        for (key[1..]) |byte| {
            if (!(std.ascii.isAlphanumeric(byte) or byte == '_')) break :blk false;
        }
        break :blk true;
    };
    if (plain) return writer.writeAll(key);
    try writer.writeByte('[');
    try std.json.Stringify.value(key, .{}, writer);
    try writer.writeByte(']');
}

fn prependRuleField(diagnostic: ?*RuleFileDiagnostic, key: []const u8, index: usize) void {
    const detail = diagnostic orelse return;
    const previous = detail.*;
    const suffix = previous.field() orelse "";
    const separator = if (suffix.len != 0 and suffix[0] != '[') "." else "";
    var writer = std.Io.Writer.fixed(&detail.field_bytes);
    writer.print("{s}[{d}]{s}{s}", .{ key, index, separator, suffix }) catch {
        detail.field_truncated = true;
    };
    detail.field_len = writer.end;
}

fn ruleFileObject(value: *const std.json.Value, key: ?[]const u8, diagnostic: ?*RuleFileDiagnostic) ResolveError!std.json.ObjectMap {
    return switch (value.*) {
        .object => |object| object,
        else => invalidRuleField(diagnostic, key, "expected an object"),
    };
}

fn ruleFileString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    required: bool,
    diagnostic: ?*RuleFileDiagnostic,
) ResolveError![]const u8 {
    const value = object.get(key) orelse {
        if (required) return invalidRuleField(diagnostic, key, "required field");
        return "";
    };
    return switch (value) {
        .string => |text| text,
        else => invalidRuleField(diagnostic, key, "expected a string"),
    };
}

fn ruleFileOptionalString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*RuleFileDiagnostic,
) ResolveError!?[]const u8 {
    const value = object.get(key) orelse return null;
    return switch (value) {
        .string => |text| text,
        else => invalidRuleField(diagnostic, key, "expected a string"),
    };
}

fn ruleFileArray(
    object: *const std.json.ObjectMap,
    key: []const u8,
    required: bool,
    diagnostic: ?*RuleFileDiagnostic,
) ResolveError![]const std.json.Value {
    const value = object.get(key) orelse {
        if (required) return invalidRuleField(diagnostic, key, "required field");
        return &.{};
    };
    return switch (value) {
        .array => |array| array.items,
        else => invalidRuleField(diagnostic, key, "expected an array"),
    };
}

fn validateRuleFileKeys(
    object: *const std.json.ObjectMap,
    allowed: []const []const u8,
    diagnostic: ?*RuleFileDiagnostic,
) ResolveError!void {
    var iterator = object.iterator();
    while (iterator.next()) |entry| {
        var known = false;
        for (allowed) |key| {
            if (std.mem.eql(u8, entry.key_ptr.*, key)) {
                known = true;
                break;
            }
        }
        if (!known) return invalidRuleField(diagnostic, entry.key_ptr.*, "unknown field");
    }
}

fn validateRuleFileKeysForKind(
    object: *const std.json.ObjectMap,
    kind: []const u8,
    diagnostic: ?*RuleFileDiagnostic,
) ResolveError!void {
    const allowed: []const []const u8 = if (std.mem.eql(u8, kind, "pockets"))
        RULE_FILE_POCKET_KEYS[0..]
    else if (std.mem.eql(u8, kind, "context"))
        RULE_FILE_CONTEXT_KEYS[0..]
    else if (std.mem.eql(u8, kind, "no_cleavage"))
        RULE_FILE_NO_CLEAVAGE_KEYS[0..]
    else
        return invalidRuleField(diagnostic, "kind", "expected pockets, context, or no_cleavage");
    try validateRuleFileKeys(object, allowed, diagnostic);
}

fn parsePocketRule(
    object: *const std.json.ObjectMap,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!SemanticRule {
    const direction_name = try ruleFileString(object, "direction", true, diagnostic);
    const direction = if (std.mem.eql(u8, direction_name, "after"))
        Direction.after
    else if (std.mem.eql(u8, direction_name, "before"))
        Direction.before
    else
        return invalidRuleField(diagnostic, "direction", "expected after or before");
    const cut = try ruleFileString(object, "cut", true, diagnostic);
    const restrict = try ruleFileOptionalString(object, "restrict", diagnostic) orelse "";
    if (cut.len == 0) return invalidRuleField(diagnostic, "cut", "expected a nonempty residue set");
    try validateRuleResidues(cut, "cut", diagnostic);
    try validateRuleResidues(restrict, "restrict", diagnostic);
    return residueSemantic(direction, cut, restrict);
}

fn parseContextRule(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!SemanticRule {
    const alternatives = try ruleFileArray(object, "accept", true, diagnostic);
    if (alternatives.len == 0 or alternatives.len > MAX_RULE_FILE_ALTERNATIVES) {
        return invalidRuleField(diagnostic, "accept", "expected 1 through 64 alternatives");
    }

    var parsed_alternatives: std.ArrayList(ContextAlternative) = .empty;
    var pattern_count: usize = 0;
    for (alternatives, 0..) |*alternative_value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) prependRuleField(diagnostic, "accept", index);
        const match = try parseRulePattern(allocator, alternative_value, true, diagnostic);
        const alternative_object = try ruleFileObject(alternative_value, null, diagnostic);
        const local_reject = try parseRulePatterns(
            allocator,
            &alternative_object,
            "reject",
            &pattern_count,
            diagnostic,
        );
        try addRulePatternCount(&pattern_count, 1, null, diagnostic);
        try parsed_alternatives.append(allocator, .{
            .match = match,
            .reject = local_reject,
        });
    }

    const global_reject = try parseRulePatterns(allocator, object, "reject", &pattern_count, diagnostic);
    const alternative_slice = try parsed_alternatives.toOwnedSlice(allocator);
    return .{ .context = .{
        .alternatives = alternative_slice,
        .reject = global_reject,
    } };
}

fn parseRulePatterns(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    key: []const u8,
    pattern_count: *usize,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)![]const Pattern {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, key, "expected at most 128 patterns in the whole rule");

    var patterns: std.ArrayList(Pattern) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) prependRuleField(diagnostic, key, index);
        const pattern = try parseRulePattern(allocator, value, false, diagnostic);
        try addRulePatternCount(pattern_count, 1, null, diagnostic);
        try patterns.append(allocator, pattern);
    }
    return patterns.toOwnedSlice(allocator);
}

fn parseRulePattern(
    allocator: std.mem.Allocator,
    value: *const std.json.Value,
    allow_reject: bool,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)!Pattern {
    const object = try ruleFileObject(value, null, diagnostic);
    const allowed: []const []const u8 = if (allow_reject)
        &.{ "before", "after", "anchor", "reject" }
    else
        &.{ "before", "after", "anchor" };
    try validateRuleFileKeys(&object, allowed, diagnostic);
    const before = try parseRuleSets(allocator, &object, "before", diagnostic);
    const after = try parseRuleSets(allocator, &object, "after", diagnostic);
    const anchor_name = try ruleFileOptionalString(&object, "anchor", diagnostic) orelse "none";
    const anchor = if (std.mem.eql(u8, anchor_name, "none"))
        PatternAnchor.none
    else if (std.mem.eql(u8, anchor_name, "start"))
        PatternAnchor.start
    else
        return invalidRuleField(diagnostic, "anchor", "expected none or start");
    if (anchor == .start and before.len == 0) return invalidRuleField(diagnostic, "anchor", "start requires a nonempty before array");
    return .{ .before = before, .after = after, .anchor = anchor };
}

fn parseRuleSets(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*RuleFileDiagnostic,
) (ResolveError || std.mem.Allocator.Error)![]const ByteSet {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_WIDTH) return invalidRuleField(diagnostic, key, "expected at most 8 positions");

    var sets: std.ArrayList(ByteSet) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) prependRuleField(diagnostic, key, index);
        try sets.append(allocator, try parseRuleSet(value, diagnostic));
    }
    return sets.toOwnedSlice(allocator);
}

fn parseRuleSet(value: *const std.json.Value, diagnostic: ?*RuleFileDiagnostic) ResolveError!ByteSet {
    return switch (value.*) {
        .string => |include| blk: {
            if (include.len == 0) return invalidRuleField(diagnostic, null, "expected a nonempty residue set");
            try validateRuleResidues(include, null, diagnostic);
            break :blk ByteSet.init(include);
        },
        .object => |object| blk: {
            try validateRuleFileKeys(&object, &.{ "include", "exclude" }, diagnostic);
            const include = try ruleFileString(&object, "include", true, diagnostic);
            const exclude = try ruleFileOptionalString(&object, "exclude", diagnostic) orelse "";
            if (include.len == 0) return invalidRuleField(diagnostic, "include", "expected a nonempty residue set");
            try validateRuleResidues(include, "include", diagnostic);
            try validateRuleResidues(exclude, "exclude", diagnostic);
            break :blk ByteSet.init(include).without(ByteSet.init(exclude));
        },
        else => invalidRuleField(diagnostic, null, "expected a residue string or an include/exclude object"),
    };
}

fn addRulePatternCount(pattern_count: *usize, amount: usize, key: ?[]const u8, diagnostic: ?*RuleFileDiagnostic) ResolveError!void {
    pattern_count.* = std.math.add(usize, pattern_count.*, amount) catch
        return invalidRuleField(diagnostic, key, "expected at most 128 patterns in the whole rule");
    if (pattern_count.* > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, key, "expected at most 128 patterns in the whole rule");
}

fn validateRuleResidues(bytes: []const u8, key: ?[]const u8, diagnostic: ?*RuleFileDiagnostic) ResolveError!void {
    if (bytes.len > 26) return invalidRuleField(diagnostic, key, "expected at most 26 uppercase A-Z bytes");
    for (bytes) |byte| {
        if (byte < 'A' or byte > 'Z') return invalidRuleField(diagnostic, key, "expected at most 26 uppercase A-Z bytes");
    }
}

fn validateRuleLabel(label: []const u8) ResolveError!void {
    if (label.len == 0 or label.len > 128) return error.InvalidRuleFile;
    for (label) |byte| {
        if (byte < 0x21 or byte == 0x7f or byte == '\t') return error.InvalidRuleFile;
    }
}

// --- Catalog output and semantic comparison ---

/// Writes the canonical rule catalog and its source or peer evidence.
pub fn writeCatalog(writer: *std.Io.Writer) !void {
    try writer.writeAll("name\tstatus\tshape\tsummary\tevidence\n");
    for (RULE_CATALOG) |definition| {
        try writeDefinition(writer, definition);
    }
}

/// Writes the resolved rule, shared digest policy, and source evidence.
pub fn writeExplanation(writer: *std.Io.Writer, profile: Profile) !void {
    const definition = profile.definition;

    try writer.print("profile: {s}\n", .{profile.canonical_id});
    try writer.print("status: {s}\n", .{@tagName(definition.status)});
    try writer.print("shape: {s}\n", .{@tagName(profile.rule.shape())});
    try writer.print("summary: {s}\n", .{definition.summary});
    try writer.writeAll("rule:\n");
    try writeRuleExplanation(writer, profile.rule);
    try writer.writeAll("policy:\n");
    try writer.writeAll("  specificity: selected per run: full (default), semi, or none\n");
    try writer.writeAll("  terminal: implicit protein ends; no terminal cleavage site or empty peptide\n");
    try writer.writeAll("  missed: maximum N; emits spans with 0 through N internal sites; not applied to non-specific spans\n");
    try writer.writeAll("  length: inclusive bounds supplied to the digest command\n");
    try writer.writeAll("  normalization: ASCII lowercase is uppercased\n");
    try writer.writeAll("  alphabet: literal A-Z residues; ambiguity is not expanded\n");
    try writer.writeAll("  coordinates: zero-based half-open [start,end)\n");
    try writer.writeAll("  order: input record, then increasing start, then increasing end\n");
    try writer.writeAll("evidence:\n");
    for (definition.evidence, 0..) |evidence, index| {
        try writer.print("  [{d}]\n", .{index});
        try writer.print("    class: {s}\n", .{@tagName(evidence.class)});
        try writer.print("    relation: {s}\n", .{@tagName(evidence.relation)});
        try writer.print("    source: {s}\n", .{evidence.source});
        try writer.print("    selector: {s}\n", .{evidence.selector});
        try writer.print("    revision: {s}\n", .{evidence.revision});
        try writer.print("    expression: {s}\n", .{evidence.expression});
        try writer.print("    note: {s}\n", .{evidence.note});
    }
}

/// Returns the number of canonical supported rules.
pub fn supportedCount() usize {
    var count: usize = 0;
    for (RULE_CATALOG) |definition| {
        if (definition.status == .supported) count += 1;
    }
    return count;
}

fn writeDefinition(writer: *std.Io.Writer, definition: RuleDefinition) !void {
    try writer.writeAll(definition.canonical_id);
    try writer.writeAll("\t");
    try writer.writeAll(@tagName(definition.status));
    try writer.writeAll("\t");
    if (definition.semantic) |semantic| {
        try writer.writeAll(@tagName(semantic.shape()));
    } else {
        try writer.writeAll("deferred");
    }
    try writer.writeAll("\t");
    try writer.writeAll(definition.summary);
    try writer.writeAll("\t");
    for (definition.evidence, 0..) |evidence, index| {
        if (index > 0) try writer.writeAll(";");
        try writer.print("{s}:{s}:{s}@{s}={s}[{s},{s}]", .{
            @tagName(evidence.class),
            evidence.source,
            evidence.selector,
            evidence.revision,
            evidence.expression,
            @tagName(evidence.relation),
            evidence.note,
        });
    }
    try writer.writeAll("\n");
}

fn writeRuleExplanation(writer: *std.Io.Writer, compiled: CompiledRule) !void {
    switch (compiled) {
        .residue => |rule| {
            try writer.writeAll("  kind: residue_set\n");
            try writer.print("  direction: {s}\n", .{@tagName(rule.direction)});
            try writer.writeAll("  cut: ");
            try writeByteSet(writer, rule.cut);
            try writer.writeByte('\n');
            try writer.writeAll("  restrict: ");
            try writeByteSet(writer, rule.restrict);
            try writer.writeByte('\n');
        },
        .context => |rule| {
            try writer.writeAll("  kind: fixed_context\n");
            for (rule.alternatives, 0..) |alternative, index| {
                try writePatternExplanation(writer, "accept", index, alternative.match);
                for (alternative.reject, 0..) |pattern, reject_index| {
                    try writer.print("  accept[{d}].reject[{d}]: before=", .{ index, reject_index });
                    try writeByteSetList(writer, pattern.before);
                    try writer.writeAll(" after=");
                    try writeByteSetList(writer, pattern.after);
                    try writer.print(" anchor={s}\n", .{@tagName(pattern.anchor)});
                }
            }
            for (rule.reject, 0..) |pattern, index| {
                try writePatternExplanation(writer, "reject", index, pattern);
            }
            try writer.writeAll(
                "  context order: nearest to the bond first on each side\n" ++
                    "  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]\n" ++
                    "  anchor=start requires before to reach the protein start\n" ++
                    "  rejection: local reject blocks its accept alternative; global reject blocks every alternative\n" ++
                    "  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it\n",
            );
        },
        .no_cleavage => try writer.writeAll("  kind: no_cleavage\n"),
    }
}

fn writePatternExplanation(
    writer: *std.Io.Writer,
    label: []const u8,
    index: usize,
    pattern: Pattern,
) !void {
    try writer.print("  {s}[{d}]: before=", .{ label, index });
    try writeByteSetList(writer, pattern.before);
    try writer.writeAll(" after=");
    try writeByteSetList(writer, pattern.after);
    try writer.print(" anchor={s}\n", .{@tagName(pattern.anchor)});
}

fn writeByteSetList(writer: *std.Io.Writer, sets: []const ByteSet) !void {
    try writer.writeByte('[');
    for (sets, 0..) |set, index| {
        if (index > 0) try writer.writeByte(',');
        try writeByteSet(writer, set);
    }
    try writer.writeByte(']');
}

fn writeByteSet(writer: *std.Io.Writer, set: ByteSet) !void {
    try writer.writeByte('[');
    var byte: u8 = 'A';
    while (byte <= 'Z') : (byte += 1) {
        if (set.contains(byte)) try writer.writeByte(byte);
    }
    try writer.writeByte(']');
}

fn eqlCanonical(left: []const u8, right: []const u8) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_byte, right_byte| {
        if (std.ascii.toLower(left_byte) != std.ascii.toLower(right_byte)) return false;
    }
    return true;
}

fn validateResidues(bytes: []const u8) ResolveError!void {
    if (bytes.len > 26) return error.RuleTooLong;
    for (bytes) |byte| {
        if (byte < 'A' or byte > 'Z') return error.InvalidRuleResidue;
    }
}

fn patternsEql(left: Pattern, right: Pattern) bool {
    return left.anchor == right.anchor and
        setsEql(left.before, right.before) and setsEql(left.after, right.after);
}

fn setsEql(left: []const ByteSet, right: []const ByteSet) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_set, right_set| {
        if (!left_set.eql(right_set)) return false;
    }
    return true;
}

fn alternativesEql(left: []const ContextAlternative, right: []const ContextAlternative) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_alternative, right_alternative| {
        if (!patternsEql(left_alternative.match, right_alternative.match)) return false;
        if (left_alternative.reject.len != right_alternative.reject.len) return false;
        for (left_alternative.reject, right_alternative.reject) |left_pattern, right_pattern| {
            if (!patternsEql(left_pattern, right_pattern)) return false;
        }
    }
    return true;
}

fn representationEql(left: SemanticRule, right: SemanticRule) bool {
    return switch (left) {
        .no_cleavage => right == .no_cleavage,
        .residue => |left_rule| switch (right) {
            .residue => |right_rule| left_rule.direction == right_rule.direction and
                left_rule.cut.eql(right_rule.cut) and left_rule.restrict.eql(right_rule.restrict),
            else => false,
        },
        .context => |left_rule| switch (right) {
            .context => |right_rule| alternativesEql(left_rule.alternatives, right_rule.alternatives) and
                patternsEqlSlices(left_rule.reject, right_rule.reject),
            else => false,
        },
    };
}

fn patternsEqlSlices(left: []const Pattern, right: []const Pattern) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_pattern, right_pattern| {
        if (!patternsEql(left_pattern, right_pattern)) return false;
    }
    return true;
}

fn findDefinition(canonical_id: []const u8) usize {
    for (RULE_CATALOG, 0..) |definition, index| {
        if (std.mem.eql(u8, definition.canonical_id, canonical_id)) return index;
    }
    unreachable;
}

// --- Tests ---

test "[failure] - [profile resolver]: rejects source-qualified selectors" {
    for ([_][]const u8{
        "pyteomics:trypsin",
        "peptidecutter:trypsin",
        "cleaver:trypsin",
        "openms:Trypsin",
        "sage:trypsin",
    }) |selector| {
        try std.testing.expectError(error.UnknownProfile, resolve(selector));
    }
}

test "[failure] - [profile resolver]: rejects non-canonical selector case" {
    const profile = try resolve("trypsin");
    try std.testing.expectEqualStrings("trypsin", profile.canonical_id);
    try std.testing.expectError(error.UnknownProfile, resolve("Trypsin"));
}

test "[failure] - [custom rule]: rejects empty, conflicting, oversized, and non-ASCII residue sets" {
    try std.testing.expectError(error.EmptyCustomRule, compileCustom("", "", ""));
    try std.testing.expectError(error.ConflictingRuleDirections, compileCustom("K", "D", ""));
    try std.testing.expectError(error.RuleTooLong, compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZK", "", ""));
    try std.testing.expectError(error.InvalidRuleResidue, compileCustom("k", "", ""));
    const maximum = try compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "", "");
    try std.testing.expectEqualStrings("custom", maximum.canonical_id);
}

test "[unit] - [rule compiler]: separates semantic shape from compiled kernel" {
    const lysc = try resolve("lys-c");
    const trypsin_context = try resolve("trypsin");
    const trypsin_permissive = try resolve("trypsin-no-proline");
    const formic = try resolve("formic-acid");
    const no_cleavage = try resolve("no-cleavage");

    try std.testing.expectEqual(RuleShape.residue_set, lysc.definition.semantic.?.shape());
    try std.testing.expectEqual(RuleShape.fixed_context, trypsin_context.rule.shape());
    try std.testing.expectEqual(RuleShape.residue_set, trypsin_permissive.rule.shape());
    try std.testing.expectEqual(RuleShape.fixed_context, formic.rule.shape());
    try std.testing.expectEqual(RuleShape.no_cleavage, no_cleavage.rule.shape());

    switch (lysc.rule) {
        .residue => |rule| try std.testing.expectEqual(ResidueKernel.after_single, rule.kernel),
        else => try std.testing.expect(false),
    }
    switch (trypsin_permissive.rule) {
        .residue => |rule| try std.testing.expectEqual(ResidueKernel.after_pair, rule.kernel),
        else => try std.testing.expect(false),
    }
    switch (trypsin_context.rule) {
        .context => |rule| try std.testing.expectEqual(ContextKernel.single_and_pair_alternatives, rule.kernel),
        else => try std.testing.expect(false),
    }
}

test "[property] - [rule catalog]: canonical definitions do not duplicate rule representations" {
    for (RULE_CATALOG, 0..) |left, left_index| {
        const left_semantic = left.semantic orelse unreachable;
        for (RULE_CATALOG[left_index + 1 ..]) |right| {
            const right_semantic = right.semantic orelse unreachable;
            try std.testing.expect(!representationEql(left_semantic, right_semantic));
        }
    }
}

test "[unit] - [profile catalog]: writes canonical metadata and source evidence" {
    var buffer: [32768]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeCatalog(&writer);
    const text = writer.buffered();
    try std.testing.expect(std.mem.startsWith(
        u8,
        text,
        "name\tstatus\tshape\tsummary\tevidence\n" ++
            "trypsin\tsupported\tfixed_context\tafter KR; block P; allow WKP and MRP\t",
    ));
    try std.testing.expect(std.mem.indexOf(u8, text, "Pyteomics expasy_rules:pyteomics:trypsin@5.0.1") != null);
    try std.testing.expect(std.mem.indexOf(u8, text, "OpenMS Enzymes.xml:Trypsin") != null);
    var lines = std.mem.splitScalar(u8, text, '\n');
    _ = lines.next();
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        var fields = std.mem.splitScalar(u8, line, '\t');
        var field_count: usize = 0;
        while (fields.next() != null) field_count += 1;
        try std.testing.expectEqual(@as(usize, 5), field_count);
    }
    try std.testing.expectEqual(@as(usize, 73), supportedCount());
}

test "[property] - [profile catalog]: every source mapping identifies its rule" {
    for (RULE_CATALOG, 0..) |definition, index| {
        try std.testing.expect(std.mem.indexOfScalar(u8, definition.canonical_id, ':') == null);
        try std.testing.expect(definition.semantic != null);
        try std.testing.expect(definition.evidence.len > 0);
        for (RULE_CATALOG[index + 1 ..]) |other| {
            try std.testing.expect(!eqlCanonical(definition.canonical_id, other.canonical_id));
        }
        for (definition.evidence) |evidence| {
            try std.testing.expect(evidence.source.len > 0);
            try std.testing.expect(evidence.selector.len > 0);
            try std.testing.expect(evidence.revision.len > 0);
            try std.testing.expect(evidence.expression.len > 0);
        }
    }
}

test "[unit] - [profile catalog]: records equivalences and intentional differences" {
    const cnbr = RULE_CATALOG[findDefinition("cnbr-with-x")];
    try std.testing.expectEqual(@as(usize, 2), cnbr.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, cnbr.evidence[1].relation);

    const arg_c = RULE_CATALOG[findDefinition("arg-c-with-x-no-proline")];
    try std.testing.expectEqual(@as(usize, 2), arg_c.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, arg_c.evidence[1].relation);

    const trypsin = RULE_CATALOG[findDefinition("trypsin")].semantic orelse unreachable;
    const trypsin_exceptions =
        RULE_CATALOG[findDefinition("trypsin-with-exceptions")].semantic orelse unreachable;
    const trypsin_x = RULE_CATALOG[findDefinition("trypsin-with-x")].semantic orelse unreachable;
    const trypsin_x_permissive =
        RULE_CATALOG[findDefinition("trypsin-with-x-no-proline")].semantic orelse unreachable;
    try std.testing.expect(!representationEql(trypsin, trypsin_exceptions));
    try std.testing.expect(!representationEql(trypsin_x, trypsin_x_permissive));
}

test "[unit] - [profile catalog]: keeps source rule representations separate" {
    const pyteomics_lysc = RULE_CATALOG[findDefinition("lys-c")].semantic orelse unreachable;
    const cleaver_lysc =
        RULE_CATALOG[findDefinition("lys-c-followed-by-residue")].semantic orelse unreachable;
    const openms_iodo = RULE_CATALOG[findDefinition("iodosobenzoate")].semantic orelse unreachable;
    const cleaver_iodo =
        RULE_CATALOG[findDefinition("iodosobenzoate-followed-by-residue")].semantic orelse unreachable;
    const pyteomics_pepsin = RULE_CATALOG[findDefinition("pepsin-ph2")].semantic orelse unreachable;
    const cleaver_pepsin =
        RULE_CATALOG[findDefinition("pepsin-ph2-start-anchored")].semantic orelse unreachable;

    try std.testing.expect(!representationEql(pyteomics_lysc, cleaver_lysc));
    try std.testing.expect(!representationEql(openms_iodo, cleaver_iodo));
    try std.testing.expect(!representationEql(pyteomics_pepsin, cleaver_pepsin));
    try std.testing.expectEqual(@as(usize, 2), RULE_CATALOG[findDefinition("lys-c")].evidence.len);
    try std.testing.expectEqual(
        @as(usize, 1),
        RULE_CATALOG[findDefinition("lys-c-followed-by-residue")].evidence.len,
    );
}

test "[unit] - [custom rule file]: compiles pockets into the canonical semantic shape" {
    const document =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "openms-trypsin",
        \\  "kind": "pockets",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "direction": "after",
        \\  "cut": "KRX",
        \\  "restrict": "P"
        \\}
    ;
    var owned = try compileRuleFile(std.testing.allocator, document, null);
    defer owned.deinit();

    try std.testing.expectEqualStrings("openms-trypsin", owned.profile().canonical_id);
    try std.testing.expect(representationEql(
        owned.semantic,
        residueSemantic(.after, "KRX", "P"),
    ));
}

test "[unit] - [custom rule file]: compiles fixed-width alternatives and exclusions" {
    const document =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "caspase3",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["D", "Q", "M"],
        \\      "after": [
        \\        {
        \\          "include": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\          "exclude": "PEDQKR"
        \\        }
        \\      ]
        \\    }
        \\  ],
        \\  "reject": []
        \\}
    ;
    var owned = try compileRuleFile(std.testing.allocator, document, null);
    defer owned.deinit();

    switch (owned.semantic) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(@as(usize, 3), context.alternatives[0].match.before.len);
            try std.testing.expectEqual(@as(usize, 1), context.alternatives[0].match.after.len);
            try std.testing.expect(
                context.alternatives[0].match.after[0].eql(
                    ALL_RESIDUES.without(ByteSet.init("PEDQKR")),
                ),
            );
        },
        else => try std.testing.expect(false),
    }
}

test "[unit] - [custom rule file]: preserves explicit start anchors" {
    const document =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "start-anchored",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["A", "A"],
        \\      "after": ["L", "Q"],
        \\      "anchor": "start"
        \\    }
        \\  ]
        \\}
    ;
    var owned = try compileRuleFile(std.testing.allocator, document, null);
    defer owned.deinit();

    switch (owned.semantic) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(PatternAnchor.start, context.alternatives[0].match.anchor);
        },
        else => try std.testing.expect(false),
    }
}

test "[failure] - [custom rule file]: owns diagnostic fields and resets reused details" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","kind":"no_cleavage","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal"
    ;
    const long_key = "x" ** 129;
    var diagnostic: RuleFileDiagnostic = .{};
    for ([_]usize{ 0, 128, 129 }) |length| {
        var buffer: [1024]u8 = undefined;
        const document = try std.fmt.bufPrint(&buffer, "{s},\"{s}\":true}}", .{ prefix, long_key[0..length] });
        try std.testing.expectError(error.InvalidRuleFile, compileRuleFile(std.testing.allocator, document, &diagnostic));
        @memset(&buffer, 0xdd);
        const copied = diagnostic;
        diagnostic = .{};
        try std.testing.expectEqualStrings(if (length == 0) "[\"\"]" else long_key[0..@min(length, 128)], copied.field().?);
        try std.testing.expectEqual(length > 128, copied.field_truncated);
        try std.testing.expectEqualStrings("unknown field", copied.message.?);
    }

    try std.testing.expectError(error.InvalidRuleFile, compileRuleFile(std.testing.allocator, "{\n]", &diagnostic));
    try std.testing.expectEqual(@as(u64, 2), diagnostic.line);
    try std.testing.expectEqual(@as(u64, 1), diagnostic.column);
    try std.testing.expectEqual(error.SyntaxError, diagnostic.cause.?);
    var owned = try compileRuleFile(std.testing.allocator, prefix ++ "}", &diagnostic);
    defer owned.deinit();
    try std.testing.expect(diagnostic.field() == null);
    try std.testing.expect(diagnostic.message == null);
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expectEqual(@as(u64, 0), diagnostic.line);
    try std.testing.expectEqual(@as(u64, 0), diagnostic.column);
    try std.testing.expectError(error.OutOfMemory, compileRuleFile(std.testing.failing_allocator, prefix ++ "}", &diagnostic));
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.field() == null);
}

test "[failure] - [custom rule file]: rejects unbounded or malformed rule dialects" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"malformed","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const invalid_documents = [_][]const u8{
        "null",
        "{\"schema\":",
        prefix ++ "\"kind\":\"no_cleavage\"}{}",
        prefix ++ "\"kind\":\"no_cleavage\",\"schema\":\"zpx.rule.v1\"}",
        prefix ++ "\"kind\":false}",
        prefix ++ "\"kind\":\"pockets\",\"direction\":\"after\",\"cut\":\"K\",\"restrict\":null}",
        prefix ++ "\"kind\":\"context\",\"accept\":[17]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":17}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":\"K\",\"exclude\":false}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":false}",
        "{}",
        "{\"schema\":\"zpx.rule.v0\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"regex\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"regex\":\"K(?=A)\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ACD\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"D\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"terminal\",\"direction\":\"after\",\"cut\":\"D\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"k\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\"],\"after\":[],\"anchor\":\"middle\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[],\"after\":[],\"anchor\":\"start\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\",\"R\",\"D\",\"E\",\"F\",\"G\",\"H\",\"I\",\"L\"],\"after\":[]}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"no_cleavage\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"cut\":\"K\"}",
    };
    for (invalid_documents) |document| {
        try std.testing.expectError(
            error.InvalidRuleFile,
            compileRuleFile(std.testing.allocator, document, null),
        );
    }
}
