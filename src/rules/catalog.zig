//! The profile catalog: every built-in rule, its canonical name, a one-line summary, and the
//! sources it was checked against, with how each agrees.

const std = @import("std");

const residue = @import("residue");
const rules = @import("rules.zig");

/// The definition of flag rules, named `CUSTOM`.
pub const CUSTOM = RuleDefinition{
    .canonical_id = "custom",
    .summary = "user-supplied bounded rule",
    .rule = null,
    .evidence = &.{.{
        .class = .project_owned,
        .relation = .exact,
        .source = "project",
        .selector = "custom",
        .revision = "zpx",
        .expression = "bounded pockets, contexts, or no cleavage",
        .note = "executable custom input; no comparator is implied",
    }},
};

const ContextAlternative = rules.ContextAlternative;
const Direction = rules.Direction;
const Evidence = rules.Evidence;
const EvidenceClass = rules.EvidenceClass;
const EvidenceRelation = rules.EvidenceRelation;
const Pattern = rules.Pattern;
const PatternAnchor = rules.PatternAnchor;
const Rule = rules.Rule;
const RuleDefinition = rules.RuleDefinition;

const ALL_RESIDUES = residue.ALL;
const NOT_P = ALL_RESIDUES.without(residue.Set.init("P"));
const NOT_R = ALL_RESIDUES.without(residue.Set.init("R"));
const NOT_HKR = ALL_RESIDUES.without(residue.Set.init("HKR"));
const NOT_DE = ALL_RESIDUES.without(residue.Set.init("DE"));
const NOT_E = ALL_RESIDUES.without(residue.Set.init("E"));
const NOT_MP = ALL_RESIDUES.without(residue.Set.init("MP"));
const NOT_PY = ALL_RESIDUES.without(residue.Set.init("PY"));
const NOT_DMPW = ALL_RESIDUES.without(residue.Set.init("DMPW"));
const NOT_PEDQKR = ALL_RESIDUES.without(residue.Set.init("PEDQKR"));

const TRYPSIN_BLOCK_P = [_]Pattern{
    .{
        .before = &.{residue.Set.init("KR")},
        .after = &.{residue.Set.init("P")},
    },
};

const TRYPSIN_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{ .before = &.{residue.Set.init("KR")} },
        .reject = TRYPSIN_BLOCK_P[0..],
    },
    .{
        .match = .{
            .before = &.{ residue.Set.init("K"), residue.Set.init("W") },
            .after = &.{residue.Set.init("P")},
        },
    },
    .{
        .match = .{
            .before = &.{ residue.Set.init("R"), residue.Set.init("M") },
            .after = &.{residue.Set.init("P")},
        },
    },
};

const TRYPSIN_EXCEPTIONS = [_]Pattern{
    .{
        .before = &.{ residue.Set.init("K"), residue.Set.init("CD") },
        .after = &.{residue.Set.init("D")},
    },
    .{
        .before = &.{ residue.Set.init("K"), residue.Set.init("C") },
        .after = &.{residue.Set.init("HY")},
    },
    .{
        .before = &.{ residue.Set.init("R"), residue.Set.init("C") },
        .after = &.{residue.Set.init("K")},
    },
    .{
        .before = &.{ residue.Set.init("R"), residue.Set.init("R") },
        .after = &.{residue.Set.init("HR")},
    },
};

const FORMIC_ACID_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{
            .before = &.{residue.Set.init("DBX")},
            .after = &.{residue.Set.init("DBX")},
        },
    },
};

const PROLINE_ENDOPEPTIDASE_ALTERNATIVES = [_]ContextAlternative{
    .{
        .match = .{
            .before = &.{ residue.Set.init("PX"), residue.Set.init("HKRX") },
            .after = &.{NOT_P},
        },
    },
};

const TRYPSIN_SEMANTIC = Rule{ .context = .{
    .alternatives = TRYPSIN_ALTERNATIVES[0..],
} };

const TRYPSIN_EXCEPTION_SEMANTIC = Rule{ .context = .{
    .alternatives = TRYPSIN_ALTERNATIVES[0..],
    .reject = TRYPSIN_EXCEPTIONS[0..],
} };

const FORMIC_ACID_SEMANTIC = Rule{ .context = .{
    .alternatives = FORMIC_ACID_ALTERNATIVES[0..],
} };

const PROLINE_ENDOPEPTIDASE_SEMANTIC = Rule{ .context = .{
    .alternatives = PROLINE_ENDOPEPTIDASE_ALTERNATIVES[0..],
} };

/// A trypsin and Lys-C mix: Lys-C cuts after every K, trypsin after every R not followed by P.
const TRYPSIN_LYS_C_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{ .before = &.{residue.Set.init("K")} } },
        .{ .match = .{
            .before = &.{residue.Set.init("R")},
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
            .before = &.{residue.Set.init("FY")},
            .after = &.{NOT_P},
        } },
        .{ .match = .{
            .before = &.{residue.Set.init("W")},
            .after = &.{NOT_MP},
        } },
    },
    &.{},
);

const CHYMOTRYPSIN_LOW_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{residue.Set.init("FLY")},
            .after = &.{NOT_P},
        } },
        .{ .match = .{
            .before = &.{residue.Set.init("W")},
            .after = &.{NOT_MP},
        } },
        .{ .match = .{
            .before = &.{residue.Set.init("M")},
            .after = &.{NOT_PY},
        } },
        .{ .match = .{
            .before = &.{residue.Set.init("H")},
            .after = &.{NOT_DMPW},
        } },
    },
    &.{},
);

const CNBR_AFTER_M_SEMANTIC = residueSemantic(.after, "M", "");

const ENTEROKINASE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("K"), residue.Set.init("DE"), residue.Set.init("DE"), residue.Set.init("DE") },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const FACTOR_XA_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("R"), residue.Set.init("G"), residue.Set.init("DE"), residue.Set.init("AFGILTVM") },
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
            .before = &.{ residue.Set.init("D"), residue.Set.init("P"), residue.Set.init("E"), residue.Set.init("I") },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const HYDROXYLAMINE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{residue.Set.init("N")},
            .after = &.{residue.Set.init("G")},
        } },
    },
    &.{},
);

const LYSN_BEFORE_K_SEMANTIC = residueSemantic(.before, "K", "");

const TRYPSIN_SIMPLE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{residue.Set.init("KR")},
        } },
    },
    &.{},
);

const LYS_C_FOLLOWED_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{residue.Set.init("K")},
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const LYSARGINASE_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ALL_RESIDUES},
            .after = &.{residue.Set.init("KR")},
        } },
    },
    &.{},
);

const NEUTROPHIL_ELASTASE_AFTER_AV_SEMANTIC = residueSemantic(.after, "AV", "");

const NTCB_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ALL_RESIDUES},
            .after = &.{residue.Set.init("C")},
        } },
    },
    &.{},
);

const IODOSOBENZOATE_FOLLOWED_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{residue.Set.init("W")},
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const PEPSIN_PH2_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P, NOT_HKR },
            .after = &.{ residue.Set.init("FLWY"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ residue.Set.init("FLWY"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
    },
    &.{},
);

const PEPSIN_PH2_CLEAVER_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P, NOT_HKR },
            .after = &.{ residue.Set.init("FLWY"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P },
            .after = &.{ residue.Set.init("FLWY"), NOT_P },
            .anchor = .start,
        } },
        .{ .match = .{
            .before = &.{ residue.Set.init("FLWY"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
        .{ .match = .{
            .before = &.{ residue.Set.init("FLWY"), NOT_P },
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
            .after = &.{ residue.Set.init("FL"), NOT_P },
        } },
        .{ .match = .{
            .before = &.{ NOT_R, NOT_P },
            .after = &.{ residue.Set.init("FL"), NOT_P },
            .anchor = .start,
        } },
        .{ .match = .{
            .before = &.{ residue.Set.init("FL"), NOT_P, NOT_HKR },
            .after = &.{ ALL_RESIDUES, NOT_P },
        } },
        .{ .match = .{
            .before = &.{ residue.Set.init("FL"), NOT_P },
            .after = &.{ ALL_RESIDUES, NOT_P },
            .anchor = .start,
        } },
    },
    &.{},
);

const PROLINE_CLASSIC_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("P"), residue.Set.init("HKR") },
            .after = &.{NOT_P},
        } },
    },
    &.{},
);

const PROTEINASE_K_AFTER_AEFILTVWY_SEMANTIC = residueSemantic(.after, "AEFILTVWY", "");

const STAPHYLOCOCCAL_PEPTIDASE_I_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("E"), NOT_E },
            .after = &.{ALL_RESIDUES},
        } },
    },
    &.{},
);

const THERMOLYSIN_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{NOT_DE},
            .after = &.{residue.Set.init("AFILMV")},
        } },
    },
    &.{},
);

const TRYPSIN_LOW_SEMANTIC = residueSemantic(.after, "KR", "P");

const THROMBIN_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("R"), residue.Set.init("G") },
            .after = &.{residue.Set.init("G")},
        } },
        .{ .match = .{
            .before = &.{
                residue.Set.init("R"),
                residue.Set.init("P"),
                residue.Set.init("AFGILTVW"),
                residue.Set.init("AFGILTVM"),
            },
            .after = &.{ NOT_DE, NOT_DE },
        } },
    },
    &.{},
);

const CASPASE_1_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("HAT"), ALL_RESIDUES, residue.Set.init("FWYL") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_2_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("A"), residue.Set.init("V"), residue.Set.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_3_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("Q"), residue.Set.init("M"), residue.Set.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_4_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("V"), residue.Set.init("E"), residue.Set.init("L") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_5_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("H"), residue.Set.init("E"), residue.Set.init("LW") },
            .after = &.{},
        } },
    },
    &.{},
);

const CASPASE_6_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("HI"), residue.Set.init("E"), residue.Set.init("V") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_7_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("V"), residue.Set.init("E"), residue.Set.init("D") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_8_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("T"), residue.Set.init("E"), residue.Set.init("IL") },
            .after = &.{NOT_PEDQKR},
        } },
    },
    &.{},
);

const CASPASE_9_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("H"), residue.Set.init("E"), residue.Set.init("L") },
            .after = &.{},
        } },
    },
    &.{},
);

const CASPASE_10_SEMANTIC = contextSemantic(
    &.{
        .{ .match = .{
            .before = &.{ residue.Set.init("D"), residue.Set.init("A"), residue.Set.init("E"), residue.Set.init("I") },
            .after = &.{},
        } },
    },
    &.{},
);

const OPENMS_REVISION = "release/3.5.0@c49149d";

// --- Rule catalog ---

/// Every catalog profile, in listing order.
pub const DEFINITIONS = [_]RuleDefinition{
    define(
        "trypsin",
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
        "after KRX; block P",
        residueSemantic(.after, "KRX", "P"),
        &.{openmsEvidence("Trypsin", "(?<=[KRX])(?!P)", .exact, "")},
    ),
    define(
        "trypsin-with-x-no-proline",
        "after KRX; no next-residue restriction",
        residueSemantic(.after, "KRX", ""),
        &.{openmsEvidence("Trypsin/P", "(?<=[KRX])", .exact, "")},
    ),
    define(
        "lys-c",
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
        "after K; after R unless P",
        TRYPSIN_LYS_C_SEMANTIC,
        &.{projectEvidence(
            "project:trypsin_lys_c",
            "(?<=K)|(?<=R)(?!P): Lys-C cuts every K, trypsin every R not followed by P",
        )},
    ),
    define(
        "lys-c-followed-by-residue",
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
        "after R; no next-residue restriction",
        ARG_C_AFTER_R_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:arg-c proteinase", "R(?=\\w)", "root internal boundary normalizes \\w to A-Z"),
            cleaverEvidence("cleaver:clostripain", "R(?=\\w)", "same normalized semantic rule"),
        },
    ),
    define(
        "asp-n-before-d",
        "before D; no residue restriction",
        ASP_N_BEFORE_D_SEMANTIC,
        &.{cleaverEvidence("cleaver:asp-n endopeptidase", "\\w(?=D)", "root internal boundary is explicit")},
    ),
    define(
        "chymotrypsin-high",
        "after F or Y unless P; after W unless M or P",
        CHYMOTRYPSIN_HIGH_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:chymotrypsin-high", "([FY](?=[^P]))|(W(?=[^MP]))", "fixed-width context normalization"),
            pyteomicsEvidence("pyteomics:chymotrypsin high specificity", "([FY](?=[^P]))|(W(?=[^MP]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "chymotrypsin-low",
        "after FLY unless P; after W unless MP; after M unless PY; after H unless DMPW",
        CHYMOTRYPSIN_LOW_SEMANTIC,
        &.{cleaverEvidence("cleaver:chymotrypsin-low", "([FLY](?=[^P]))|(W(?=[^MP]))|(M(?=[^PY]))|(H(?=[^DMPW]))", "fixed-width context normalization")},
    ),
    define(
        "cnbr-after-m",
        "after M; no next-residue restriction",
        CNBR_AFTER_M_SEMANTIC,
        &.{cleaverEvidence("cleaver:cnbr", "M(?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "enterokinase",
        "after K with DE-DE-DE prefix; require a following residue",
        ENTEROKINASE_SEMANTIC,
        &.{cleaverEvidence("cleaver:enterokinase", "(?<=[DE][DE][DE])K(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "factor-xa",
        "after R with AFGILTVM-DE-G prefix; require a following residue",
        FACTOR_XA_SEMANTIC,
        &.{cleaverEvidence("cleaver:factor xa", "(?<=[AFGILTVM][DE]G)R(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "formic-acid-after-d",
        "after D; no next-residue restriction",
        FORMIC_ACID_AFTER_D_SEMANTIC,
        &.{cleaverEvidence("cleaver:formic acid", "D(?=\\w)", "distinct from OpenMS Formic_acid adjacency rule")},
    ),
    define(
        "glutamyl-after-e",
        "after E; no next-residue restriction",
        GLUTAMYL_AFTER_E_SEMANTIC,
        &.{cleaverEvidence("cleaver:glutamyl endopeptidase", "E(?=\\w)", "distinct from OpenMS DBEZX pocket")},
    ),
    define(
        "granzyme-b",
        "after D with I-E-P prefix; require a following residue",
        GRANZYME_B_SEMANTIC,
        &.{cleaverEvidence("cleaver:granzyme-b", "(?<=IEP)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "hydroxylamine",
        "after N only when followed by G",
        HYDROXYLAMINE_SEMANTIC,
        &.{cleaverEvidence("cleaver:hydroxylamine", "N(?=G)", "fixed-width context normalization")},
    ),
    define(
        "lys-n-before-k",
        "before K; no residue restriction",
        LYSN_BEFORE_K_SEMANTIC,
        &.{cleaverEvidence("cleaver:lysn", "\\w(?=K)", "root internal boundary is explicit")},
    ),
    define(
        "lysarginase",
        "after any residue when followed by K or R",
        LYSARGINASE_SEMANTIC,
        &.{cleaverEvidence("cleaver:lysarginase", "\\w(?=[KR])", "fixed-width context normalization")},
    ),
    define(
        "neutrophil-elastase-after-av",
        "after A or V; no next-residue restriction",
        NEUTROPHIL_ELASTASE_AFTER_AV_SEMANTIC,
        &.{cleaverEvidence("cleaver:neutrophil elastase", "[AV](?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "ntcb-before-c",
        "before C with any preceding residue",
        NTCB_SEMANTIC,
        &.{cleaverEvidence("cleaver:ntcb", "\\w(?=C)", "fixed-width context normalization")},
    ),
    define(
        "pepsin-ph2",
        "pepsin pH 2 fixed-width context rule",
        PEPSIN_PH2_SEMANTIC,
        &.{
            pyteomicsEvidence("pyteomics:pepsin ph2.0", "((?<=[^HKR][^P])[^R](?=[FLWY][^P]))|((?<=[^HKR][^P])[FLWY](?=\\w[^P]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "pepsin-ph2-start-anchored",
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
        "after P with HKR prefix; block P after the cut",
        PROLINE_CLASSIC_SEMANTIC,
        &.{cleaverEvidence("cleaver:proline endopeptidase", "(?<=[HKR])P(?=[^P])", "distinct from OpenMS PX/HKR rule")},
    ),
    define(
        "proteinase-k-after-aefiltvwy",
        "after AEFILTVWY; no next-residue restriction",
        PROTEINASE_K_AFTER_AEFILTVWY_SEMANTIC,
        &.{cleaverEvidence("cleaver:proteinase k", "[AEFILTVWY](?=\\w)", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "staphylococcal-peptidase-after-non-e",
        "after E when preceded by a non-E residue",
        STAPHYLOCOCCAL_PEPTIDASE_I_SEMANTIC,
        &.{cleaverEvidence("cleaver:staphylococcal peptidase i", "(?<=[^E])E(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "thermolysin",
        "after a residue other than DE when followed by AFILMV",
        THERMOLYSIN_SEMANTIC,
        &.{cleaverEvidence("cleaver:thermolysin", "[^DE](?=[AFILMV])", "fixed-width context normalization")},
    ),
    define(
        "trypsin-low",
        "after KR; block P",
        TRYPSIN_LOW_SEMANTIC,
        &.{cleaverEvidence("cleaver:trypsin-low", "[KR](?=[^P])", "distinct from classic trypsin positive exceptions")},
    ),
    define(
        "thrombin",
        "after R in G-R-G or extended thrombin context",
        THROMBIN_SEMANTIC,
        &.{
            cleaverEvidence("cleaver:thrombin", "((?<=G)R(?=G))|((?<=[AFGILTVM][AFGILTVW]P)R(?=[^DE][^DE]))", "fixed-width context normalization"),
            pyteomicsEvidence("pyteomics:thrombin", "((?<=G)R(?=G))|((?<=[AFGILTVM][AFGILTVWA]P)R(?=[^DE][^DE]))", .equivalent, "source rule is represented as fixed-width predicates"),
        },
    ),
    define(
        "caspase-1",
        "after D with FWYL-HAT context; block PEDQKR",
        CASPASE_1_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase1", "(?<=[FWYL]\\w[HAT])D(?=[^PEDQKR])", "root internal boundary normalizes \\w to A-Z")},
    ),
    define(
        "caspase-2",
        "after D with DVA context; block PEDQKR",
        CASPASE_2_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase2", "(?<=DVA)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-3",
        "after D with DMQ context; block PEDQKR",
        CASPASE_3_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase3", "(?<=DMQ)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-4",
        "after D with LEV context; block PEDQKR",
        CASPASE_4_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase4", "(?<=LEV)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-5",
        "after D with LEH or WEH context",
        CASPASE_5_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase5", "(?<=[LW]EH)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "caspase-6",
        "after D with VE[HI] context; block PEDQKR",
        CASPASE_6_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase6", "(?<=VE[HI])D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-7",
        "after D with DEV context; block PEDQKR",
        CASPASE_7_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase7", "(?<=DEV)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-8",
        "after D with [IL]ET context; block PEDQKR",
        CASPASE_8_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase8", "(?<=[IL]ET)D(?=[^PEDQKR])", "fixed-width context normalization")},
    ),
    define(
        "caspase-9",
        "after D with LEH context",
        CASPASE_9_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase9", "(?<=LEH)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "caspase-10",
        "after D with IEA context",
        CASPASE_10_SEMANTIC,
        &.{cleaverEvidence("cleaver:caspase10", "(?<=IEA)D(?=\\w)", "fixed-width context normalization")},
    ),
    define(
        "lys-c-with-x",
        "after KX; block P",
        residueSemantic(.after, "KX", "P"),
        &.{openmsEvidence("Lys-C", "(?<=[KX])(?!P)", .exact, "")},
    ),
    define(
        "lys-c-with-x-no-proline",
        "after KX; no next-residue restriction",
        residueSemantic(.after, "KX", ""),
        &.{openmsEvidence("Lys-C/P", "(?<=[KX])", .exact, "")},
    ),
    define(
        "iodosobenzoate-with-x",
        "after WX; no next-residue restriction",
        residueSemantic(.after, "WX", ""),
        &.{openmsEvidence("2-iodobenzoate", "(?<=[WX])", .exact, "")},
    ),
    define(
        "alpha-lytic-protease",
        "after TASVX; no next-residue restriction",
        residueSemantic(.after, "TASVX", ""),
        &.{openmsEvidence("Alpha-lytic protease", "(?<=[TASVX])", .exact, "")},
    ),
    define(
        "arg-c-with-x",
        "after RX; block P",
        residueSemantic(.after, "RX", "P"),
        &.{openmsEvidence("Arg-C", "(?<=[RX])(?!P)", .exact, "")},
    ),
    define(
        "arg-c-with-x-no-proline",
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
        "before DBX; no residue restriction",
        residueSemantic(.before, "DBX", ""),
        &.{openmsEvidence("Asp-N", "(?=[DBX])", .exact, "")},
    ),
    define(
        "asp-n-without-b",
        "before DX; no residue restriction",
        residueSemantic(.before, "DX", ""),
        &.{openmsEvidence("Asp-N/B", "(?=[DX])", .exact, "")},
    ),
    define(
        "asp-n-with-e-z-x",
        "before DBEZX; no residue restriction",
        residueSemantic(.before, "DBEZX", ""),
        &.{openmsEvidence("Asp-N_ambic", "(?=[DBEZX])", .exact, "")},
    ),
    define(
        "cnbr-with-x",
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
        "after FYWLJX; block P",
        residueSemantic(.after, "FYWLJX", "P"),
        &.{openmsEvidence("Chymotrypsin", "(?<=[FYWLJX])(?!P)", .exact, "")},
    ),
    define(
        "chymotrypsin-with-x-no-proline",
        "after FYWLJX; no next-residue restriction",
        residueSemantic(.after, "FYWLJX", ""),
        &.{openmsEvidence("Chymotrypsin/P", "(?<=[FYWLJX])", .exact, "")},
    ),
    define(
        "formic-acid",
        "after DBX and before DBX",
        FORMIC_ACID_SEMANTIC,
        &.{openmsEvidence("Formic_acid", "(?<=[DBX])(?=[DBX])", .exact, "")},
    ),
    define(
        "acidic-cleavage-with-proline-block",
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
        "before KX; no residue restriction",
        residueSemantic(.before, "KX", ""),
        &.{openmsEvidence("Lys-N", "(?=[KX])", .exact, "")},
    ),
    define(
        "pepsin-a-with-x",
        "after FLJX; no next-residue restriction",
        residueSemantic(.after, "FLJX", ""),
        &.{openmsEvidence("PepsinA", "(?<=[FLJX])", .exact, "")},
    ),
    define(
        "pepsin-a-with-x-proline-blocked",
        "after FLJX; block P",
        residueSemantic(.after, "FLJX", "P"),
        &.{openmsEvidence("PepsinA + P", "(?<=[FLJX])(?!P)", .exact, "")},
    ),
    define(
        "trypsin-chymotrypsin-with-x",
        "after FYWLJKRX; block P",
        residueSemantic(.after, "FYWLJKRX", "P"),
        &.{openmsEvidence("TrypChymo", "(?<=[FYWLJKRX])(?!P)", .exact, "")},
    ),
    define(
        "v8-e-with-proline-block",
        "after EZX; block P",
        residueSemantic(.after, "EZX", "P"),
        &.{openmsEvidence("V8-E", "(?<=[EZX])(?!P)", .exact, "")},
    ),
    define(
        "elastase-trypsin-chymotrypsin",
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
        "after DBEZX; no next-residue restriction",
        residueSemantic(.after, "DBEZX", ""),
        &.{openmsEvidence("glutamyl endopeptidase", "(?<=[DBEZX])", .exact, "")},
    ),
    define(
        "iodosobenzoate",
        "after W; no next-residue restriction",
        residueSemantic(.after, "W", ""),
        &.{openmsEvidence("iodosobenzoate", "(?<=W)", .exact, "")},
    ),
    define(
        "iodosobenzoate-followed-by-residue",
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
        "after ALIJVX; block P",
        residueSemantic(.after, "ALIJVX", "P"),
        &.{openmsEvidence("leukocyte elastase", "(?<=[ALIJVX])(?!P)", .exact, "")},
    ),
    define(
        "no-cleavage",
        "no internal cleavage sites",
        .no_cleavage,
        &.{openmsEvidence("no cleavage", "()", .exact, "segmentation rule, not an enzyme")},
    ),
    define(
        "unspecific-cleavage",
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
        "after PX; no preceding HKR requirement or next-residue restriction",
        residueSemantic(.after, "PX", ""),
        &.{openmsEvidence("proline-endopeptidase/HKR", "(?<=[PX])", .exact, "HKR is part of the source name, not a preceding-residue condition")},
    ),
    define(
        "staphylococcal-protease-with-x",
        "after EZX; no next-residue restriction",
        residueSemantic(.after, "EZX", ""),
        &.{openmsEvidence("staphylococcal protease/D", "(?<=[EZX])", .exact, "")},
    ),
};

// --- Rule construction ---

pub fn residueSemantic(direction: Direction, cut: []const u8, restrict: []const u8) Rule {
    return .{ .pockets = .{
        .direction = direction,
        .cut = residue.Set.init(cut),
        .restrict = residue.Set.init(restrict),
    } };
}

fn define(
    canonical_id: []const u8,
    summary: []const u8,
    rule: Rule,
    evidence: []const Evidence,
) RuleDefinition {
    return .{
        .canonical_id = canonical_id,
        .summary = summary,
        .rule = rule,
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
        "zpx",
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

fn contextSemantic(
    comptime alternatives: []const ContextAlternative,
    comptime reject: []const Pattern,
) Rule {
    return .{ .context = .{
        .alternatives = alternatives,
        .reject = reject,
    } };
}
