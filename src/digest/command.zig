//! Parses `zpx digest` arguments, opens its input, and runs the digest job.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const definition = @import("definition");
const digest = @import("digest");

pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !digest.Counts {
    if (diagnostic) |detail| detail.* = .{};
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();

    if (try args.help(writer, HELP_TEXT)) return .{};

    var set = command.SetOptions{};
    while (args.next()) |arg| try set.take(arg, args, diagnostic);
    const request = try set.finish(allocator, io, &owned_definition, .digest, diagnostic);
    var opened = try command.openInput(allocator, io, request.input, 0, diagnostic);
    defer opened.deinit();
    return digest.runReader(allocator, &opened.reader, request.definition, request.format, writer) catch |err| {
        command.recordInputFailure(&opened, request.input, err, diagnostic);
        return err;
    };
}

const HELP_TEXT =
    "Usage: zpx digest INPUT RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
    "                  [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
    "                  [--format tsv|fasta|count|forms]\n" ++
    "       zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]\n" ++
    "\n" ++
    "Cuts every protein of INPUT at the rule's sites and writes the peptides the options admit.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "RULE is --digest NAME (a catalog profile; zpx rules --list shows them, zpx rules --explain NAME one of them), --cut-after RESIDUES or --cut-before RESIDUES with optional --restrict RESIDUES, or --rule-file PATH.\n" ++
    "Defaults: --specificity full --missed 0 --length 1: --ambiguity skip --format tsv\n" ++
    "\n" ++
    "--specificity full keeps peptides whose both ends are cleavage sites or protein ends; semi needs one such end; none keeps every substring.\n" ++
    "--missed N includes peptides with 0 through N internal cleavage sites; it is refused with --specificity none.\n" ++
    "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.\n" ++
    "--initiator-met also starts peptides after a protein-initial M; that bond is not a cleavage site and never counts as missed.\n" ++
    "--mass MIN:MAX keeps peptides whose neutral monoisotopic mass, residues plus water, is MIN to MAX daltons inclusive; an empty MAX is unbounded. Peptides holding B, J, X, or Z have no mass and are left out.\n" ++
    "--ambiguity skip leaves out only the peptides that need a mass and hold B, J, X, or Z; reject leaves out every record holding one, with or without --mass.\n" ++
    "Masses are exact decimals with at most nine places; residue masses sum AME2020 monoisotopic element masses.\n" ++
    "\n" ++
    "MOD is a ProForma 2.1 global modification without its angle brackets: [TERM]@POSITIONS, and for a variable one optionally ^N.\n" ++
    "TERM is a Unimod name (Oxidation, optionally U:Oxidation), a Unimod accession (UNIMOD:35), a formula (Formula:C2H3NO, isotopes as [13C2]), or a signed mass in daltons (+15.994915).\n" ++
    "POSITIONS lists residues and termini: M, S,T,Y, N-term, C-term, N-term:Q (a Q at the peptide's start), Protein-N-term, Protein-C-term, Protein-N-term:M.\n" ++
    "--fixed MOD places the modification on every position it matches; --variable MOD makes it optional there. Each repeats.\n" ++
    "A position takes at most one modification; a variable one placed on a fixed one's position replaces it.\n" ++
    "--max-variable N (0 to 5) is the most variable modifications one peptidoform carries; it is required with --variable.\n" ++
    "A variable MOD ending in ^N (1 to 5), as [Phospho]@S,T,Y^2, carries at most N of that modification in one peptidoform.\n" ++
    "--strict-sites refuses a Unimod modification on a position none of its Unimod specificities covers.\n" ++
    "Unimod is the snapshot of 2026-02-17; modification masses sum AME2020 element masses over each composition.\n" ++
    "\n" ++
    "--format tsv writes one row per peptide occurrence: record, identifier, start, end, missed, peptide.\n" ++
    "The tsv and forms tables start with one line above the column header: # and the whole set definition as a zpx.definition.v3 document, every default written out. Saved as a file, without the #, it is a definition that gives the same peptides. A reader of the table skips lines that start with #. An output without rows has neither line.\n" ++
    "--format fasta writes one record per peptide occurrence, headed by the protein's identifier.\n" ++
    "--format forms writes one row per peptidoform: record, identifier, start, end, missed, the ProForma 2.1 peptidoform with every modification inline, and its mass with nine decimals; --mass applies to that mass.\n" ++
    "--format count writes one line: records, residues, sites (internal cleavage sites), and occurrences (spans written); with --mass, skipped (occurrences left out for B, J, X, or Z); with --ambiguity reject, rejected (records). Modifications other than fixed ones on residues anywhere add skipped, peptidoforms, modifiable (occurrences a variable modification may take), and most_forms (the most forms of one occurrence).\n" ++
    "tsv and fasta write peptides, not peptidoforms: they take fixed modifications on residues anywhere, and only with --mass, whose masses those modifications shift. Other modifications need forms or count.\n" ++
    "Rows come in input order, then by start, then by end; a peptide that occurs twice is written twice.\n" ++
    "Lowercase letters are read as uppercase; A-Z are literal residues, not wildcards.\n" ++
    "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
    "Output from a failed command may be partial and must be discarded.\n" ++
    "\n" ++
    "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
    "For --cut-after, --restrict blocks a cut when the residue after the bond is one of its residues; for --cut-before, when the cut residue itself, the one after the bond, is.\n" ++
    "--rule-file PATH reads a zpx.rule.v1 JSON rule: residue pockets, or contexts of several positions with exceptions. Regular expressions are not accepted.\n" ++
    "--definition PATH reads the rule and every digestion setting from one zpx.definition.v3 (or v2) JSON file; only --format may accompany it. Its decoys and identity fields, which zpx space reads, are checked against the rule and the modifications here too. A definition with variable or terminal modifications needs --format forms or count, and one with fixed modifications on residues needs a mass window for tsv or fasta.\n";
