# Custom digest rules

Status: **Active** (last updated: 2026-10-12)

The private `digest` command reads bounded JSON rules with `--rule-file PATH`. Run these examples from the repository root after building `zig-out/bin/zpx` with Zig 0.16.0. The command and `zpx.rule.v1` format remain private and may change.

Inspect a rule without opening a FASTA input:

```bash
./zig-out/bin/zpx digest --explain --rule-file tests/data/digest-rule-context.json
```

Use it to digest a file:

```bash
./zig-out/bin/zpx digest tests/data/digest.fa \
    --rule-file tests/data/digest-rule-context.json \
    --missed 1 --length 2:40 --format tsv
```

Choose one of `--digest NAME`, `--rule-file PATH`, `--cut-after RESIDUES`, or `--cut-before RESIDUES`. `--restrict` belongs to the last two forms. `--missed`, `--length`, `--mass`, and `--format` control digestion and output independently of the selected rule. The examples below are also [test fixtures](../../tests/data/).

## Shared fields and behavior

Every rule requires `schema`, `name`, `kind`, `alphabet`, and `boundary`. Use the exact schema, alphabet, and boundary values shown below. `name` is a label of 1 through 128 bytes, without ASCII whitespace or control bytes.

FASTA input is normalized to uppercase ASCII A-Z. Residue letters in JSON must already be uppercase. Each letter represents itself: `X` matches a literal X and does not match every residue. A residue string contains at most 26 bytes; repeated letters are allowed. Unknown fields, duplicate JSON keys, and arbitrary regular expressions are rejected.

Rules select internal cut positions. Protein ends are implicit peptide boundaries, and empty peptides are never emitted. The command defaults to zero missed cleavages and a minimum length of one. Length bounds are inclusive. TSV coordinates are zero-based, half-open `[start, end)` offsets into normalized proteins.

## Residue sets

[Copy the pockets example](../../tests/data/digest-rule-pockets.json). It cuts after K or R except when the next residue is P:

```json
{
  "schema": "zpx.rule.v1",
  "name": "example-pockets",
  "kind": "pockets",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal",
  "direction": "after",
  "cut": "KR",
  "restrict": "P"
}
```

`cut` is required and nonempty. `restrict` is optional and defaults to the empty set. For `direction: "after"`, restriction checks the next residue. For `direction: "before"`, restriction checks the residue at which the cut is requested, so `cut: "DP", restrict: "P"` cuts only before D.

For `AKPAKAR`, this example produces the internal cut at position 5. The K followed by P is blocked; the terminal R adds no internal cut.

## Fixed contexts and exclusions

[Copy the context example](../../tests/data/digest-rule-context.json). This teaching rule cuts after K or R, blocks a following P, allows the K in WKP, and blocks the K in CKD:

```json
{
  "schema": "zpx.rule.v1",
  "name": "example-context",
  "kind": "context",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal",
  "accept": [
    {
      "before": ["KR"],
      "reject": [{"after": ["P"]}]
    },
    {
      "before": ["K", "W"],
      "after": ["P"]
    }
  ],
  "reject": [{"before": ["K", "C"], "after": ["D"]}]
}
```

`before` and `after` both list positions nearest to the cut first. For `WK|P`, use `before: ["K", "W"]` and `after: ["P"]`. Every listed position must exist and match. An omitted or empty array places no condition on that side.

An alternative's `reject` array vetoes only that alternative. Another matching alternative can still accept the cut, as WKP does here. The top-level `reject` array vetoes a cut accepted by any alternative. Rejection patterns cannot contain another `reject` field. An empty pattern `{}` matches every internal position, including when used as a rejection pattern.

Any position can use an include/exclude object instead of a residue string. For example, this value matches any A-Z residue except P:

```json
{"include": "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "exclude": "P"}
```

`include` is required and nonempty. `exclude` is optional. The resulting set may be empty, in which case that pattern cannot match.

Patterns may also set `anchor: "start"` to require their left context to begin at the protein start. This requires a nonempty `before` array. For example, `before: ["K", "M"], anchor: "start"` accepts the cut in `MK|A` but not `AMK|A`. The default anchor is `"none"`.

`CKDAKPAWKP` has one internal cut at position 9 under the complete example above.

## No cleavage

[Copy the no-cleavage example](../../tests/data/digest-rule-no-cleavage.json):

```json
{
  "schema": "zpx.rule.v1",
  "name": "example-no-cleavage",
  "kind": "no_cleavage",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal"
}
```

This emits each nonempty protein as one peptide if its length passes the requested bounds. It has no internal cut sites, regardless of `--missed`.

## Definition files

A `zpx.definition.v1` file holds the rule and every digestion setting, so one file reproduces a run. [Copy the definition example](../../tests/data/digest-definition.json):

```json
{
  "schema": "zpx.definition.v1",
  "rule": "trypsin",
  "specificity": "semi",
  "missed": 2,
  "length": {"min": 7, "max": 50},
  "initiator_met": true
}
```

A definition can also hold a mass window and fixed modifications, with the same meaning as the options:

```json
{
  "schema": "zpx.definition.v1",
  "rule": "trypsin",
  "missed": 2,
  "mass": {"min": 500, "max": 5000},
  "fixed_mods": {"C": 57.021464}
}
```

```bash
./zig-out/bin/zpx digest tests/data/digest.fa --definition tests/data/digest-definition.json
./zig-out/bin/zpx digest --explain --definition tests/data/digest-definition.json
```

`schema` and `rule` are required. `rule` is a profile name or an inline rule object in the `zpx.rule.v1` format above; there are no file references. The other fields are optional and default like the options: `specificity` is `full`, `semi`, or `none` (default `full`); `missed` defaults to 0 and is rejected with `none`; `length` has `min` (default 1) and `max` (default `null`, unbounded); `initiator_met` defaults to `false`; `mass` has `min` (default 0) and `max` (default `null`, unbounded) in daltons; `fixed_mods` maps residue letters to signed deltas in daltons and requires `mass`. Masses are read from the JSON text exactly, with at most nine decimal places. `--definition` excludes every rule and digestion option; only `--format` may accompany it. Errors inside an inline rule report paths such as `rule.accept[0].before`.

## Mass windows

`--mass MIN:MAX` keeps peptides whose neutral monoisotopic mass, the residues plus one water, lies in MIN to MAX daltons inclusive; an empty MAX is unbounded. Spans outside the window are never generated: for each start, the ends whose mass fits form one range, found by pointers that only move forward, so a narrow window costs little more than reading the input.

```bash
./zig-out/bin/zpx digest tests/data/digest.fa --digest trypsin --missed 2 \
    --mass 500:5000 --fixed-mods C:57.021464
```

Masses are integers in nanodaltons (1e-9 Da), so sums are exact and a peptide at a window's edge is always on the same side of it. Residue masses are summed from NIST monoisotopic element masses (H 1.00782503207, C 12, N 14.0030740048, O 15.99491461956, S 31.972071, Se 79.9165213) and rounded once; water is 18.010564684 Da. Decimal inputs are exact with at most nine places; more places are rejected rather than rounded.

- B, J, X, and Z have no mass. With `--mass`, a peptide containing one is left out.
- `--fixed-mods RESIDUES:DELTA[,RESIDUES:DELTA...]` adds DELTA daltons (signed) to each listed residue, for example `C:57.021464` or `ST:79.966331`. A residue takes at most one modification and must stay above zero. It requires `--mass`.
- Variable and terminal modifications are not applied. A search that adds them must widen the window by their largest and smallest total delta.
- A protein's total mass must stay below 2^64 nDa (about 1.8e10 Da); a heavier one fails as too large.

## Limits and errors

The command reads at most 1 MiB of JSON per rule or definition file, including whitespace. Context rules require 1 through 64 accepted alternatives and at most 128 patterns in total, counting accepted alternatives and every local and global rejection. Each pattern has at most eight positions on each side of the cut.

Syntax errors report one-based line and column numbers. Invalid fields report a path such as `accept[1].before[0].include`; array indices start at zero. Unknown keys containing punctuation or whitespace use JSON string brackets. The CLI quotes and escapes the complete path. Paths longer than 128 bytes are truncated and marked `(truncated)`. Semantic field errors do not report JSON source positions.

`--explain` prints the compiled rule, shared digestion settings, and source descriptions. Source descriptions identify the rule being used; they do not establish biological validity for a custom rule.
