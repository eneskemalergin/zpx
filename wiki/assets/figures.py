"""Wiki schematics, light and dark, in the bench figures' theme.

    tools/venv/bin/python -I -B wiki/assets/figures.py [OUT_DIR]

Writes each figure to OUT_DIR (default: this directory) as the PNG the wiki
shows: 200 dpi on the theme's page color, 256 colors, no dithering. Titles and
legends belong to the wiki page, so the figures carry none of their own. Every
sequence, site, span, and decoy drawn here is what zpx writes for it. Bench
figures are not copied: the wiki links to them in the repository, so a bench
rerun updates it.
"""

import io
import sys
from pathlib import Path

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans"})

THEMES = {
    "light": dict(bg="#ffffff", ink="#1f2328", ink2="#59636e", muted="#818b98", grid="#d1d9e0",
                  cell="#d8dee4", blue="#4c8ff7", pale="#a9c8fb", faint="#d3e3fd", orange="#f7a41d", green="#2da44e", violet="#8250df"),
    "dark": dict(bg="#0d1117", ink="#f0f6fc", ink2="#9198a1", muted="#656c76", grid="#3d444d",
                 cell="#30363d", blue="#4c8ff7", pale="#2f5fa8", faint="#1f3f73", orange="#f7a41d", green="#3fb950", violet="#a371f7"),
}
MONO = "DejaVu Sans Mono"

# The wiki's example protein, and where trypsin cuts it: after K or R, unless P follows.
PROTEIN = "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR"
SITES = (4, 15, 21, 26)
# The bond after R at offset 9 is not a site: P follows.
BLOCKED = 9
BOUNDS = (0, *SITES, len(PROTEIN))


# The wiki's example protein, and where trypsin cuts it: after K or R, unless P follows.
PROTEIN = "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR"
SITES = (4, 15, 21, 26)
# The bond after R at offset 9 is not a site: P follows.
BLOCKED = 9
BOUNDS = (0, *SITES, len(PROTEIN))


def canvas(theme, width, height, xlim, ylim):
    t = THEMES[theme]
    fig, ax = plt.subplots(figsize=(width, height))
    fig.patch.set_facecolor(t["bg"])
    ax.set_facecolor(t["bg"])
    ax.axis("off")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    return t, fig, ax


def save(fig, out, stem, theme):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, facecolor=THEMES[theme]["bg"], bbox_inches="tight", pad_inches=0.15)
    image = Image.open(buf).convert("RGB").quantize(256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    image.save(out / f"{stem}-{theme}.png", format="png", optimize=True)
    plt.close(fig)


def label(ax, x, y, text, t, color=None, **kw):
    kw.setdefault("fontsize", 9)
    kw.setdefault("va", "center")
    ax.text(x, y, text, color=color or t["ink"], **kw)


def residues(ax, x0, y, sequence, t, marked="", height=0.8, hot=()):
    """One cell per residue, starting at x0. The letters in `marked` and the positions in `hot`
    take the accent color."""
    for i, letter in enumerate(sequence):
        accent = letter in marked or i in hot
        ax.add_patch(Rectangle((x0 + i + 0.05, y - height / 2), 0.9, height,
                               facecolor=t["orange"] if accent else t["cell"], edgecolor="none"))
        label(ax, x0 + i + 0.5, y, letter, t, color="#1f2328" if accent else t["ink"], ha="center",
              fontfamily=MONO, fontweight="bold", fontsize=8)


def span(ax, start, end, y, text, t, color, height=0.6, ink="#ffffff"):
    """A peptide from offset `start` to `end`, each of its letters under its own residue."""
    ax.add_patch(Rectangle((start + 0.05, y - height / 2), end - start - 0.1, height, facecolor=color, edgecolor="none"))
    for i, letter in enumerate(text):
        label(ax, start + i + 0.5, y, letter, t, color=ink, ha="center", fontfamily=MONO, fontsize=7.5)


def cut(ax, x, y0, y1, t, color=None):
    ax.plot([x, x], [y0, y1], color=color or t["orange"], linewidth=1.2, linestyle=(0, (3, 2)))


def offsets(ax, y, t):
    """A tick under every bond of the protein, and the offset of each cleavage site and each end."""
    for i in range(len(PROTEIN) + 1):
        site = i in SITES
        ax.plot([i, i], [y + 0.32, y + 0.14], color=t["orange"] if site else t["muted"], linewidth=1.8 if site else 0.8)
        if i in BOUNDS:
            label(ax, i, y - 0.1, str(i), t, color=t["orange"] if site else t["muted"], ha="center", fontfamily=MONO, fontsize=8)


def cleavage(out, theme):
    """The example protein, its cleavage sites, and its peptides by the sites left uncut inside."""
    t, fig, ax = canvas(theme, 7.6, 4.5, (-6.2, 37.5), (-4.5, 4.9))
    residues(ax, 0, 3.4, PROTEIN, t, hot=[site - 1 for site in SITES])
    offsets(ax, 2.55, t)
    label(ax, -6.2, 3.4, "protein", t, color=t["ink2"])
    label(ax, -6.2, 2.5, "offset", t, color=t["ink2"])
    ax.plot([BLOCKED, BLOCKED], [3.85, 4.15], color=t["muted"], linewidth=1.0)
    label(ax, BLOCKED, 4.5, "no cut: P follows R", t, color=t["ink2"], ha="center", fontsize=8.5)

    # Each row holds the peptides with that many sites inside: the dashed lines a bar crosses.
    # Peptides that overlap sit on separate lines of their row.
    rows = (
        (0, t["blue"], "#ffffff", ((0, 4, 1.3), (4, 15, 1.3), (15, 21, 1.3), (21, 26, 1.3), (26, 31, 1.3))),
        (1, t["pale"], t["ink"], ((0, 15, 0.1), (4, 21, -0.65), (15, 26, 0.1), (21, 31, -0.65))),
        (2, t["faint"], t["ink"], ((0, 21, -1.9), (4, 26, -2.65), (15, 31, -3.4))),
    )
    for missed, color, ink, spans in rows:
        middle = (spans[0][2] + spans[-1][2]) / 2 if missed != 1 else -0.275
        label(ax, -6.2, middle, str(missed), t, fontfamily=MONO, fontweight="bold", fontsize=13)
        label(ax, -4.9, middle, "missed", t, color=t["ink2"])
        for start, end, line in spans:
            span(ax, start, end, line, PROTEIN[start:end], t, color, ink=ink)
        label(ax, 32.0, middle, f"{len(spans)} peptides", t, color=t["ink2"])
    for site in SITES:
        cut(ax, site, -3.95, 1.95, t)
    save(fig, out, "cleavage", theme)


def end_mark(ax, x, y, t, free):
    """The end of a span: a solid dot at a cleavage site or protein end, a ring at a free end."""
    ax.plot([x], [y], marker="o", markersize=6, markerfacecolor=t["bg"] if free else t["ink"],
            markeredgecolor=t["ink"], markeredgewidth=1.3, linestyle="none", zorder=5)


def specificity(out, theme):
    """Which spans each specificity admits: both ends, at least one end, or no end at a site."""
    t, fig, ax = canvas(theme, 7.6, 3.7, (-4.6, 45.5), (-3.2, 4.1))
    residues(ax, 0, 3.4, PROTEIN, t)
    for x in BOUNDS:
        cut(ax, x, -2.9, 2.9, t, color=t["orange"] if x in SITES else t["muted"])
    rows = (
        ("full", 1.9, t["blue"], ((0, 4), (4, 15), (15, 21), (21, 26), (26, 31)), "both ends at a site\nor a protein end"),
        ("semi", 0.0, t["green"], ((4, 10), (17, 21)), "at least one end at a site\nor a protein end"),
        ("none", -1.9, t["violet"], ((6, 13), (23, 29)), "any stretch of the protein"),
    )
    for name, y, color, spans, note in rows:
        label(ax, -4.6, y, name, t, fontfamily=MONO, fontweight="bold", fontsize=10)
        for i, (start, end) in enumerate(spans):
            # Neighboring spans sit on alternate lines, so each shows its own two ends.
            line = y + (0.36 if i % 2 == 0 else -0.36)
            ax.plot([start, end], [line, line], color=color, linewidth=5.5, solid_capstyle="butt", zorder=3)
            for x in (start, end):
                end_mark(ax, x, line, t, free=x not in BOUNDS)
        label(ax, 32.3, y, note, t, color=t["ink2"], linespacing=1.15)
    end_mark(ax, 32.8, -2.95, t, free=False)
    label(ax, 33.6, -2.95, "site or end", t, color=t["muted"], fontsize=8)
    end_mark(ax, 40.3, -2.95, t, free=True)
    label(ax, 41.1, -2.95, "free", t, color=t["muted"], fontsize=8)
    save(fig, out, "specificity", theme)


# Residues 1 to 81 of influenza A matrix protein 1 (UniProt P03485). GILGFVFTL, offsets 57 to 66, is
# the peptide HLA-A*02:01 presents; trypsin cuts at 47 and 57, before it, and at 72, after it.
MATRIX = "MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGFVFTLTVPSERGLQRRRFVQ"
EPITOPE = (57, 66)


def hla_windows(out, theme):
    """Trypsin's two peptides around an HLA peptide, and fifteen windows of nine residues around it."""
    t, fig, ax = canvas(theme, 7.6, 4.1, (39.5, 75.5), (-7.6, 3.4))
    first, last = 47, 75
    residues(ax, first, 2.5, MATRIX[first:last], t, marked="KR")
    for x in (47, 57, 72):
        cut(ax, x, -7.3, 2.0, t)
    label(ax, 39.5, 1.2, "trypsin", t, fontfamily=MONO, fontweight="bold", fontsize=10)
    for start, end in ((47, 57), (57, 72)):
        ax.plot([start + 0.08, end - 0.08], [1.2, 1.2], color=t["blue"], linewidth=5.5, solid_capstyle="butt", zorder=3)
    label(ax, 39.5, -3.2, "none,\nlength 9", t, fontfamily=MONO, fontweight="bold", fontsize=10, linespacing=1.3)
    starts = range(50, 65)
    for row, start in enumerate(starts):
        hit = start == EPITOPE[0]
        y = 0.1 - 0.5 * row
        ax.plot([start + 0.08, start + 8.92], [y, y], color=t["orange"] if hit else t["pale"], linewidth=5.5 if hit else 3.5, solid_capstyle="butt", zorder=3)
        if hit:
            label(ax, start + 9.4, y, "GILGFVFTL", t, fontfamily=MONO, fontweight="bold", fontsize=9)
    save(fig, out, "hla-windows", theme)


def decoy_methods(out, theme):
    """The example protein and the decoy each method makes of it, trypsin's cleavage residues marked."""
    t, fig, ax = canvas(theme, 7.6, 3.2, (-10.6, 31.4), (-4.95, 1.2))
    rows = (
        ("target", PROTEIN),
        ("reverse", "RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM"),
        ("reverse-switch", "RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM"),
        ("pseudo-reverse", "GSMKVYEAPRCEDLKLNMTQRFSWGKRTLDA"),
        ("shuffle", "FKAMCLDDWRTGPLAMNKREERSLKQSGYTV"),
    )
    for i, (name, sequence) in enumerate(rows):
        y = 0.6 - i * 1.15 - (0.35 if i else 0)
        label(ax, -10.6, y, name, t, color=t["ink"] if i else t["ink2"], fontfamily=MONO if i else None,
              fontweight="bold" if i else None, fontsize=9.5)
        residues(ax, 0, y, sequence, t, marked="KR")
    ax.plot([-10.6, 31.0], [0.02, 0.02], color=t["grid"], linewidth=1.0)
    save(fig, out, "decoy-methods", theme)


def trypsin_variants(out, theme):
    """Which bonds each trypsin profile cuts: six contexts where the profiles differ or agree."""
    t, fig, ax = canvas(theme, 7.6, 3.6, (-13.9, 25.5), (-6.9, 2.6))
    # A context is the residues around one bond; the bar is the bond in question.
    contexts = (("K", "A"), ("R", "P"), ("WK", "P"), ("MR", "P"), ("CK", "D"), ("X", "A"))
    profiles = (
        ("trypsin", (1, 0, 1, 1, 1, 0)),
        ("trypsin-with-exceptions", (1, 0, 1, 1, 0, 0)),
        ("trypsin-low", (1, 0, 0, 0, 1, 0)),
        ("trypsin-no-proline", (1, 1, 1, 1, 1, 0)),
        ("trypsin-with-x", (1, 0, 0, 0, 1, 1)),
    )
    step = 4.0
    for column, (before, after) in enumerate(contexts):
        x = column * step + 2.0
        label(ax, x - 0.25, 1.9, before, t, ha="right", fontfamily=MONO, fontweight="bold", fontsize=10)
        ax.plot([x, x], [1.45, 2.35], color=t["orange"], linewidth=1.8)
        label(ax, x + 0.25, 1.9, after, t, ha="left", fontfamily=MONO, fontweight="bold", fontsize=10)
    ax.plot([-13.5, 23.5], [1.05, 1.05], color=t["grid"], linewidth=1.0)
    for row, (name, cuts) in enumerate(profiles):
        y = 0.2 - row * 1.25
        label(ax, -13.5, y, name, t, fontfamily=MONO, fontsize=9)
        for column, cut_here in enumerate(cuts):
            x = column * step + 2.0
            ax.plot([x], [y], marker="o", markersize=11 if cut_here else 6,
                    markerfacecolor=t["orange"] if cut_here else t["bg"],
                    markeredgecolor=t["orange"] if cut_here else t["muted"], markeredgewidth=1.3, linestyle="none")
    ax.plot([-13.1], [-6.4], marker="o", markersize=9, markerfacecolor=t["orange"], markeredgecolor=t["orange"], linestyle="none")
    label(ax, -12.3, -6.4, "cuts the bond", t, color=t["muted"], fontsize=8)
    ax.plot([-5.6], [-6.4], marker="o", markersize=6, markerfacecolor=t["bg"], markeredgecolor=t["muted"], markeredgewidth=1.3, linestyle="none")
    label(ax, -4.9, -6.4, "leaves it whole", t, color=t["muted"], fontsize=8)
    save(fig, out, "trypsin-variants", theme)


def peptidoforms(out, theme):
    """The slots of one peptide, the variable modifications that fit them, and every form with at
    most two of them, in the order zpx writes them, each with its mass."""
    t, fig, ax = canvas(theme, 7.6, 5.6, (-1.2, 23.5), (-15.4, 4.2))
    peptide = "QTMNLR"
    # Slot 0 is the N-terminal group, slots 1 to 6 the residues, slot 7 the C-terminal group.
    edges = [0.0, 2.6] + [2.6 + i for i in range(1, 7)] + [11.2]
    names = ["N-term", *peptide, "C-term"]
    fits = {0: "Acetyl", 1: "Gln->pyro-Glu", 2: "Phospho", 3: "Oxidation"}
    forms = (
        ((), "761.385408166"), ((0,), "803.395972849"), ((0, 1), "786.369423749"), ((0, 2), "883.362303736"),
        ((0, 3), "819.390887468"), ((1,), "744.358859066"), ((1, 2), "824.325189953"), ((1, 3), "760.353773685"),
        ((2,), "841.351739053"), ((2, 3), "857.346653672"), ((3,), "777.380322785"),
    )

    def row(y, marked, height=0.8, text=True):
        for slot, name in enumerate(names):
            x0, x1 = edges[slot], edges[slot + 1]
            hot = slot in marked
            terminal = slot in (0, 7)
            ax.add_patch(Rectangle((x0 + 0.05, y - height / 2), x1 - x0 - 0.1, height,
                                   facecolor=t["orange"] if hot else t["cell"], edgecolor="none"))
            if text:
                label(ax, (x0 + x1) / 2, y, name, t, color="#1f2328" if hot else (t["ink2"] if terminal else t["ink"]),
                      ha="center", fontfamily=None if terminal else MONO, fontweight=None if terminal else "bold",
                      fontsize=7.5 if terminal else 9)

    # The peptide, and above each slot the variable modification that fits it.
    row(0.6, ())
    for slot, name in fits.items():
        x = (edges[slot] + edges[slot + 1]) / 2
        # Each name on its own level, to the right of its leader, so none runs into the next.
        top = 1.55 if slot == 0 else 3.75 - 0.6 * (slot - 1)
        ax.plot([x, x], [1.05, top], color=t["orange"], linewidth=1.0)
        label(ax, x + 0.25 if slot else x, top + (0.3 if slot == 0 else 0), name, t, color=t["ink"],
              ha="left" if slot else "center", fontsize=8)
    label(ax, 12.2, 0.6, "mass, Da", t, color=t["ink2"])
    ax.plot([-1.2, 22.8], [-0.35, -0.35], color=t["grid"], linewidth=1.0)

    for index, (marked, mass) in enumerate(forms):
        y = -1.4 - index * 1.2
        row(y, marked, height=0.72)
        label(ax, 12.2, y, mass, t, fontfamily=MONO, fontsize=8.5)
        label(ax, 18.6, y, f"{len(marked)} modified" if marked else "unmodified", t, color=t["muted"], fontsize=8)
    save(fig, out, "peptidoforms", theme)


def entrapment(out, theme):
    """The example protein and an entrapment protein made from it: each piece between cleavage
    sites is shuffled within itself, so the sites, the piece lengths, and the composition stay."""
    t, fig, ax = canvas(theme, 7.6, 2.3, (-8.4, 31.4), (-2.5, 2.2))
    rows = (("target", PROTEIN, 1.2), ("entrapment", "MSGKYLADRPEVECKQLMNTRGWFSKLATDR", -1.2))
    for name, sequence, y in rows:
        label(ax, -8.4, y, name, t, color=t["ink2"] if name == "target" else t["ink"], fontsize=9.5)
        for piece, (start, end) in enumerate(zip(BOUNDS[:-1], BOUNDS[1:])):
            for i in range(start, end):
                moved = sequence[i] != PROTEIN[i]
                ax.add_patch(Rectangle((i + 0.05, y - 0.4), 0.9, 0.8, edgecolor="none",
                                       facecolor=t["pale"] if piece % 2 == 0 else t["cell"]))
                label(ax, i + 0.5, y, sequence[i], t, color=t["ink"], ha="center", fontfamily=MONO,
                      fontweight="bold" if moved else None, fontsize=8)
    for site in SITES:
        cut(ax, site, -1.8, 1.8, t)
    for start, end in zip(BOUNDS[:-1], BOUNDS[1:]):
        label(ax, (start + end) / 2, 0.0, f"{end - start}", t, color=t["muted"], ha="center", fontfamily=MONO, fontsize=8)
    label(ax, -8.4, 0.0, "piece length", t, color=t["muted"], fontsize=8)
    save(fig, out, "entrapment", theme)


def search_space(out, theme):
    """Two proteins and their search space: each distinct target once, by mass, with its decoy."""
    t, fig, ax = canvas(theme, 7.6, 5.6, (-3.4, 30.5), (-11.6, 3.6))
    proteins = (("P1", "AGKTLDERSIEK", 2.7), ("P2", "GAKTLDERSLEK", 1.5))
    pieces = ((0, 3), (3, 8), (8, 12))
    for name, sequence, y in proteins:
        label(ax, -3.4, y, name, t, fontfamily=MONO, fontweight="bold", fontsize=9.5)
        for piece, (start, end) in enumerate(pieces):
            for i in range(start, end):
                # TLDER, the peptide both proteins hold.
                ax.add_patch(Rectangle((i + 0.05, y - 0.4), 0.9, 0.8, edgecolor="none",
                                       facecolor=t["pale"] if piece == 1 else t["cell"]))
                label(ax, i + 0.5, y, sequence[i], t, ha="center", fontfamily=MONO, fontweight="bold", fontsize=8)
    for site in (3, 8):
        cut(ax, site, 0.95, 3.25, t)
    label(ax, 13.2, 2.7, "6 peptide occurrences,", t, color=t["ink2"])
    label(ax, 13.2, 1.5, "5 distinct peptides", t, color=t["ink2"])
    ax.plot([-3.4, 29.5], [0.45, 0.45], color=t["grid"], linewidth=1.0)

    # The entries as zpx writes them: by mass, targets before decoys.
    entries = (
        ("target", "AGK", "274.164105196", ""), ("target", "GAK", "274.164105196", ""),
        ("decoy", "AGK", "274.164105196", "equals a target"), ("decoy", "GAK", "274.164105196", "equals a target"),
        ("target", "SIEK", "475.264213155", ""), ("target", "SLEK", "475.264213155", ""),
        ("decoy", "EISK", "475.264213155", ""), ("decoy", "ELSK", "475.264213155", ""),
        ("target", "TLDER", "632.312954249", "in 2 proteins"), ("decoy", "EDLTR", "632.312954249", ""),
    )
    pairs = ((0, 3, -2.2), (1, 2, -1.5), (4, 6, -2.2), (5, 7, -1.5), (8, 9, -1.5))

    def line(index):
        return -0.6 - index * 1.1

    for index, (role, peptide, mass, note) in enumerate(entries):
        y = line(index)
        target = role == "target"
        label(ax, -0.2, y, str(index), t, color=t["muted"], ha="right", fontfamily=MONO, fontsize=8.5)
        ax.add_patch(Rectangle((0.5, y - 0.36), 3.6, 0.72, edgecolor="none", facecolor=t["blue"] if target else t["cell"]))
        label(ax, 2.3, y, role, t, color="#ffffff" if target else t["ink2"], ha="center", fontsize=8)
        label(ax, 5.0, y, peptide, t, fontfamily=MONO, fontweight="bold" if target else None, fontsize=9)
        label(ax, 10.2, y, mass, t, color=t["ink2"], fontfamily=MONO, fontsize=8.5)
        if note:
            collision = note.startswith("equals")
            if collision:
                ax.plot([18.4], [y], marker="o", markersize=6, markerfacecolor=t["orange"], markeredgecolor=t["orange"], linestyle="none")
            label(ax, 19.0 if collision else 18.2, y, note, t, color=t["ink"] if collision else t["ink2"], fontsize=8.5)
    # A bracket joins each target to its decoy.
    for first, second, x in pairs:
        ax.plot([-0.9, x, x, -0.9], [line(first), line(first), line(second), line(second)], color=t["muted"], linewidth=1.0)
    save(fig, out, "search-space", theme)


def scratch_sort(out, theme):
    """How a job sorts more than its memory holds: fixed buffers become sorted runs on scratch
    disk, and the runs are merged."""
    t, fig, ax = canvas(theme, 7.6, 3.0, (0, 40), (-0.9, 10.2))
    colors = (t["blue"], t["orange"], t["green"], t["violet"])
    label(ax, 0, 9.6, "records, any order", t, fontweight="bold", fontsize=9)
    order = (2, 0, 3, 1, 0, 2, 1, 3, 3, 1, 0, 2, 1, 0, 2, 3)
    for i, key in enumerate(order):
        ax.add_patch(Rectangle((0, 8.3 - i * 0.52), 6.0, 0.36, facecolor=colors[key], edgecolor="none"))
    ax.annotate("", xy=(10.2, 4.4), xytext=(7.2, 4.4), arrowprops=dict(arrowstyle="-|>", color=t["ink2"], linewidth=1.1))

    label(ax, 11.4, 9.6, "sorted runs, 16 MiB each", t, fontweight="bold", fontsize=9)
    for run in range(4):
        y = 7.6 - run * 2.05
        ax.add_patch(Rectangle((11.4, y - 0.75), 11.6, 1.5, facecolor="none", edgecolor=t["grid"], linewidth=1.0))
        for key in range(4):
            ax.add_patch(Rectangle((11.9 + key * 2.75, y - 0.4), 2.35, 0.8, facecolor=colors[key], edgecolor="none"))
        label(ax, 23.6, y, f"run {run + 1}", t, color=t["ink2"], fontsize=8.5)
        ax.annotate("", xy=(29.4, 4.4), xytext=(26.6, y), arrowprops=dict(arrowstyle="-|>", color=t["muted"], linewidth=0.9))
    label(ax, 11.4, -0.5, "files in a scratch directory", t, color=t["muted"], fontsize=8.5)

    label(ax, 30.0, 9.6, "merged, up to 512 at once", t, fontweight="bold", fontsize=9)
    for i in range(16):
        ax.add_patch(Rectangle((30.0, 8.3 - i * 0.52), 8.6, 0.36, facecolor=colors[i // 4], edgecolor="none"))
    label(ax, 30.0, -0.5, "the bytes an in-memory sort gives", t, color=t["muted"], fontsize=8.5)
    save(fig, out, "scratch-sort", theme)


def mass_sum(out, theme):
    """A peptidoform's mass as a sum: each residue, one water, and each modification."""
    t, fig, ax = canvas(theme, 7.6, 3.9, (-0.5, 30), (-10.4, 1.3))
    parts = (
        ("Q", "residue", "128.058577502", False), ("T", "residue", "101.047678466", False),
        ("M", "residue", "131.040485084", False), ("N", "residue", "114.042927438", False),
        ("L", "residue", "113.084063974", False), ("R", "residue", "156.101111019", False),
        ("H2O", "one water, for the two ends", "18.010564683", False),
        ("Ox", "Oxidation, on the M", "15.994914619", True),
    )
    for i, (name, what, mass, hot) in enumerate(parts):
        y = 0.5 - i * 1.05
        wide = len(name) > 1
        ax.add_patch(Rectangle((0.0, y - 0.38), 2.4 if wide else 1.0, 0.76, edgecolor="none",
                               facecolor=t["orange"] if hot else (t["pale"] if wide else t["cell"])))
        label(ax, 1.2 if wide else 0.5, y, name, t, color="#1f2328" if hot else t["ink"], ha="center",
              fontfamily=MONO, fontweight="bold", fontsize=8.5)
        label(ax, 3.4, y, what, t, color=t["ink2"], fontsize=8.5)
        label(ax, 23.6, y, ("+ " if i else "  ") + mass.rjust(13), t, ha="right", fontfamily=MONO, fontsize=9)
    ax.plot([14.5, 23.6], [-7.45, -7.45], color=t["ink2"], linewidth=1.1)
    label(ax, 0.0, -8.3, "QTM[Oxidation]NLR", t, fontfamily=MONO, fontweight="bold", fontsize=9.5)
    label(ax, 23.6, -8.3, "= 777.380322785", t, ha="right", fontfamily=MONO, fontweight="bold", fontsize=9.5)
    label(ax, 24.4, -8.3, "Da", t, color=t["ink2"], fontsize=8.5)
    label(ax, 0.0, -9.6, "Every term is a whole number of nanodaltons, so the sum is exact.", t, color=t["muted"], fontsize=8.5)
    save(fig, out, "mass-sum", theme)


def messy_file(out, theme):
    """A database with five problems, each marked where zpx check reports it."""
    t, fig, ax = canvas(theme, 7.6, 3.6, (-2.2, 42), (-9.6, 0.9))
    lines = (
        "stray line before any header", ">P1 example protein", "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR",
        ">P2 has a digit", "MSGK1LDE", ">P1 same name again", "AAAK", ">rev_P3 looks like a decoy",
        "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR",
    )
    step = 0.52  # the width of one monospace character at this size
    marks = {  # line -> (first column, last column, color)
        0: (0, len(lines[0]), "orange"), 4: (4, 5, "orange"), 1: (1, 3, "blue"), 5: (1, 3, "blue"),
        2: (0, len(lines[2]), "violet"), 8: (0, len(lines[8]), "violet"), 7: (1, 5, "green"),
    }
    notes = {
        0: ("text before the first header", "orange"), 4: ("a digit in a sequence: line 5, column 5", "orange"),
        5: ("the identifier P1, again", "blue"), 8: ("the sequence of P1, again", "violet"),
        7: ("a decoy tag", "green"),
    }
    for i, text in enumerate(lines):
        y = -i * 1.0
        label(ax, -2.2, y, str(i + 1), t, color=t["muted"], fontfamily=MONO, fontsize=8)
        if i in marks:
            first, last, color = marks[i]
            ax.add_patch(Rectangle((first * step - 0.08, y - 0.4), (last - first) * step + 0.16, 0.8,
                                   facecolor=t[color], edgecolor="none", alpha=0.32))
        label(ax, 0, y, text, t, fontfamily=MONO, fontsize=8.6)
        if i in notes:
            note, color = notes[i]
            ax.plot([18.6], [y], marker="s", markersize=6, markerfacecolor=t[color], markeredgecolor=t[color], linestyle="none")
            label(ax, 19.4, y, note, t, color=t["ink2"], fontsize=8.5)
    save(fig, out, "messy-file", theme)


def coordinates(out, theme):
    """A peptide's start and end: zero-based offsets, the end one past the last residue."""
    t, fig, ax = canvas(theme, 7.6, 2.5, (-5.5, 24), (-3.4, 2.6))
    first, last, start, end = 12, 24, 15, 21
    for i in range(first, last):
        inside = start <= i < end
        ax.add_patch(Rectangle((i - first + 0.05, 0.6), 0.9, 0.8, edgecolor="none", facecolor=t["blue"] if inside else t["cell"]))
        label(ax, i - first + 0.5, 1.0, PROTEIN[i], t, color="#ffffff" if inside else t["ink"], ha="center",
              fontfamily=MONO, fontweight="bold", fontsize=9)
    for i in range(first, last + 1):
        edge = i in (start, end)
        ax.plot([i - first, i - first], [0.5, 0.25], color=t["orange"] if edge else t["muted"], linewidth=2.0 if edge else 0.9)
        label(ax, i - first, -0.1, str(i), t, color=t["orange"] if edge else t["muted"], ha="center", fontfamily=MONO, fontsize=8)
    label(ax, -5.5, 1.0, "residues", t, color=t["ink2"])
    label(ax, -5.5, -0.1, "offsets", t, color=t["ink2"])
    ax.plot([start - first, start - first], [-0.5, -1.2], color=t["orange"], linewidth=1.0)
    label(ax, start - first, -1.6, "start = 15", t, ha="center", fontfamily=MONO, fontsize=8.5)
    ax.plot([end - first, end - first], [-0.5, -1.2], color=t["orange"], linewidth=1.0)
    label(ax, end - first, -1.6, "end = 21", t, ha="center", fontfamily=MONO, fontsize=8.5)
    label(ax, (start + end) / 2 - first, -2.7, "length = end - start = 6", t, color=t["ink2"], ha="center", fontsize=8.5)
    label(ax, 13.2, 1.0, "the first residue is at start;", t, color=t["ink2"], fontsize=8.5)
    label(ax, 13.2, -0.1, "end is one past the last", t, color=t["ink2"], fontsize=8.5)
    save(fig, out, "coordinates", theme)


def command_options(out, theme):
    """What each command takes: a database, a rule, modifications, a definition file, input roles,
    and scratch that can stay in memory."""
    t, fig, ax = canvas(theme, 7.6, 3.4, (-5.5, 27.5), (-7.6, 3.4))
    columns = ("database", "rule", "modifi-\ncations", "definition\nfile", "input\nroles", "--in-memory")
    commands = (
        ("digest", (1, 1, 1, 1, 0, 0)), ("rules", (1, 1, 0, 1, 0, 0)), ("mods", (0, 0, 1, 0, 0, 0)),
        ("decoy", (1, 1, 0, 1, 1, 1)), ("check", (1, 0, 0, 1, 1, 1)), ("space", (1, 1, 1, 1, 1, 1)),
    )
    step = 4.3
    for column, name in enumerate(columns):
        label(ax, column * step + 2.0, 2.3, name, t, color=t["ink2"], ha="center", fontsize=8.5, linespacing=1.1,
              fontfamily=MONO if name.startswith("--") else None)
    ax.plot([-5.5, 26.2], [1.2, 1.2], color=t["grid"], linewidth=1.0)
    for row, (name, takes) in enumerate(commands):
        y = 0.3 - row * 1.2
        label(ax, -5.5, y, name, t, fontfamily=MONO, fontweight="bold", fontsize=9.5)
        for column, yes in enumerate(takes):
            ax.plot([column * step + 2.0], [y], marker="o", markersize=10 if yes else 5,
                    markerfacecolor=t["blue"] if yes else t["bg"], markeredgecolor=t["blue"] if yes else t["muted"],
                    markeredgewidth=1.2, linestyle="none")
    save(fig, out, "command-options", theme)


FIGURES = (cleavage, specificity, hla_windows, decoy_methods, trypsin_variants, peptidoforms, entrapment, search_space,
           scratch_sort, mass_sum, messy_file, coordinates, command_options)


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    out.mkdir(parents=True, exist_ok=True)
    for figure in FIGURES:
        for theme in THEMES:
            figure(out, theme)


if __name__ == "__main__":
    main()
