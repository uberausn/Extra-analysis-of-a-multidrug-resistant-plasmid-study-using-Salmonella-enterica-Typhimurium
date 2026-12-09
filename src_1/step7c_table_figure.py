"""Render the Results 3 measurement table as a standalone figure.

The rows are the grouped table printed below Results 3 in
docs/arcA_structural_evidence.pdf: one row per mutated position, with
substitutions at the same position collapsed onto one line.  Every value
is reproduced verbatim from results/tables/mutation_structural_measurements.csv
(see check_against_csv() at the bottom, which re-reads the CSV and fails
loudly if any distance or RSA printed here has drifted).

Output: results/figures/results3_table.png
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[1]
CSV_PATH = ROOT / "results" / "tables" / "mutation_structural_measurements.csv"
OUT_PATH = ROOT / "results" / "figures" / "results3_table.png"

TNR_DIR = Path("/System/Library/Fonts/Supplemental")
TNR = {
    "regular": TNR_DIR / "Times New Roman.ttf",
    "bold": TNR_DIR / "Times New Roman Bold.ttf",
    "italic": TNR_DIR / "Times New Roman Italic.ttf",
}

INK = "#2C2C2A"
MUTED = "#5F5E5A"
RULE = "#3A3A38"
HAIRLINE = "#C9C7BF"

COLUMNS = [
    # (header, align, relative x of the column anchor)
    ("Mutation", "left", 0.000),
    ("Clones", "center", 0.300),
    ("SSE", "center", 0.390),
    ("Nearest landmark", "left", 0.480),
    ("Distance (Å)", "right", 0.830),
    ("RSA (%)", "right", 1.000),
]

# Rows exactly as printed below Results 3. The members list names the CSV
# labels collapsed into that row, used by check_against_csv().
ROWS = [
    ("M53I", "5", "β3", "D54 side chain", "3.63", "0.0", ["M53I"]),
    ("A66V / A66T", "5", "α3", "Y100", "8.87", "0.0", ["A66V", "A66T"]),
    ("G92S", "4", "α4", "Y100", "4.31", "0.0", ["G92S"]),
    ("P104L / P104S / P104Q", "6", "β5", "dimer partner", "7.56", "59.2",
     ["P104L", "P104S", "P104Q"]),
    ("E86K", "2", "α4", "dimer partner", "3.61", "44.0", ["E86K"]),
    ("D98N", "2", "β5", "dimer partner", "2.51", "16.7", ["D98N"]),
    ("D99E / D99N", "2", "β5", "dimer partner", "3.00", "6.7",
     ["D99E", "D99N"]),
    ("L50Q", "1", "β3", "dimer partner", "7.64", "0.6", ["L50Q"]),
    ("P58T", "1", "β3-α3 loop", "Mg$^{2+}$ site", "6.36", "43.1",
     ["P58T"]),
    ("Q72*", "1", "α3", "dimer partner", "10.46", "64.7", ["Q72*"]),
    ("D88N", "1", "α4", "Y100", "3.27", "6.1", ["D88N"]),
    ("R108C", "1", "α5", "dimer partner", "4.04", "53.3", ["R108C"]),
    ("P154L", "2", "DBD", "DNA contacts", "10.80", "47.0", ["P154L"]),
    ("H171D / H171R", "2", "DBD", "DNA contacts", "3.11", "9.0",
     ["H171D", "H171R"]),
    ("T224I", "1", "DBD", "DNA contacts", "0.00", "38.7", ["T224I"]),
]

# A hairline goes above this row index, where the receiver-domain block ends
# and the DNA-binding domain block begins.
DBD_SPLIT = 12

LANDMARK_COLUMN = {
    "D54 side chain": "dist_to_D54_sidechain",
    "Mg$^{2+}$ site": "dist_to_Mg",
    "Y100": "dist_to_switch_Y100",
    "dimer partner": "dist_to_dimer_partner",
    "DNA contacts": "dist_to_DNA_contacts",
}


def register_times() -> str:
    """Make Times New Roman the active serif family; fall back loudly."""
    missing = [k for k, p in TNR.items() if not p.exists()]
    if missing:
        sys.stderr.write(
            "WARNING: Times New Roman faces not found (%s); using the default "
            "serif face instead.\n" % ", ".join(missing)
        )
        return "serif"
    for path in TNR.values():
        font_manager.fontManager.addfont(str(path))
    name = font_manager.FontProperties(fname=str(TNR["regular"])).get_name()
    plt.rcParams["font.family"] = name
    # Times New Roman has no U+207A (superscript plus), so Mg(2+) is set with
    # mathtext instead -- pointed at the same face so it matches the rest.
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = name
    plt.rcParams["mathtext.it"] = "%s:italic" % name
    plt.rcParams["mathtext.bf"] = "%s:bold" % name
    plt.rcParams["mathtext.default"] = "regular"
    return name


def check_glyphs(text_values: list[str]) -> None:
    """Warn if any character in the table is absent from the regular face."""
    if not TNR["regular"].exists():
        return
    from matplotlib.ft2font import FT2Font

    font = FT2Font(str(TNR["regular"]))
    cmap = set(font.get_charmap().keys())
    wanted = {ord(c) for s in text_values for c in s if not c.isspace()}
    gaps = sorted(wanted - cmap)
    if gaps:
        sys.stderr.write(
            "WARNING: glyphs missing from Times New Roman: %s\n"
            % ", ".join("U+%04X (%s)" % (g, chr(g)) for g in gaps)
        )


def check_against_csv() -> None:
    """Re-read the CSV and assert every printed number still matches it."""
    if not CSV_PATH.exists():
        sys.stderr.write("WARNING: %s not found; skipping value check.\n" % CSV_PATH)
        return
    with CSV_PATH.open() as fh:
        by_label = {r["label"]: r for r in csv.DictReader(fh)}

    problems = []
    for label, clones, _sse, landmark, dist, rsa, members in ROWS:
        rows = [by_label.get(m) for m in members]
        if any(r is None for r in rows):
            problems.append("%s: not all of %s are in the CSV" % (label, members))
            continue
        total = sum(int(r["n_clones"]) for r in rows)
        if total != int(clones):
            problems.append(
                "%s: clone count %s, CSV sums to %d" % (label, clones, total)
            )
        col = LANDMARK_COLUMN[landmark]
        for r in rows:
            got = r[col]
            if got in ("", None):
                problems.append("%s: CSV has no %s" % (r["label"], col))
                continue
            if abs(float(got) - float(dist)) > 0.005:
                problems.append(
                    "%s: distance %s, CSV %s = %s" % (r["label"], dist, col, got)
                )
            rsa_col = "rsa_dbd" if r["domain"] == "DBD" else "rsa_monomer"
            if abs(float(r[rsa_col]) - float(rsa)) > 0.05:
                problems.append(
                    "%s: RSA %s, CSV %s = %s" % (r["label"], rsa, rsa_col, r[rsa_col])
                )
    if problems:
        raise SystemExit(
            "Table figure does not match the CSV:\n  " + "\n  ".join(problems)
        )
    print("value check: all %d rows match %s" % (len(ROWS), CSV_PATH.name))


def draw() -> None:
    register_times()
    check_glyphs([c[0] for c in COLUMNS] + [v for r in ROWS for v in r[:6]])

    n = len(ROWS)
    row_h = 0.345          # inches per body row
    head_h = 0.46          # inches for the header band
    pad_top, pad_bot = 0.20, 0.26
    fig_w = 10.2
    fig_h = pad_top + head_h + n * row_h + pad_bot

    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([0.035, 0.0, 0.93, 1.0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, fig_h)
    ax.axis("off")

    top = fig_h - pad_top
    head_base = top - head_h + 0.14      # baseline of the header text

    def x_of(rel: float, align: str) -> float:
        return rel

    # top rule
    ax.plot([0, 1], [top, top], color=RULE, lw=1.4, clip_on=False)

    for label, align, rel in COLUMNS:
        ax.text(x_of(rel, align), head_base, label, ha=align, va="baseline",
                fontsize=15.5, fontweight="bold", color=INK)

    head_rule_y = top - head_h
    ax.plot([0, 1], [head_rule_y, head_rule_y], color=RULE, lw=1.0, clip_on=False)

    for i, row in enumerate(ROWS):
        base = head_rule_y - (i + 1) * row_h + 0.115
        if i == DBD_SPLIT:
            y = head_rule_y - i * row_h
            ax.plot([0, 1], [y, y], color=HAIRLINE, lw=0.8, clip_on=False)
        for j, (_, align, rel) in enumerate(COLUMNS):
            value = row[j]
            colour = INK if j in (0, 4) else MUTED
            weight = "bold" if j == 0 else "normal"
            ax.text(x_of(rel, align), base, value, ha=align, va="baseline",
                    fontsize=14.5, color=colour, fontweight=weight)

    bottom = head_rule_y - n * row_h
    ax.plot([0, 1], [bottom, bottom], color=RULE, lw=1.4, clip_on=False)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PATH, dpi=220, facecolor="white")
    plt.close(fig)
    print("wrote %s" % OUT_PATH)


if __name__ == "__main__":
    check_against_csv()
    draw()
