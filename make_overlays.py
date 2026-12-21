"""Overlay the generated values on Supplementary Figures S5 and S6 (sources/DataSheet1.pdf).

For each figure: left, the figure as published; right, the same figure with
  - every dot whose matched coordinate replay.py reproduces circled in red,
  - the generated value drawn as a black + at the dot's own position on the other axis
    (Figure S5: y; Figure S6(A): x),
  - every extracted dot that is not reproduced circled in grey (none in these figures),
  - each reproduced group labelled with its stream positions and constants.

Writes overlays/figure_S5_overlay.png and overlays/figure_S6_overlay.png. Needs PyMuPDF, NumPy
and matplotlib. Run extract_figure_points.py and replay.py first (they write the points CSV,
axes.csv and compare.csv).
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "DataSheet1.pdf"
DOTS = HERE / "Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv"
OUT = HERE / "overlays"
ZOOM = 6  # render scale (pixels per pt)
TOL_PT = 0.01

# figure -> page, crop (pt), panels, matched axis per panel, title, group labels (panel, label, dots)
FIGURES = {
    "S5": (5, fitz.Rect(40, 460, 552, 670), {"S5A": "y", "S5B": "y"},
           "NumPy default_rng(47)",
           [("S5B", "draws 115-232\n0.03 + 0.13 z", None),
            ("S5A", "flow = Rj + (0.03 + 0.13 z)\nheld at 0.01 for 3 dots", None)]),
    "S6": (6, fitz.Rect(40, 66, 552, 278), {"S6A": "x"},
           "NumPy default_rng(59)",
           [("S6A", "draws 0-587\n0 + 0.055 z", (0, 588)),
            ("S6A", "draws 588-699\n1 + 0.055 z", (588, 700))]),
}
VARIABLE = {("S5A", "y"): "y: flow-derived non-blast fraction", ("S5B", "y"): "y: flow minus morphology",
            ("S6A", "x"): "x: group + jitter"}


def calibration(panel, axis):
    """value = a + b * pt from the labelled ticks in axes.csv; returns the inverse map value -> pt."""
    rows = [r for r in csv.DictReader(open(HERE / "axes.csv")) if r["panel"] == panel and r["axis"] == axis]
    b, a = np.polyfit([float(r["tick_pt"]) for r in rows], [float(r["tick_label"]) for r in rows], 1)
    return lambda v: (v - a) / b, abs(b)


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    dots = list(csv.DictReader(open(DOTS, encoding="utf-8")))
    cmp = {(r["panel"], r["dot"], r["variable"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    doc = fitz.open(PDF)
    for fig, (pno, clip, panels, gen_name, labels) in FIGURES.items():
        page = doc[pno - 1]
        img = render(page, clip)
        rep, other, plus = [], [], []
        maxdiff, n_dots, n_rep = 0.0, 0, 0
        by_panel = {}
        for panel, axis in panels.items():
            to_pt, slope = calibration(panel, axis)
            rows = [r for r in dots if r["panel"] == panel]
            by_panel[panel] = rows
            for r in rows:
                n_dots += 1
                c = cmp[(panel, r["dot"], VARIABLE[(panel, axis)])]
                x, y = float(r["x_pt"]), float(r["y_pt"])
                g = to_pt(float(c["generated"]))
                diff = float(c["published"]) - float(c["generated"])
                if abs(diff) <= TOL_PT * slope:
                    rep.append((x, y))
                    n_rep += 1
                    maxdiff = max(maxdiff, abs(diff))
                    plus.append((x, g) if axis == "y" else (g, y))
                else:
                    other.append((x, y))
        small = fig == "S6"
        w_in = 7.0
        h_in = w_in * clip.height / clip.width + 0.9
        f, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=220)
        for ax in axes:
            ax.imshow(img, extent=[clip.x0, clip.x1, clip.y1, clip.y0], interpolation="lanczos")
            ax.set_xlim(clip.x0, clip.x1)
            ax.set_ylim(clip.y1, clip.y0)
            ax.axis("off")
        axes[0].set_title(f"Figure {fig} as published", fontsize=10)
        if fig == "S5":
            title = (f"Figure S5: {n_rep} of {n_dots} dot heights reproduced by {gen_name}\n"
                     "(B: the differences; A: plotted Rj + the same differences)")
        else:
            title = f"Figure S6(A): {n_rep} of {n_dots} dots' x positions reproduced by {gen_name}"
        axes[1].set_title(title, fontsize=10)
        ax = axes[1]
        if other:
            ax.scatter(*zip(*other), s=4 if small else 22, facecolors="none", edgecolors="0.55", linewidths=0.4)
        ax.scatter(*zip(*rep), s=4 if small else 22, facecolors="none", edgecolors="#d62728",
                   linewidths=0.3 if small else 0.7)
        ax.scatter(*zip(*plus), s=2 if small else 12, marker="+", color="black", linewidths=0.25 if small else 0.6)
        for panel, label, span in labels:
            rows = by_panel[panel] if span is None else by_panel[panel][span[0]:span[1]]
            xs = [float(r["x_pt"]) for r in rows]
            ys = [float(r["y_pt"]) for r in rows]
            if fig == "S6":
                pos, va = (np.mean(xs), min(ys) - 4), "bottom"
            elif panel == "S5B":
                pos, va = (np.mean(xs) - 55, min(ys) - 2), "top"
            else:
                pos, va = (min(xs) + 30, min(ys) + 4), "top"
            ax.annotate(label, pos, ha="center", va=va, fontsize=5, color="#d62728",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#d62728", lw=0.4, alpha=0.9))
        handles = [
            Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published dot, reproduced"),
            Line2D([], [], ls="", marker="+", color="black", label="generated value"),
            Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced"),
        ]
        f.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
        f.text(0.5, 0.085, f"largest |published - generated| in this figure: {maxdiff:.1e} axis units "
               f"(tolerance {TOL_PT} pt on the page)", ha="center", fontsize=7, color="0.3")
        f.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.14, wspace=0.03)
        f.savefig(OUT / f"figure_{fig}_overlay.png")
        plt.close(f)
        print(f"Figure {fig}: {n_rep} of {n_dots} dots reproduced, largest |diff| {maxdiff:.2e}")
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
