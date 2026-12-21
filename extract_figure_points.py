"""Read the plotted dots of Figures S5 and S6(A) out of the Supplementary Material PDF and convert
them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the Supplementary Material saved as
sources/DataSheet1.pdf (open access, not redistributed with this repository; download link in
README.md). Writes the two CSV files that every other script of this repository reads:

  axes.csv     every labelled tick mark used for the calibration (page, panel, axis, PDF coordinate, label)
  <name>.csv   one row per plotted dot: figure panel, dot number (PDF drawing order), PDF x and y (pt)
               and the two coordinates read off the axes
  lines.csv    the reference lines drawn in each panel (least-squares and identity lines, bias and
               limit lines, medians and whiskers) and the boxes of the box plot, in pt and axis units

How it works: the figures are Matplotlib vector graphics. Every dot is a filled circle (eight
Bezier curves); its centre is the centre of its bounding box. Each axis is calibrated from its
labelled tick marks (a 1.55 pt tick line next to a numeric label; a negative label carries a
separate minus-sign bar to its left): value = a + b * coordinate, fitted by least squares over the
ticks, and the largest tick residual is printed. Dots are kept in the order in which the PDF draws
them, which is the order of the plotted arrays. For Figure S6(A) the x axis is categorical; its
two category ticks are given the values 0 (Hypergranular) and 1 (Microgranular), the positions
Matplotlib uses for them.

Run:  python extract_figure_points.py
"""

import csv
import re
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "DataSheet1.pdf"
OUT = HERE / "Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv"
AXES = HERE / "axes.csv"
LINES = HERE / "lines.csv"

# panel -> page, axes frame (x0, y0, x1, y1) in pt, x and y variable names
PANELS = {
    "S5A": (5, (69.08, 478.56, 281.51, 647.24), "Rj", "flow_non_blast_fraction"),
    "S5B": (5, (328.13, 478.56, 540.57, 647.24), "mean_of_two", "flow_minus_morphology"),
    "S6A": (6, (72.28, 87.01, 289.40, 257.90), "subtype_position", "Rj"),
}
CATEGORY_TICKS = {"S6A": {"Hypergranular": 0.0, "Microgranular": 1.0}}


def inside(x, y, box, pad=0.5):
    return box[0] - pad <= x <= box[2] + pad and box[1] - pad <= y <= box[3] + pad


def calibrate(page, panel, box):
    """Least-squares maps value = a + b * coordinate for the x and the y axis of one panel."""
    words = page.get_text("words")
    ticks_x, ticks_y, minus = [], [], []
    for d in page.get_drawings():
        r, ops = d["rect"], "".join(it[0] for it in d["items"])
        if ops == "l" and d.get("type") == "fs":
            if r.width == 0 and 1.4 < r.height < 1.7 and abs(r.y1 - box[3]) < 0.05 and box[0] - 0.1 <= r.x0 <= box[2] + 0.1:
                ticks_x.append(r.x0)
            if r.height == 0 and 1.4 < r.width < 1.7 and abs(r.x0 - box[0]) < 0.05 and box[1] - 0.1 <= r.y0 <= box[3] + 0.1:
                ticks_y.append(r.y0)
        if ops == "llll" and d.get("type") == "f" and 3 < r.width < 4.5 and r.height < 1:
            minus.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    num = re.compile(r"\d+(\.\d+)?")
    rows = []
    # x axis: label centred under the tick
    pts_x = []
    for t in ticks_x:
        if panel in CATEGORY_TICKS:
            lab = [w for w in words if w[4] in CATEGORY_TICKS[panel] and abs((w[0] + w[2]) / 2 - t) < 30 and w[1] > box[3] - 2]
            if lab:
                pts_x.append((t, CATEGORY_TICKS[panel][lab[0][4]]))
            continue
        lab = [w for w in words if num.fullmatch(w[4]) and abs((w[0] + w[2]) / 2 - t) < 2 and -2 < w[1] - box[3] < 8]
        if lab:
            pts_x.append((t, float(lab[0][4])))
    # y axis: label to the left, vertically centred on the tick; a minus bar left of it makes it negative
    pts_y = []
    for t in ticks_y:
        lab = [w for w in words if num.fullmatch(w[4]) and abs((w[1] + w[3]) / 2 - t) < 2 and box[0] - 16 < w[2] < box[0]]
        if lab:
            w = lab[0]
            sign = -1.0 if any(abs(my - (w[1] + w[3]) / 2) < 1.5 and w[0] - 6 < mx < w[0] for mx, my in minus) else 1.0
            pts_y.append((t, sign * float(w[4])))
    fits = {}
    for axis, pts in (("x", pts_x), ("y", pts_y)):
        c = np.array([p[0] for p in pts])
        v = np.array([p[1] for p in pts])
        b, a = np.polyfit(c, v, 1)
        fits[axis] = (a, b)
        print(f"Figure {panel}, {axis} axis: {len(pts)} labelled ticks, value = {a:.6f} + {b:.8f} * {axis}_pt, "
              f"largest tick residual {np.abs(a + b * c - v).max():.2e}")
        for cc, vv in pts:
            rows.append({"panel": panel, "axis": axis, "tick_pt": f"{cc:.3f}", "tick_label": f"{vv:g}"})
    return fits, rows


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the Supplementary Material (DataSheet1.pdf) there first")
    doc = fitz.open(str(PDF))
    out_rows, axes_rows, line_rows = [], [], []
    for panel, (pno, box, xname, yname) in PANELS.items():
        page = doc[pno - 1]
        fits, rows = calibrate(page, panel, box)
        axes_rows += [{"page": pno, **r} for r in rows]
        dots = []
        for d in page.get_drawings():
            r, ops = d["rect"], "".join(it[0] for it in d["items"])
            if d.get("type") in ("f", "fs") and ops == "c" * 8 and abs(r.width - r.height) < 0.05 and r.width < 4:
                x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
                if inside(x, y, box, pad=2.0):
                    dots.append((x, y))
        (ax, bx), (ay, by) = fits["x"], fits["y"]
        for i, (x, y) in enumerate(dots, 1):
            out_rows.append({"panel": panel, "dot": i, "x_pt": f"{x:.4f}", "y_pt": f"{y:.4f}",
                             "x_variable": xname, "x_value": f"{ax + bx * x:.6f}",
                             "y_variable": yname, "y_value": f"{ay + by * y:.6f}"})
        print(f"Figure {panel}: {len(dots)} dots")
        # reference lines drawn in the panel (fit lines, bias and limit lines, medians, whiskers) and
        # the filled boxes of a box plot; the axes frame and the short legend samples are left out
        for d in page.get_drawings():
            r, ops = d["rect"], "".join(it[0] for it in d["items"])
            if not inside(r.x0, r.y0, box, pad=2.0) or not inside(r.x1, r.y1, box, pad=2.0):
                continue
            frame = (r.width == 0 and abs(r.height - (box[3] - box[1])) < 0.1) or \
                    (r.height == 0 and abs(r.width - (box[2] - box[0])) < 0.1 and min(abs(r.y0 - box[1]), abs(r.y0 - box[3])) < 0.05)
            if d.get("type") == "s" and set(ops) == {"l"} and not frame and max(r.width, r.height) > 12:
                p0, p1 = d["items"][0][1], d["items"][-1][2]
                kind = "line"
            elif d.get("type") == "f" and ops == "llll" and r.width > 20:
                p0, p1 = fitz.Point(r.x0, r.y1), fitz.Point(r.x1, r.y0)
                kind = "box"
            else:
                continue
            line_rows.append({"panel": panel, "kind": kind, "color": "#%02x%02x%02x" % tuple(int(round(255 * c)) for c in (d.get("color") or d.get("fill"))),
                              "dashed": int(bool(d.get("dashes")) and d["dashes"].strip() not in ("[] 0", "")),
                              "x0_pt": f"{p0.x:.3f}", "y0_pt": f"{p0.y:.3f}", "x1_pt": f"{p1.x:.3f}", "y1_pt": f"{p1.y:.3f}",
                              "x0_value": f"{ax + bx * p0.x:.5f}", "y0_value": f"{ay + by * p0.y:.5f}",
                              "x1_value": f"{ax + bx * p1.x:.5f}", "y1_value": f"{ay + by * p1.y:.5f}"})
    with open(LINES, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(line_rows[0]))
        w.writeheader()
        w.writerows(line_rows)
    print(f"wrote {LINES.name}: {len(line_rows)} reference lines and boxes")
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(axes_rows[0]))
        w.writeheader()
        w.writerows(axes_rows)
    print(f"wrote {OUT.name}: {len(out_rows)} dots; wrote {AXES.name}")


if __name__ == "__main__":
    main()
