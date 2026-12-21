"""Consistency checks on the dots of Figures S5 and S6(A) that need no random-number generator.

Reads the points CSV, axes.csv and lines.csv written by extract_figure_points.py and recomputes the
statistics that the Supplementary Material states for these figures (caption of Figure S5,
caption of Figure S6, Table S8), and compares them with the lines drawn in the figures.

Run:  python checks.py
"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
POINTS = HERE / "Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv"

pts = list(csv.DictReader(open(POINTS, encoding="utf-8")))
col = lambda panel, k: np.array([float(r[k]) for r in pts if r["panel"] == panel])
rj, flow = col("S5A", "x_value"), col("S5A", "y_value")
mean2, diff = col("S5B", "x_value"), col("S5B", "y_value")
s6_rj = col("S6A", "y_value")
lines = list(csv.DictReader(open(HERE / "lines.csv")))
axes = list(csv.DictReader(open(HERE / "axes.csv")))
n = 0


def obs(text):
    global n
    n += 1
    print(f"{n}. {text}")


# 1. calibration
worst = 0.0
for p in ("S5A", "S5B", "S6A"):
    for a in ("x", "y"):
        rows = [r for r in axes if r["panel"] == p and r["axis"] == a]
        c = np.array([float(r["tick_pt"]) for r in rows])
        v = np.array([float(r["tick_label"]) for r in rows])
        b, a0 = np.polyfit(c, v, 1)
        worst = max(worst, np.abs(a0 + b * c - v).max())
obs(f"Axis calibration: {len(axes)} labelled ticks on 6 axes; the largest tick residual is {worst:.1e} axis units.")

# 2. the two panels of Figure S5 show the same 118 patients
obs(f"Figure S5: panel A has {len(rj)} dots and panel B {len(diff)}, drawn in the same order. "
    f"B's y equals A's y minus A's x to {np.abs(diff - (flow - rj)).max():.1e}, and B's x equals "
    f"their mean to {np.abs(mean2 - (flow + rj) / 2).max():.1e}.")

# 3. Bland-Altman statistics against the caption and the drawn lines
bias, sd = diff.mean(), diff.std(ddof=1)
lo, hi = bias - 1.96 * sd, bias + 1.96 * sd
hlines = sorted(float(r["y0_value"]) for r in lines if r["panel"] == "S5B" and r["y0_value"] == r["y1_value"])
obs(f"Figure S5(B) recomputed from the dots: bias {bias:+.4f}, SD {sd:.4f}, limits {lo:+.4f} to {hi:+.4f} "
    f"(caption and Table S8: bias +0.03, limits -0.23 to +0.29). The horizontal lines drawn in the panel "
    f"sit at {', '.join(f'{v:+.4f}' for v in hlines)}.")

# 4. Spearman and least-squares line of panel A
rho = stats.spearmanr(rj, flow).statistic
slope, icpt = np.polyfit(rj, flow, 1)
ls = [r for r in lines if r["panel"] == "S5A" and r["dashed"] == "0"][0]
obs(f"Figure S5(A): Spearman rho {rho:.4f} (caption: 0.80, n = 118); least squares flow = {icpt:.4f} + "
    f"{slope:.4f} Rj. The drawn solid line runs from ({float(ls['x0_value']):.3f}, {float(ls['y0_value']):.4f}) "
    f"to ({float(ls['x1_value']):.3f}, {float(ls['y1_value']):.4f}); the fit gives {icpt:.4f} and {icpt + slope:.4f}.")

# 5. the lower bound of the flow values
low = np.sort(flow)
obs(f"Figure S5(A): {int(np.sum(np.abs(flow - 0.01) < 1e-5))} flow values equal 0.0100 exactly "
    f"(dots {[int(i) + 1 for i in np.flatnonzero(np.abs(flow - 0.01) < 1e-5)]}); the next lowest is {low[3]:.4f}. "
    f"The highest flow value is {flow.max():.4f}; none is at 1.")

# 6. the Figure S5 patients are among the Figure S6(A) patients
hit = [np.flatnonzero(np.abs(s6_rj - v) < 2e-6) for v in rj]
n_found = sum(len(h) > 0 for h in hit)
hyper = sum(len(h) > 0 and h[0] < 588 for h in hit)
u, c = np.unique(np.round(s6_rj, 6), return_counts=True)
obs(f"All {n_found} of 118 Figure S5 Rj values equal one of the 700 Figure S6(A) Rj values (to 2e-6): "
    f"{hyper} in the hypergranular group and {n_found - hyper} in the microgranular group. "
    f"Figure S6(A) has {int(np.sum(c > 1))} repeated Rj value ({u[c > 1][0]:.6f}).")

# 7. Figure S6(A) statistics
h, m = s6_rj[:588], s6_rj[588:]
p = stats.mannwhitneyu(h, m).pvalue
obs(f"Figure S6(A) recomputed from the dots: medians {np.median(h):.4f} (hypergranular, n = {len(h)}) and "
    f"{np.median(m):.4f} (microgranular, n = {len(m)}); Mann-Whitney p = {p:.4f} "
    f"(caption: median 0.42 against 0.45, p = 0.75).")
boxes = [r for r in lines if r["panel"] == "S6A" and r["kind"] == "box"]
for name, g, b in zip(("hypergranular", "microgranular"), (h, m), boxes):
    q1, q3 = np.percentile(g, [25, 75])
    obs(f"Figure S6(A) {name} box: drawn from {float(b['y0_value']):.4f} to {float(b['y1_value']):.4f}; "
        f"quartiles of the dots {q1:.4f} and {q3:.4f}; dots range from {g.min():.4f} to {g.max():.4f}.")

# 8. horizontal spread of the Figure S6(A) dots
xs = col("S6A", "x_value")
for name, sl, c0 in (("hypergranular", slice(0, 588), 0.0), ("microgranular", slice(588, 700), 1.0)):
    j = xs[sl] - c0
    obs(f"Figure S6(A) {name}: horizontal offsets from the group position have mean {j.mean():+.4f} and "
        f"SD {j.std(ddof=1):.4f} axis units (one group = 1 unit), range {j.min():+.3f} to {j.max():+.3f}.")
