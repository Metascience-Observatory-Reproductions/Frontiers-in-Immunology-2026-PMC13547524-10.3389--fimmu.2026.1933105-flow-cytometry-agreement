"""Regenerate the plotted coordinates of Supplementary Figures S5 and S6(A) with NumPy and compare
them with the dots read from the PDF (Frontiers-in-...-flow-cytometry-agreement.csv, written by
extract_figure_points.py).

  Figure S6(A), x positions of all 700 dots:   group + 0.055 * z,  z = default_rng(59).standard_normal(700)
  Figure S5(B), y ("Flow minus morphology"):   0.03 + 0.13 * z,    z = default_rng(47) after choice(700, 118)
  Figure S5(A), y (flow-derived fraction):     Rj + that difference, held at 0.01 when it would go lower
  Figure S5(B), x (mean of the two):           (Rj + flow) / 2

Rj (the x of Figure S5(A)) is not generated here: it is taken from the figure itself. A plotted
coordinate counts as reproduced when it lies within 0.01 pt of the generated one on the page, the
resolution of the PDF's vector coordinates (the tolerance is converted to axis units with the
axis calibration in axes.csv). Writes compare.csv; exits non-zero on any mismatch.

Run:  python replay.py
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POINTS = HERE / "Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv"
TOL_PT = 0.01


def axis_slope(panel, axis):
    """Axis units per pt, from the labelled ticks in axes.csv."""
    rows = [r for r in csv.DictReader(open(HERE / "axes.csv")) if r["panel"] == panel and r["axis"] == axis]
    c = np.array([float(r["tick_pt"]) for r in rows])
    v = np.array([float(r["tick_label"]) for r in rows])
    return abs(np.polyfit(c, v, 1)[0])


pts = list(csv.DictReader(open(POINTS, encoding="utf-8")))
S5A = [r for r in pts if r["panel"] == "S5A"]
S5B = [r for r in pts if r["panel"] == "S5B"]
S6A = [r for r in pts if r["panel"] == "S6A"]
assert (len(S5A), len(S5B), len(S6A)) == (118, 118, 700)

# ---- the generator -------------------------------------------------------------------------
# Figure S6(A): horizontal position of each dot = its group (0 Hypergranular, 1 Microgranular) + jitter
rng = np.random.default_rng(59)
jitter = rng.standard_normal(700)
group = np.array([0.0] * 588 + [1.0] * 112)
s6_x = group + 0.055 * jitter

# Figure S5: 118 of the 700 patients are picked, then a normal difference is drawn for each
rng = np.random.default_rng(47)
picked = rng.choice(700, 118, replace=False)        # uses stream positions 0-114 of the normal draws
z = rng.standard_normal(118)                        # stream positions 115-232
difference = 0.03 + 0.13 * z

# ---- compare -------------------------------------------------------------------------------
out, tally = [], {}


def compare(panel, dot, variable, source, published, generated, tol, key):
    d = published - generated
    ok = abs(d) <= tol
    t = tally.setdefault(key, [0, 0])
    t[0] += ok
    t[1] += 1
    out.append({"panel": panel, "dot": dot, "variable": variable, "source": source,
                "published": f"{published:.6f}", "generated": repr(float(generated)),
                "diff": "0" if d == 0 else f"{d:.2e}"})
    return ok


tol = {(p, a): TOL_PT * axis_slope(p, a) for p in ("S5A", "S5B", "S6A") for a in ("x", "y")}

for i, r in enumerate(S6A):
    compare("S6A", r["dot"], "x: group + jitter", f"default_rng(59) draw {i}",
            float(r["x_value"]), s6_x[i], tol[("S6A", "x")], "S6A x")

floor_rows = []
for i in range(118):
    rj = float(S5A[i]["x_value"])                    # Rj as plotted (not generated)
    flow = rj + difference[i]
    held = flow < 0.01
    if held:
        flow = 0.01
        floor_rows.append(i)
    gen_diff = flow - rj
    src = f"default_rng(47) draw {115 + i}" + (" (flow held at 0.01)" if held else "")
    compare("S5B", S5B[i]["dot"], "y: flow minus morphology", src, float(S5B[i]["y_value"]), gen_diff,
            tol[("S5B", "y")], "S5B y held at 0.01" if held else "S5B y")
    compare("S5A", S5A[i]["dot"], "y: flow-derived non-blast fraction", src + "; Rj + difference",
            float(S5A[i]["y_value"]), flow, tol[("S5A", "y")], "S5A y (Rj + difference)")
    compare("S5B", S5B[i]["dot"], "x: mean of the two", src + "; (Rj + flow) / 2",
            float(S5B[i]["x_value"]), (rj + flow) / 2, tol[("S5B", "x")], "S5B x ((Rj + flow) / 2)")

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

# ---- the 118 picked patients are the 118 Rj values of Figure S5(A), in the order of choice() ----
# Figure S6(A) plots the 700 Rj values group by group, each group in patient order. Each picked
# patient number must therefore map to a Figure S6(A) dot whose Rj equals the Figure S5(A) Rj, and
# within each group a larger patient number must sit further right in the drawing order.
s6_rj = np.array([float(r["y_value"]) for r in S6A])
cands = [np.flatnonzero(np.abs(s6_rj - float(r["x_value"])) < 2e-6) for r in S5A]


def n_consistent(picked):
    last = {0: -1, 1: 587}
    n = 0
    for k in np.argsort(picked):
        ok = [c for c in cands[k] if c > last[int(c >= 588)]]
        if ok:
            last[int(ok[0] >= 588)] = ok[0]
            n += 1
    return n


consistent = n_consistent(picked)
# negative control: the same check with the patients picked by other seeds
control = max(n_consistent(np.random.default_rng(s).choice(700, 118, replace=False)) for s in range(1000) if s != 47)

print("Figure S6(A) x: group + 0.055 * z, default_rng(59) draws 0-699")
print("Figure S5:     choice(700, 118, replace=False), then 0.03 + 0.13 * z, default_rng(47) draws 115-232")
print(f"tolerance: {TOL_PT} pt on the page")
for key, (k_ok, k_n) in tally.items():
    print(f"  {key}: {k_ok} of {k_n} reproduced")
print(f"  Figure S5 rows whose flow value is held at 0.01: dots {[i + 1 for i in floor_rows]}")
print(f"  picked patients consistent with the Figure S6(A) Rj values and their drawing order: {consistent} of 118")
print(f"  the same check with choice() from seeds 0-999 other than 47: at most {control} of 118")
print(f"  largest |published - generated|: {max(abs(float(r['diff'])) for r in out):.2e} (axis units)")
gen = tally["S6A x"][0] + tally["S5B y"][0]
gen_n = tally["S6A x"][1] + tally["S5B y"][1]
ok_all = sum(t[0] for t in tally.values())
n_all = sum(t[1] for t in tally.values())
print(f"\n{gen} of {gen_n} plotted coordinates equal to generator draws reproduced; "
      f"{ok_all} of {n_all} plotted coordinates reproduced in all.")
sys.exit(0 if ok_all == n_all and consistent == 118 else 1)
