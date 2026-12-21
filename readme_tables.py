"""Print the two tables of README.md ("Published vs generated values" and "Blocks by seed")
from compare.csv, so that they are not typed by hand. Run replay.py first.

Run:  python readme_tables.py
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))


def table(title, sel, show):
    print(f"\n{title}\n")
    print("| dot | stream position | published | generated | diff |")
    print("|---|---|---|---|---|")
    for i in show:
        r = sel[i]
        print(f"| {r['dot']} | {r['source']} | {float(r['published']):.6f} | {float(r['generated']):.6f} | {r['diff']} |")


s5 = [r for r in rows if r["variable"].startswith("y: flow minus")]
s6 = [r for r in rows if r["variable"].startswith("x: group")]
table("Figure S5(B), Flow minus morphology (y axis)", s5, [0, 1, 2, 16, 75, 88, 116, 117])
table("Figure S6(A), horizontal position (x axis; 0 = Hypergranular, 1 = Microgranular)", s6,
      [0, 1, 586, 587, 588, 589, 698, 699])

print("\nBlocks by seed\n")
print("| seed | generator | blocks | cells | draws used | where |")
print("|---|---|---|---|---|---|")
n47 = sum(1 for r in s5 if "held" not in r["source"])
print(f"| 47 | NumPy `default_rng` (PCG64), `choice` then `standard_normal` | 1 | {n47} (+3 held at 0.01) | "
      f"normal draws 115-232 | Figure S5(B) y, dots 1-118 |")
h = sum(1 for r in s6 if r["published"] and float(r["published"]) < 0.5)
print(f"| 59 | NumPy `default_rng` (PCG64), `standard_normal` | 2 | {len(s6)} | 0-699 | "
      f"Figure S6(A) x: Hypergranular dots 1-{h} (draws 0-{h - 1}), Microgranular dots {h + 1}-{len(s6)} "
      f"(draws {h}-{len(s6) - 1}) |")
print(f"| total | | 3 | {n47 + len(s6)} | | |")
