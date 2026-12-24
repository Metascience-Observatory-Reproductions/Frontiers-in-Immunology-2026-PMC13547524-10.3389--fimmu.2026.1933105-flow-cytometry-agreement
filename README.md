# Reproducing data in "Multimodal AI reading of genetic complexity and residual marrow composition in acute promyelocytic leukemia" with a random number generator

**Summary**

- All 118 points of the Bland–Altman plot in Supplementary Figure S5(B) ("Flow minus morphology", the flow-cytometry fraction minus the residual hematopoiesis index R<sub>j</sub>) follow from 0.03 + 0.13·z, where z are consecutive normal draws 115–232 of NumPy `np.random.default_rng(47)`, taken right after `rng.choice(700, 118, replace=False)`. For 3 patients the flow value is held at 0.01 instead.
- The "flow-derived non-blast fraction" plotted in Figure S5(A) is therefore R<sub>j</sub> plus that generated difference for 115 patients and 0.01 for the other 3; the 118 R<sub>j</sub> values themselves are a subset of the 700 R<sub>j</sub> values of Figure S6(A), and the order in which `choice()` picks them matches the order of the patients in Figure S6(A) (118 of 118; at most 16 of 118 for 999 other seeds).
- The paper presents these values as "Routine diagnostic multiparameter flow cytometry, performed at diagnosis on the same aspirate", "retrievable for 118 patients" (Methods). It reports their agreement with R<sub>j</sub> (Spearman 0.80, bias +0.03, limits −0.23 to +0.29) in the Results, Supplementary Figure S5 and Table S8; recomputed from the dots, these statistics are reproduced.
- Separately, the horizontal positions of all 700 dots of Figure S6(A) equal group + 0.055·z from `np.random.default_rng(59)`. That is display jitter in a box plot; it is listed for completeness.

## Paper

Minjie Gao, Guifang Ouyang, Yangguang Liu, Shikun Chen. "Multimodal AI reading of genetic complexity and residual marrow composition in acute promyelocytic leukemia". *Frontiers in Immunology* 17 (2026): 1933105. DOI: [10.3389/fimmu.2026.1933105](https://doi.org/10.3389/fimmu.2026.1933105). Europe PMC: [PMC13547524](https://europepmc.org/article/PMC/PMC13547524).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the Supplementary Material, `DataSheet1.pdf`, from the article page (DOI link above, "Supplementary Material") or from the PMC Open Access copy, <https://pmc-oa-opendata.s3.amazonaws.com/PMC13547524.1/DataSheet1.pdf>. Page 5 holds Figure S5: panel (A) "R<sub>j</sub> against the flow-derived non-blast fraction" and panel (B) "Agreement between the two measurements" (118 dots each). Page 6 holds Figure S6(A) "R<sub>j</sub> by morphologic subtype" (700 dots). The values are the positions of the dots in these vector figures. `Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv` in this repository is a transcription of every dot (PDF coordinates and axis values), made by `extract_figure_points.py` from that PDF, so it can be checked against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.git
   cd Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's `default_rng` (PCG64) with `choice` and `standard_normal`; this repository was run with NumPy 2.1.3.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Figure S6(A) x: group + 0.055 * z, default_rng(59) draws 0-699
   Figure S5:     choice(700, 118, replace=False), then 0.03 + 0.13 * z, default_rng(47) draws 115-232
   tolerance: 0.01 pt on the page
     S6A x: 700 of 700 reproduced
     S5B y: 115 of 115 reproduced
     S5A y (Rj + difference): 118 of 118 reproduced
     S5B x ((Rj + flow) / 2): 118 of 118 reproduced
     S5B y held at 0.01: 3 of 3 reproduced
     Figure S5 rows whose flow value is held at 0.01: dots [17, 76, 89]
     picked patients consistent with the Figure S6(A) Rj values and their drawing order: 118 of 118
     the same check with choice() from seeds 0-999 other than 47: at most 16 of 118
     largest |published - generated|: 2.32e-06 (axis units)

   815 of 815 plotted coordinates equal to generator draws reproduced; 1054 of 1054 plotted coordinates reproduced in all.
   ```
   Success is the last line `815 of 815 plotted coordinates equal to generator draws reproduced; 1054 of 1054 plotted coordinates reproduced in all.` and exit status 0. It writes `compare.csv` (published, generated and diff for every compared coordinate).
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   rng = np.random.default_rng(47)
   picked = rng.choice(700, 118, replace=False)
   z = rng.standard_normal(118)
   print(np.round(0.03 + 0.13 * z[:5], 5))
   ```
   prints `[ 0.14486  0.05519  0.10122  0.30153 -0.0213 ]`. These are the heights of the first five dots that the PDF draws in Figure S5(B) ("Flow minus morphology"): 0.144857, 0.055192, 0.101223, 0.301533 and −0.021296 when read with the panel's tick marks (rows `S5B`, dots 1–5, of `Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv`).

## Dataset

Figure S5 compares the model's residual hematopoiesis index R<sub>j</sub> with a fraction measured by flow cytometry in 118 patients. The Methods say: "Routine diagnostic multiparameter flow cytometry, performed at diagnosis on the same aspirate, was retrievable for 118 patients; the panel used CD45 and side scatter for gating together with CD3, CD19, CD34, CD117, CD13, CD33, and myeloperoxidase". The Results report: "tracked the flow-derived non-blast fraction at a Spearman correlation of 0.80 (95% CI 0.72 to 0.86), with a Bland–Altman bias of +0.03 and limits of agreement of −0.23 to +0.29 ( Supplementary Figure 5 )". The caption (Supplementary Material, Figure S5): "Agreement between the residual hematopoiesis index and the flow-derived non-blast fraction in the 118 patients with retrievable routine diagnostic flow cytometry. (A) Scatter with the identity line and a least-squares fit; Spearman correlation 0.80 (95% CI 0.72 to 0.86). (B) Bland-Altman plot; bias +0.03 with limits of agreement from −0.23 to +0.29." Table S8 ("Diagnostic flow-cytometry subcohort") gives the same agreement figures.

Figure S6(A) caption (Supplementary Material): "The residual hematopoiesis index by morphologic subtype: median 0.42 in hypergranular against 0.45 in microgranular cases, Mann-Whitney p = 0.75."

Data availability (article): "The raw data supporting the conclusions of this article will be made available by the authors, without undue reservation." We found no statement that any of these values were simulated; the only seed mentioned is for the cross-validation partitions (Table S3: "five independent partitions, seeds fixed and recorded in the configuration files").

## Finding

```python
import numpy as np

# Figure S6(A): the 700 patients are drawn group by group (588 Hypergranular, then
# 112 Microgranular); each dot's horizontal position is its group plus a normal jitter.
rng = np.random.default_rng(59)
jitter = rng.standard_normal(700)
x_hypergranular = 0 + 0.055 * jitter[0:588]      # draws 0-587
x_microgranular = 1 + 0.055 * jitter[588:700]    # draws 588-699

# Figure S5: pick 118 of the 700 patients, then draw one difference per patient.
rng = np.random.default_rng(47)
picked = rng.choice(700, 118, replace=False)     # patient numbers, in this order
z = rng.standard_normal(118)                     # normal draws 115-232
difference = 0.03 + 0.13 * z

# Rj of the picked patients, i.e. Rj[picked]. Rj itself is not reproduced; these are
# the 118 values plotted on the x axis of Figure S5(A), in plotting order.
rj = np.array([
    0.554974, 0.711048, 0.222829, 0.414571, 0.545025, 0.571257, 0.288269, 0.722657, 0.188578,
    0.584125, 0.324811, 0.598239, 0.600325, 0.509177, 0.156122, 0.753252, 0.177741, 0.552091,
    0.303461, 0.654339, 0.326247, 0.744541, 0.268414, 0.724200, 0.319055, 0.689227, 0.448442,
    0.395123, 0.385192, 0.448098, 0.627107, 0.178942, 0.841584, 0.612385, 0.272112, 0.820959,
    0.558833, 0.612228, 0.679333, 0.454290, 0.536816, 0.720837, 0.168617, 0.332686, 0.320075,
    0.142292, 0.476873, 0.280712, 0.312388, 0.308881, 0.566132, 0.420537, 0.714857, 0.345924,
    0.592445, 0.730585, 0.346343, 0.368982, 0.352073, 0.590062, 0.500756, 0.293379, 0.431305,
    0.303497, 0.500586, 0.346107, 0.490707, 0.458634, 0.247678, 0.251141, 0.691035, 0.430230,
    0.439348, 0.675382, 0.438812, 0.062763, 0.593730, 0.507719, 0.382675, 0.573502, 0.538094,
    0.363685, 0.230059, 0.135895, 0.410351, 0.277078, 0.565004, 0.453512, 0.160759, 0.072379,
    0.437545, 0.337864, 0.302889, 0.520475, 0.521374, 0.110508, 0.648365, 0.617635, 0.513653,
    0.221827, 0.560366, 0.171121, 0.561759, 0.344121, 0.713731, 0.619845, 0.129479, 0.404043,
    0.597358, 0.576864, 0.629074, 0.276576, 0.347624, 0.159311, 0.590655, 0.542669, 0.708598,
    0.537783,
])

# Figure S5(A) y: the "flow-derived non-blast fraction", held at 0.01 from below
flow = np.maximum(rj + difference, 0.01)

# Figure S5(B): y is flow minus morphology, x is the mean of the two
flow_minus_morphology = flow - rj
mean_of_two = (rj + flow) / 2
```

- **Figure S5(B), y:** 0.03 + 0.13·z, z = standard normal draws 115–232 of `default_rng(47)`, one per dot in the order the PDF draws them. The preceding `choice(700, 118, replace=False)` uses exactly the generator output that puts the first difference at draw 115.
- **Figure S5(A), y:** R<sub>j</sub> + difference, with the result held at 0.01 for dots 17, 76 and 89 (their difference is then 0.01 − R<sub>j</sub>). No value reaches 1; the highest is 0.9762, so an upper bound, if any, is not visible.
- **Figure S5(B), x:** the mean of R<sub>j</sub> and the flow value, computed from the unrounded values.
- **R<sub>j</sub>** is not reproduced: the program takes the 118 values plotted on Figure S5(A)'s x axis. They are a subset of the 700 R<sub>j</sub> values plotted in Figure S6(A), and `replay.py` checks that the patient numbers returned by `choice()` fall in the same order as these patients appear in Figure S6(A).
- **Figure S6(A), x:** 0 + 0.055·z for the 588 Hypergranular dots (draws 0–587) and 1 + 0.055·z for the 112 Microgranular dots (draws 588–699) of `default_rng(59)`.
- The paper does not say that any flow-cytometry values were simulated.

Running and checking it: see "How to reproduce".

## Published vs generated values

From `compare.csv` (axis units read from the figure; tolerance 0.01 pt on the page; first and last rows of each block, and the three dots whose flow value is held at 0.01). All 1,054 rows are in `compare.csv`.

**Figure S5(B), "Flow minus morphology" (y axis)**

| dot | stream position | published | generated | diff |
|---|---|---|---|---|
| 1 | default_rng(47) draw 115 | 0.144857 | 0.144857 | 4.98e-07 |
| 2 | default_rng(47) draw 116 | 0.055192 | 0.055192 | 2.90e-07 |
| 3 | default_rng(47) draw 117 | 0.101223 | 0.101223 | -2.81e-07 |
| 17 | default_rng(47) draw 131 (flow held at 0.01) | -0.167741 | -0.167741 | 0 |
| 76 | default_rng(47) draw 190 (flow held at 0.01) | -0.052762 | -0.052763 | 1.00e-06 |
| 89 | default_rng(47) draw 203 (flow held at 0.01) | -0.150758 | -0.150759 | 1.00e-06 |
| 117 | default_rng(47) draw 231 | 0.104586 | 0.104585 | 5.88e-07 |
| 118 | default_rng(47) draw 232 | -0.151038 | -0.151039 | 1.36e-06 |

**Figure S6(A), horizontal position (x axis; 0 = Hypergranular, 1 = Microgranular)**

| dot | stream position | published | generated | diff |
|---|---|---|---|---|
| 1 | default_rng(59) draw 0 | -0.055385 | -0.055385 | -2.36e-07 |
| 2 | default_rng(59) draw 1 | 0.088128 | 0.088128 | -7.28e-08 |
| 587 | default_rng(59) draw 586 | -0.004283 | -0.004285 | 2.02e-06 |
| 588 | default_rng(59) draw 587 | -0.060544 | -0.060546 | 1.95e-06 |
| 589 | default_rng(59) draw 588 | 0.967901 | 0.967901 | -5.00e-07 |
| 590 | default_rng(59) draw 589 | 0.996997 | 0.996997 | -3.13e-07 |
| 699 | default_rng(59) draw 698 | 1.077160 | 1.077160 | -4.80e-07 |
| 700 | default_rng(59) draw 699 | 0.949672 | 0.949672 | -2.74e-07 |

## Figure overlays

Red ring: published dot whose matched coordinate `replay.py` reproduces; black +: the generated value, drawn at the dot's own position on the other axis; grey ring: a dot that is not reproduced (none here).

![Figure S5: 236 of 236 points reproduced](overlays/figure_S5_overlay.png)

Figure S5 of Gao et al. 2026 (CC BY 4.0), with markers added.

![Figure S6: 700 of 700 points reproduced](overlays/figure_S6_overlay.png)

Figure S6 of Gao et al. 2026 (CC BY 4.0), with markers added.

## Blocks by seed

Two seeds of NumPy's `default_rng` are involved.

| seed | generator | blocks | cells | draws used | where |
|---|---|---|---|---|---|
| 47 | NumPy `default_rng` (PCG64), `choice` then `standard_normal` | 1 | 115 (+3 held at 0.01) | normal draws 115-232 | Figure S5(B) y, dots 1-118 |
| 59 | NumPy `default_rng` (PCG64), `standard_normal` | 2 | 700 | 0-699 | Figure S6(A) x: Hypergranular dots 1-588 (draws 0-587), Microgranular dots 589-700 (draws 588-699) |
| total | | 3 | 815 | | |

The seed-47 block starts at normal draw 115 because `choice(700, 118, replace=False)` is called first on the same generator; its result, the 118 patient numbers, is consistent with the patients plotted. The seed-59 draws are used once, in plotting order, across both groups.

## Supporting observations

`python checks.py` (no generator needed) prints:

1. The axis calibration from 35 labelled ticks has a largest residual of 3.0e-06 axis units.
2. Figure S5(B)'s dots are Figure S5(A)'s dots: B's y = A's y − A's x (to 2.0e-06), B's x = their mean (to 1.0e-06).
3. Recomputed from the dots: bias +0.0315, SD 0.1311, limits −0.2254 to +0.2885, which round to the stated +0.03, −0.23 and +0.29; the bias and limit lines are drawn at +0.0316, −0.2254 and +0.2885.
4. Spearman ρ of Figure S5(A) = 0.8006 (stated 0.80); the least-squares fit 0.0497 + 0.9595·R<sub>j</sub> matches the drawn line (0.0497 at 0, 1.0092 at 1).
5. Three flow values equal exactly 0.0100 (dots 17, 76, 89); the next lowest is 0.0197.
6. All 118 Figure S5 R<sub>j</sub> values occur among the 700 of Figure S6(A) (103 hypergranular, 15 microgranular).
7. Figure S6(A) medians 0.4250 and 0.4459, Mann–Whitney p = 0.7533 (stated 0.42, 0.45, p = 0.75); the drawn boxes equal the quartiles of the dots (0.2754–0.5811 and 0.3037–0.5566).
8. The horizontal offsets in Figure S6(A) have SD 0.0534 and 0.0512 group widths.

So the summary statistics in the caption, Results and Table S8 are those of the plotted values, including the generated differences.

## Not explained

- The 700 R<sub>j</sub> values (Figure S6(A) y, and Figure S5(A) x) are not reproduced. A CPU `rngdetect screen` of the two Figure S6(A) groups in plotting order found no generator match (`screen/figure_S6A_Rj.csv` and its JSON). Their order in the figure is split by subtype, so a generator applied to all 700 in patient order would not appear as one run.
- Where the 0.01 lower bound comes from, and whether there is also an upper bound.
- The bootstrap interval of the Spearman correlation (0.72 to 0.86) and the within-subcohort association in Table S8 (Spearman 0.27) need values not plotted here (bootstrap draws, G<sub>j</sub>) and were not checked.

## Open checks

- The main article's figures (for example Figure 6B, the R<sub>j</sub> distribution, and Figure 8, G<sub>j</sub> against R<sub>j</sub>) are raster images in the article PDF and were not compared with Figure S6(A).
- No earlier version (preprint or thesis) was found or searched beyond the article record.

## Technical notes

- **Stream positions.** `default_rng` is PCG64; `standard_normal` uses NumPy's ziggurat method, which normally takes one 64-bit output per value. "Draw 115" means the 116th value of `default_rng(47).standard_normal()`. `choice(700, 118, replace=False)` consumes exactly the output that puts the next normal value there; `replay.py` checks this by calling it.
- **Tolerance.** The dots are read from the PDF's vector coordinates, which carry about four decimals in pt. A dot counts as reproduced when it lies within 0.01 pt of the generated position; the largest difference found is 2.3e-06 axis units (about 0.0003 pt).
- **The replay kit's "0 of N".** The kit in `rngdetect_replay_kit/` (section "Generator details" below) treats each page coordinate as a float32 value with a tolerance of about 1e-8 pt, finer than the PDF resolves, and fits page coordinates with unrounded constants. It therefore reports 0 values reproduced "at printed precision" while all of them fall within the screen's fit tolerance. Its blocks F1B1–F1B4 are the four runs of Figure S5(B) between the three held dots, and F2B1–F2B2 are the two groups of Figure S6(A). Its line on "NumPy's legacy polar method" does not apply to `default_rng`.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | DataSheet1.pdf [page 5], y 'p5-fam1' | `rng = np.random.default_rng(47)`, then `557.2757736451952 + -24.36453249301901 * rng.standard_normal(190)` | — | 132–189 | 0 of 57 |
| F1B2 | DataSheet1.pdf [page 5], y 'p5-fam1' | `rng = np.random.default_rng(47)`, then `557.2756685955142 + -24.36453014509158 * rng.standard_normal(233)` | — | 204–232 | 0 of 28 |
| F1B3 | DataSheet1.pdf [page 5], y 'p5-fam1' | `rng = np.random.default_rng(47)`, then `557.2757906673827 + -24.364529253680875 * rng.standard_normal(131)` | — | 115–130 | 0 of 15 |
| F1B4 | DataSheet1.pdf [page 5], y 'p5-fam1' | `rng = np.random.default_rng(47)`, then `557.275666555194 + -24.364527698571422 * rng.standard_normal(203)` | — | 191–202 | 0 of 12 |
| F2B1 | DataSheet1.pdf [page 6], x 'p6-fam0' | `rng = np.random.default_rng(59)`, then `rng.normal(126.55779542670746, 5.970828560543839, 588)` | — | 0–587 | 0 of 588 |
| F2B2 | DataSheet1.pdf [page 6], x 'p6-fam0' | `rng = np.random.default_rng(59)`, then `rng.normal(235.11827143681373, 5.970835033018084, 700)` | — | 588–699 | 0 of 110 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `Frontiers-in-Immunology-2026-PMC13547524-10.3389--fimmu.2026.1933105-flow-cytometry-agreement.csv` | every dot of Figures S5(A), S5(B) and S6(A): PDF coordinates and axis values |
| `axes.csv` | the labelled tick marks used to calibrate each axis |
| `lines.csv` | reference lines and boxes drawn in the panels (fit, bias, limits, medians, quartile boxes) |
| `extract_figure_points.py` | reads the dots, ticks and lines from `sources/DataSheet1.pdf` |
| `replay.py` | regenerates the coordinates with NumPy and writes `compare.csv` |
| `compare.csv` | published, generated and diff for every compared coordinate |
| `checks.py` | recomputes the stated statistics from the dots |
| `readme_tables.py` | prints the README's value and seed tables from `compare.csv` |
| `make_overlays.py`, `overlays/` | the two overlay figures |
| `screen/` | `rngdetect screen` input and output for the R<sub>j</sub> values |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declared that financial support was received for this work and/or its publication. This work was supported by The Zhejiang Province Leading Geese Plan (2025C02247(SD2))."
