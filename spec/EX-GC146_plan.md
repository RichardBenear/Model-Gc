# EX-GC146 plan: the everpresent-Λ amplitude in 4D at lighter vacuum fields (EXPLORATORY)

**ABORTED by the PI 2026-12-13 16:07 UTC before any production run** ("I would like to abort this GC146. It is not worth the effort."; the PC run needed a CHOLMOD install that did not build). No records exist.

CVM, our construction. PI 2026-12-13 14:38 UTC: "doing the 4D lambda study would be a definitive test" (after
EX-GC144 and EX-GC145). **Not run.** Needs a go-ahead, a machine and a cap (options below). Driver
`src/exgc146_run.py`, scorer `src/exgc146_score.py`, separate recompute `src/exgc146_recompute.py` are frozen with
this commit. Claude: all roles.

## Question
EX-GC144 measured the CVM's everpresent-Λ amplitude α = 8πG σ_Γ ≈ 2.1 in 4D with the vacuum's fields at the cell
scale (s = 1), and α ∝ s^1.31 between s = 1 and 2 (box 4). EX-GC145 found in 3D that the amplitude falls faster as the
fields get lighter: α₃ ∝ s^2.1 over s = 0.25–1, because the noise falls faster than the vacuum energy. Carried to 4D
(continuum counting adds 0.5 to the exponent), that suggested α ≈ 0.015 at s ≈ 0.12–0.15. This study measures the 4D
exponent directly at lighter fields than before.

## What "definitive" can and cannot mean here (plain statement for the PI)
The 4D cost rises steeply with box size. Measured in the cloud, one sample with four masses takes ~40 s in box 4, ~370 s
in box 5 (2.5 GB), and box 6 had not finished after 50 minutes. Fields of mass s need a box of at least ~4/s cells to
avoid box effects (EX-GC145 H4). So **box 5 reaches s ≈ 0.7 cleanly and s = 0.5 only with box effects**. The value
s ≈ 0.13 itself is out of reach of this engine (box ~30, about a million events). This study therefore tests the
step that matters: does the 4D exponent steepen at lighter fields, as the 3D result predicts? If yes, the
extrapolation to s ≈ 0.13 rests on a measured 4D trend. If no, lighter fields are a weaker fix than EX-GC145
suggested.

## Design
- Same construction as EX-GC144: exactly N = L⁴ random events, Delaunay complex, PV-balanced Hodge Dirac–Kähler
  vacuum (masses s × (1.0, 1.3, 1.6, 1.9), weights (1, −2.4375, +1.9714, −0.5339)), Γ = W/2.
- Mass scales s = 0.5, 0.707, 1.0, 1.414 on every sample (16 masses).
- Box 5 (N = 625): 40 new samples. Box 4 (N = 256): 40 samples, the same events as EX-GC144's B4L4 (seeds
  SeedSequence(20261213, (144, 4, L, k))), as the box check.
- 8πG = 1094.5/s² (continuum heat kernel, as in EX-GC144).

## Frozen forecasts (`src/exgc146_score.py`)
- **F1 (main: the 4D exponent steepens):** the exponent of α over s = 0.707–1.414 in box 5 lies in **[1.5, 2.6]**.
  Forecast ~1.9: the 3D exponent over the same range (1.60) plus 0.5 gives 2.1, while EX-GC144's 4D value over s 1–2
  was 1.31, below its 3D counterpart + 0.5 (1.85), because the 4D vacuum energy is further from its continuum form at
  s ≥ 1. A pass means α falls faster at lighter fields than at s 1–2.
- **F2 (noise tracks the vacuum energy):** the exponent of σ/ρ over s = 0.707–1.414 in box 5 lies in **[−0.1, 0.8]**
  (3D: 0.2 over this range; 0.65 over 0.25–1).
- **F3 (box check):** σ_Γ(s 1, box 5) ÷ σ_Γ(s 1, box 4) lies in **[0.75, 1.33]** (EX-GC144: 0.98 at s 2).
- **F4 (anchor):** α(s 1, box 5) lies in **[1.4, 3.0]** (EX-GC144 box 4: 2.14).
- Readings: s = 0.5 values (box-limited, mass × box = 2.5); the s at which α = 0.015 by power-law extrapolation from
  s = 1 with the measured exponent; σ/ρ and ρ against the continuum ρ_c = −STr m⁴ ln m² s⁴/(4π²) = 0.01116 s⁴.

### What each outcome means
- F1 pass: the 4D amplitude falls faster as the fields get lighter, as the 3D study predicted. The extrapolated s for
  α ≈ 0.015 (reading) then says how much lighter than the cells the CVM's vacuum fields must be.
- F1 fails low (< 1.5): the 4D fall-off does not steepen in reach; small s remains a possible fix but needs much
  lighter fields (s ≈ 0.03 or less), and another suppression mechanism becomes the better bet.
- F1 fails high (> 2.6): the fall is steeper than forecast; a modest hierarchy suffices.

## Recompute (`src/exgc146_recompute.py`)
Exact rational PV weights and numerical 8πG (from `exgc144_recompute.py`); jackknife and MAD noise; weighted
exponent fit; SuperLU re-factorisation of box-4 sample 0 against the stored W (≤ 1e-9).

## Cost, machine and stop rule
Cloud timing (one sample, 16 masses): box 4 ~170 s, box 5 ~1,500 s (2.5 GB per job). Total ≈ 40 × 1,670 s ≈
19 cloud core-hours (+~10% under parallel load). Two ways to run it:
- **PI PC (recommended if CHOLMOD is available there):** first `python src/exgc146_run.py check` (prints whether
  scikit-sparse/CHOLMOD is installed and times one box-4 sample). Without CHOLMOD the SuperLU fallback is far slower in
  4D; scikit-sparse installs on Windows from conda-forge (`conda install -c conda-forge scikit-sparse`). Estimated
  50–70 PC core-hours (PC ~2.5–3.5× slower per core); use **4 workers** (RAM ~2.5 GB per job, keeps under 13 GB);
  ~15 h wall. Command: `$env:MODELG_WORKERS=4; python src/exgc146_run.py run 70`. Cap requested 75 PC core-h.
- **Cloud:** cap 24 core-h, in-run stop 22 (`MODELG_WORKERS=4 python src/exgc146_run.py run 22`), ~5–6 h wall
  in resumable chunks.
Jobs run round-robin over sample index. In-run stop: ledger + workers × 1,800 s reserve > stop.

## Development (disclosed)
Two timing builds on dev seeds in the cloud (box 5: 376 s, 2.5 GB; box 6 stopped after 50 min), about 1.0 core-h,
`results/EX-GC146/dev/timing_L5.txt`. Scorer and recompute smoke-tested on synthetic numbers only.
