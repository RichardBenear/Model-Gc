# EX-GC150 plan: how strong is the restored Einstein term? (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-15 18:16 UTC: "go ahead and close 148 and 149 then give me the next step (20
core-h is good)". Cap 20 PC core-h. Frozen with this commit, before any run. Claude: all roles.

## Background
EX-GC149: on points kept at least 0.85 apart (hard core), the TT response at box 8 has the Einstein-Hilbert (EH)
sign, D = -0.312 +- 0.039, i.e. a k^2 coefficient C = -2.06e-5 per unit volume, 0.26 of EH (C_EH = -7.9e-5).
Poisson points gave the opposite sign. Two open questions: does the strength move toward EH at longer waves, and
does it grow with more even points?

## Runs
- **Part A:** box 12 (20,736 points), rmin 0.85, 4 samples; k a = 0.52, 1.05. One worker (~10 GB per sample).
- **Part B:** box 8, rmin 0.90 (the tightest the point placer reaches quickly: 0.92 jams; 0.90 takes ~3.5 min per
  sample), 6 samples; k a = 0.79, 1.57. Four workers (~2 GB each).
- Everything else as EX-GC148/149: lean estimator (TT tt1, cos/sin at n = 1, 2, one probe repetition, PV
  0.3/0.6/0.9/1.2, delta 0.001); seeds SeedSequence [20261215, 149, L, 100 rmin, s]. Driver `src/exgc150_run.py`
  (part B first, then part A); records `results/EX-GC150/`.

## Forecasts for part A (frozen)
k^2 coefficient unchanged from box 8: D = -0.70. EH with a positive k^4 term fitted to box 8: D = -1.81. Pure EH
k^2: D = -2.69.

## Rules (frozen)
C = D / (2 V (k2^2 - k1^2)) per box.
- **A1 (sign holds at longer waves):** D(box 12) <= -3 SE.
- **A2 (strength grows toward EH at longer waves):** C(box 12) - C(box 8, EX-GC149) <= -3 combined SE.
- **B1 (more even points, stronger term):** D(0.90) - D(0.85) <= -3 combined SE (both box 8).
- **Decision:** A1 + A2 pass -> moving toward EH at long waves: propose box 16 at 0.85. A1 pass, A2 fail -> a
  stable EH-sign k^2 term whose strength is C/C_EH of EH (Newton's G larger by the inverse factor); report it.
  A1 fail -> the sign does not hold at box 12; report.
- Readings: C/C_EH per box and per rmin; sliver fractions; scatter.

## Budget
Part A ~2.5 PC core-h per sample (EX-GC148 box 12) -> ~10; part B ~0.65 each -> ~4; total ~14 of 20. Wall ~11 h.

## Recompute
`src/exgc150_recompute.py`: D from per-flavour values with the PV weights, against `src/exgc150_score.py`.
Code check (cloud, box 4, rmin 0.90): runs end to end.
