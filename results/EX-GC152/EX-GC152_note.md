# EX-GC152: mass ladder — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC152_plan.md` (frozen before the run, PR #202). PI go-ahead 2026-12-17 00:29
UTC ("don't worry too much about overrunning"); in-run stop 40. Used 8.46 PC core-h (0.62-0.83 h per sample, peak
2.5 GB). Claude: all roles. Closure: PI only.

## Frozen result
**M1 FAIL, M2 PASS, M3 PASS. C0 PASS** (s = 1 rung reproduces EX-GC149 to 2e-15 on all 10 shared samples).
Frozen decision: "lighter regulators make the substrate dependence worse relative to EH: the regulator scale does
not fix it."

| rung s | D random (P) | D spread (H085) | gap | D_EH(s) |
|---|---|---|---|---|
| 1/4 | **-0.126 +- 0.023** | -0.409 +- 0.011 | 0.284 +- 0.026 | -0.075 |
| 1/2 | -0.094 +- 0.046 | -0.659 +- 0.021 | 0.564 +- 0.050 | -0.300 |
| 1 | +0.794 +- 0.085 | -0.312 +- 0.039 | 1.106 +- 0.094 | -1.198 |
| 2 | +4.106 +- 0.148 | +2.089 +- 0.086 | 2.017 +- 0.171 | -4.79 |

r = gap(1/4)/gap(1) = 0.256 (3-sigma bootstrap 0.228-0.277) against 1/16 for Einstein-like scaling: the gap is
proportional to s. M3: random points give the Einstein sign with the lightest fields (5.5 SE below zero).

## Post-hoc diagnosis (not registered; `src/exgc152_posthoc.py`, `posthoc.json`)
- **The whole substrate gap is a term linear in the mass.** Per regulator mass, gap(m) = -345.8 - 12.95 m + 3.26 m^2
  - 0.42 m^3 (cubic fit, residual 0.02). The weights (1, -2, 9/7, -2/7) cancel STr 1 and STr m^2 but not STr m
  (-0.0857 s), so they leave -12.95 x -0.0857 s = **1.110 s**: the measured gap (1.106 s) to 0.3%.
- A continuum Dirac determinant has no odd powers of m (chiral symmetry). On the lattice the regulator (Wilson)
  term breaks it, and the odd term depends on the cell shapes. So the EX-GC149/150 "sign restored by spreading the
  points" was this lattice odd-in-m term changing with the point statistics, not an Einstein-type term.
- **With odd moments cancelled too** (five masses, STr m^k = 0 for k = 0..3; 252 combinations from the ten masses):
  random and spread points agree (mean gap 0.66 SE; ladder sets m0 = 0.075/0.15/0.3: gap 0.000/0.001 +- 0.007/
  0.024 +- 0.020), and the sample noise drops ~5x. All 252 give a negative D.
- But any such fermion-only set has the *opposite* continuum Einstein sign (D_EH > 0 for all 252): with STr m^0..3 =
  0 the EH weight STr m^2 ln m^2 is a fourth divided difference of m^2 ln m^2, whose fourth derivative is -4/m^2 < 0.
  So the lattice gives the attractive-gravity sign where the continuum forecast for those spectra is repulsive;
  fitted ratios -2 to -3 depend on which masses enter (k is not small against the masses). Not interpreted further.
- Clean next test: cancel odd terms exactly with paired masses +m and -m (same Wilson term), which keeps the original
  spectrum and its continuum forecast D_EH = -1.198 at s = 1.

## Checks
Recompute (explicit mass table) matches the scorer to 3e-16. Platform Windows-11, Python 3.13.2, numpy 2.2.4,
scipy 1.16.1.

**PI CLOSED 2026-12-17 23:05 UTC (Richard: "close gc150 to 153").**
