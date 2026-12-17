# EX-GC150: strength of the Einstein-sign term on spread points — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC150_plan.md` (frozen before the run, PR #198). PI go-ahead 2026-12-15 18:16
UTC, cap 20 PC core-h. Run by Richard on his PC. Claude: all roles. Closure: PI only.

## Result
**All three rules pass: the Einstein-Hilbert (EH) sign holds at longer waves, and the strength grows toward EH both
with longer waves and with more even points.**

| run | D (mean +- SE) | k^2 coefficient / EH |
|---|---|---|
| box 8, rmin 0.85 (EX-GC149) | -0.312 +- 0.039 | 0.26 |
| **box 12, rmin 0.85** (4) | **-1.279 +- 0.018** | **0.47** |
| **box 8, rmin 0.90** (6) | **-0.530 +- 0.032** | **0.44** |

A1 PASS (box 12 is 73 SE below zero), A2 PASS (coefficient -3.75e-5 vs -2.06e-5 at box 8, 6.5 combined SE),
B1 PASS (0.90 vs 0.85 at box 8: -0.22, 4.3 combined SE). Box-12 forecasts were -0.70 (k^2 constant), -1.81 (EH plus
a k^4 term fitted at box 8), -2.69 (pure EH): the result lies between the first two. Frozen decision: moving
toward EH at long waves; propose box 16 at rmin 0.85.

## Readings (not scored)
- Two-box fit pi(k) = A k^2 + B k^4 (boxes 8 and 12, two points, so exact): rmin 0.85: A = -5.1e-5 = **0.65 of
  EH**, B = +9.9e-6. Same fit on Poisson points (EX-GC147/148): A = +4.1e-5 = **-0.52 of EH**. So the long-wave
  strength depends on how the points are distributed: the induced G is not the same for every random substrate.
  (Two-point fits; higher terms ignored.)
- The fit predicts box 16 at rmin 0.85: D = -2.63 (EH: -4.79).
- Per-sample scatter is small on spread points (box 12: sd 0.035).

## Checks
Recompute (`src/exgc150_recompute.py`): identical. No incomplete stars. Peak memory now recorded: 1.6 GB (box 8),
**8.1 GB (box 12)**; box 16 would need ~26 GB, beyond the PC limit without further memory work.

## Budget
Ledger 11.82 PC core-h of 20 (box 8: 0.50-0.68 h per sample; box 12: 2.0-2.1 h). Platform: Windows 11,
Python 3.13.2, numpy 2.2.4, scipy 1.16.1.

**PI CLOSED 2026-12-17 23:05 UTC (Richard: "close gc150 to 153").**
