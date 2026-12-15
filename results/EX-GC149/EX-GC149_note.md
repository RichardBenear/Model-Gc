# EX-GC149: minimum-distance points, box 8 — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC149_plan.md` (frozen before the run, PR #196). Run by Richard on his PC
2026-12-15 after merging the plan (12 PC core-h requested in the plan; no cap stated separately). Claude: all roles.
Closure: PI only.

## Result
**Spreading the points out flips the sign back to the Einstein-Hilbert (EH) sign.**

| points | samples | D (mean +- SE) | cells with q < 0.03 |
|---|---|---|---|
| Poisson (new control) | 4 | +0.851 +- 0.122 | 1.85% |
| Poisson pooled with EX-GC147 | 12 | +0.795 +- 0.052 | |
| minimum distance 0.60 | 6 | +0.745 +- 0.048 | 0.68% |
| minimum distance 0.85 | 6 | **-0.312 +- 0.039** (all 6 negative) | 0.22% |

EH forecast at box 8: D_EH = -1.198. **R1 PASS** (0.85 differs from Poisson by 17 combined SE), **R2 PASS**
(-0.31 is 8 SE below zero). Frozen decision: clumping causes the wrong sign; propose box 12 on spread points to
measure the k^2 coefficient against EH.

## Readings (not scored)
- Not a smooth dose response in sliver count: 0.60 cut flat cells ~3x but D barely moved (0.80 -> 0.74); 0.85 cut
  them another ~3x and D jumped to -0.31. So either a threshold in cell shape matters, or what matters is the
  overall evenness of the points (at 0.85 they are strongly ordered at short range and long-wave density
  fluctuations are suppressed), not slivers as such. This run cannot separate the two.
- Size: -0.31 is 0.26 of the EH forecast at these wave numbers (k a 0.79, 1.57), where lattice corrections are
  still large.
- Each channel's response carries a large k-independent part that grows with order (mean Pi per channel 0.56 /
  1.66 / 7.7); it cancels in D by construction (same points, same probes).
- Scatter per sample falls with order: 0.24 / 0.12 / 0.10. No incomplete stars anywhere.

## Checks
Recompute (`src/exgc149_recompute.py`, D from per-flavour values): identical to the scorer. New Poisson control
agrees with EX-GC147 (0.85 +- 0.12 vs 0.77 +- 0.05), so they were pooled as the plan specified.

## Budget
Ledger 10.70 PC core-h (16 samples, 0.62-0.70 h each; peak memory 1.7-1.9 GB). Platform: Windows 11, Python
3.13.2, numpy 2.2.4, scipy 1.16.1.

## Files
`results/EX-GC149/records/` (16), `scores.json`, `recompute.json`, `ledger.jsonl` (copied from the PI's PC,
read-only access).

**PI CLOSED 2026-12-15 18:16 UTC (Richard: "go ahead and close 148 and 149").**
