# EX-GC148: box-12 turnover check — result (EXPLORATORY, PI's PC)

CVM, our construction. Plan `spec/EX-GC148_plan.md` (frozen before the run). PI go-ahead 2026-12-14 17:02 UTC,
cap 100 PC core-h. Run by Richard on his PC 2026-12-14 (1 worker). Claude: all roles. Closure: PI only.

## Result
**No turnover.** D = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1) = **+1.578 +- 0.054** (4 samples: 1.429, 1.650,
1.662, 1.572). The turnover (Einstein-Hilbert, EH) picture forecast -0.73; the no-EH k^4 picture +0.77.
Frozen rule: **T2, no turnover down to k a 0.52 -> recommend stopping the line.** (D is above the no-EH picture,
not below it, so the "bending" branch does not apply.)

## Reading (not scored)
- The two boxes fit one positive k^2 term per unit volume: pi(k) = C k^2 with C = +5.1e-5 (box 8, k a 0.79-1.57)
  and +4.6e-5 (box 12, k a 0.52-1.05), agreeing within ~9%. EH predicts C = -7.9e-5. So across k a 0.5-1.6 the
  random substrate's TT response looks like an Einstein-type k^2 term of the **opposite sign**, about 0.6 of the EH
  size, with little sign of k^4 curvature. (The pure-k^2 extrapolation from box 8 forecast +1.73 for box 12.)
- Sign convention: the one in which the continuum determinant of the same spectrum is negative (EX-GC147 G3).
- Box 16 (k a 0.39) would cost only ~10 PC core-h per sample at the measured cost; the k^2 picture predicts D = +2.8
  there, the turnover picture -2.8.

## Checks
- Recompute (`src/exgc148_recompute.py`, D rebuilt from per-flavour values with the PV weights): identical to the
  scorer (difference 0.0). Code check before the run: the driver reproduced the EX-GC147 box-8 recompute exactly.
- Per-sample scatter 0.107 (forecast ~0.33): the lean estimator at box 12 is quieter than the L^1.9 scaling guessed.
- All samples: 0 incomplete stars; 2,500-3,000 risky vertices per build (of ~20,800), rebuilt exactly.

## Budget and deviations
- Ledger 9.98 PC core-h of 100 (2.40-2.60 h per sample; estimate was 13-19 h: the lean driver at box 12 on the PC
  was far cheaper than the cloud-based scaling suggested). Wall ~10 h.
- Peak memory was not recorded: the Windows memory call read 0 (64-bit handle types); fixed in the driver for later
  runs, does not affect any result.
- Platform: Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1.

## Files
`results/EX-GC148/records/D_L12_000-003_p1.json`, `scores.json`, `recompute.json`, `ledger.jsonl` (copied from the
PI's PC, read-only access).

**PI CLOSED 2026-12-15 18:16 UTC (Richard: "go ahead and close 148 and 149").**
