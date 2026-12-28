# EX-GC230 (EXPLORATORY): on a box twice as long, the network-supplied curvature term gives the same long-wave G as the smooth metric (0.999)

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Go-ahead: "ok, let's do the bigger box test" (Richard, 16:10 UTC) | about 2.5 core-h of about 4 (including about 1.4 lost to two out-of-memory restarts and one stopped pair).
Closure: PI CLOSED on merge of PR #267, unless the PI says "it's open".

## Conclusion

The holonomy curvature (from the fermion's own spin transports, EX-GC229) is the smooth curvature blurred over the size of a triangle, and nothing more. On box 4 × 4 × 32 × 4 the corrected fermion's shear κ, as a function of k², lies on one smooth curve across both box lengths. Its long-wave value equals the metric-curvature value to 0.1%: **0.1072 vs 0.1073, ratio 0.9993 ± 0.0000(3)**. So the EX-GC229 agreement was not an artefact of the extrapolation, and the network can supply the Lichnerowicz term itself. The size of G is still set by the regulator.

| holonomy-corrected shear κ | k² | value |
|---|---|---|
| Lz 32, n = 1 | 0.0386 | **0.1030(4)** |
| Lz 32, n = 2 | 0.154 | 0.0902(3) |
| Lz 16, n = 1 (EX-GC229) | 0.154 | 0.0899(7) |
| Lz 16, n = 2 (EX-GC229) | 0.617 | 0.0420(7) |
| long wave, Lz 32 (frozen 4/3, −1/3 rule) | 0 | **0.1072(4)**; metric R 0.1073(4) |

Frozen forecasts: L1 (Lz 32 n = 1 in [0.097, 0.112]) PASS, 0.1030 (the linear-in-k² reading forecast 0.102); L2 (same k² on both boxes agrees within 3 SE) PASS, difference 0.0002 ± 0.0008; L3 (long wave within 5% of metric) PASS, 0.9993; L4 (holonomy one G not FAIL) PASS only trivially: with 2 networks the size ripple on this box is far too noisy (ratio −0.20 ± 0.57).

## Deviation (recorded, not smoothed over)
The LOG row planned about 6 networks. I stopped after 2 complete networks, killing the second pair mid-run. L1–L3 were decided to standard errors of 4e-4. The size ripple on this narrow, long box needs far more than 6 networks to say anything, so the rest of the budget would not have moved the goal. Two earlier starts were killed by the container's memory limit (2048 points, dense 8192² complex inverse). The engine was then made blockwise, with identical numbers to 1e-14 (commit in PR #267), and run 2 at a time.

## Checks
- Separate path: a fresh script recomputes the Lz 32 shear points from the raw records (holonomy 0.10296, 0.09017, long wave 0.10723; metric 0.10731), matching the scorer.
- The blockwise engine reproduces the EX-GC229 gate network to 1e-14.

## Where this leaves the fermion problem
With the identity-respecting doubler term, now built from the network's own connection, one Wilson fermion attracts, gives one G (pooled 1.12 ± 0.10, EX-GC229), and needs no compensating scalars. The open obstruction for the original goal is the **size** of G. It is a regulator-scale (doubler) quantity that depends on r, and that is the next thing to attack.

Files: src/exgc230.py, src/exgc230_score.py, results/EX-GC230/records (2), EX-GC230_score.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.
