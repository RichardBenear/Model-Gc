# EX-GC229 (EXPLORATORY): the network's own spin connection supplies the curvature term, and the corrected fermion passes the one-G test

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Go-ahead: "go ahead" (Richard, 14:29 UTC, after the proposed network-curvature step) | about 1.85 core-h of the default 2.
Closure: PI CLOSED on merge of PR #267, unless the PI says "it's open".

## Conclusion

1. **One G passes.** Pooling the EX-GC228 and EX-GC229 networks (21; pooling was frozen in the LOG row before this run), the Lichnerowicz-corrected Wilson fermion gives size/shear = **1.12 ± 0.10**, 95% half-width 0.20, which is **PASS** under the unchanged EX-GC203 rule. Shear κ = +0.1077(5), size κ = +0.120(10).
2. **The network can supply the curvature itself.** The curvature at each point is fitted from the holonomy of the fermion's own SO(4) link transports around the Delaunay triangles there. No simplices are involved, so slivers don't matter, and nothing is fitted to the smooth metric: the sign and normalisation come from the standard small-loop relation. It is exactly 0 on flat networks. With it, the fermion attracts with long-wave shear κ = +0.1059(8), which is 0.988 of the metric-curvature value on the same networks. Its one-G ratio is 1.03 ± 0.13 (half-width 0.30, UNRESOLVED on 9 networks, not failed).
3. **Caveat on point 2.** The holonomy curvature is averaged over the triangle size, so at finite wavelength it is much weaker. The shear κ is 0.090 at n = 1 and 0.042 at n = 2, and the size κ at n = 3 is even negative. The agreement in the long-wave limit depends on the frozen straight-line-in-k² extrapolation of a large correction. It should be checked on a longer box before it is called robust.
4. **What is still not predicted:** the size of G. It is set by the regulator (doublers, Wilson r), as in EX-GC227.

## Numbers (box 4 × 4 × 16 × 4, mass 0.6, r = 1, amplitude 3e-4)

| | networks | shear n = 1, 2 | shear, long wave | size n = 1, 2, 3 | size, long wave | ratio | verdict |
|---|---|---|---|---|---|---|---|
| corrected, metric R, pooled 228+229 | 21 | .1078(5), .1080(5) | **.1077(5)** | .084(26), .115(7), .104(4) | **.120(10)** | **1.12(10)** | **PASS** (half .20) |
| corrected, holonomy R (229) | 9 | .0899(7), .0420(7) | **.1059(8)** | .052(36), .036(9), −.061(5) | .109(13) | 1.03(13) | UNRESOLVED (half .30) |
| corrected, metric R (229 only) | 9 | .1073(7), .1076(7) | .1072(8) | .076(36), .121(9), .105(5) | .129(14) | 1.21(13) | UNRESOLVED |
| plain Wilson, pooled | 21 | | −.0198(4) | | −.005(10) | 0.26(49) | UNRESOLVED |
| scalar, pooled | 21 | | +.00575(9) | | +.0008(29) | 0.14(50) | UNRESOLVED |

Frozen forecasts: H2 (holonomy shear > 0 beyond 2 SE) PASS; H3 (holonomy within ±35% of metric) PASS, at 0.988; H4 (holonomy one G not FAIL) PASS; P1 (pooled metric one G PASS) PASS.

## Checks
- Gates on a small box (results/EX-GC229/gate.json): flat holonomy R = 0 exactly. On the n = 1 size ripple it tracks the smooth R pointwise (correlation 0.99, slope 0.91; n = 2 slope 0.67, which is smoothing over the triangle size). The first-order noise on the shear ripple is 1% of the size signal. The perturbative second derivative equals the dense slogdet to 1e-5, and the shift agrees between amplitudes 3e-4 and 6e-4 to 0.6%. One bug was caught by the gate before production: the triangle set has to be held fixed across 0 and ±dl, or R jumps.
- Separate path: a fresh script recomputes shear n = 1 and size n = 3 from the raw records (holonomy 0.08993 / −0.06059; metric 0.10731 / 0.10512), matching the scorer.

## Next (not run, not approved)
- A longer box (Lz = 32) to test whether the holonomy term's long-wave limit really equals the metric one. Cost about 3–4 core-h, so the PI's PC would suit it.
- The size of G: compare the induced κ to the regulator (r, doubler masses). This is the remaining obstruction to a *prediction*, and it may need a doubler-free fermion again (Dirac–Kähler on a shape-regular substrate, or a different regulator).

Files: src/exgc229.py, src/exgc229_score.py, results/EX-GC229/gate.json, records/, EX-GC229_score.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.
