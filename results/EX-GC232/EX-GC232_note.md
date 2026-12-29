# EX-GC232 (EXPLORATORY): the naive fermion on the random network has a huge band of spurious low modes; the Wilson term exists to lift them, and r sets their mass

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Go-ahead: "go ahead" (Richard, 21:38 UTC; the r = 0 lead from EX-GC231) | about 0.15 core-h.
Closure: PI CLOSED on merge of PR #268, unless the PI says "it's open".

## Conclusion

1. **The EX-GC231 lead is killed.** The massless naive Dirac operator on the flat random network has **1604 of 5120 eigenvalues (31%) below |λ| = 0.6, where the continuum has 8**. A regular lattice with the same code gives exactly 16× the continuum (128/8), which is the textbook doubling and the control for this run. So the random network does not remove doublers. It replaces the 15 doublers with a broad band of spurious low modes, far more numerous. The GC231 leakage measure missed them because they do not propagate coherently along an axis. This fits Griffin–Kieu ([hep-lat/9211022](https://arxiv.org/abs/hep-lat/9211022)): random lattices suppress doubling in the free propagator, but not in the determinant.
2. **What r does.** The Wilson term gaps this band at a scale that grows with r. At r = 0.25 the count below 0.8 is already continuum-like (12 vs 8), and the band starts near 1. At r = 0.5 the count matches the continuum exactly up to 1.2 (56 = 56). At r = 1 the band is above 1.5. So r is the mass of a large spurious-mode sector. The induced κ, which is 19× the scalar at r = 1, is mostly that sector's Sakharov contribution, and that is why κ depends on r.
3. **For the size of G**, this is an obstruction specific to the construction, but a deep one. Any local fermion on this irregular network carries a heavy spurious sector whose mass is a free regulator choice. EX-GC231 found no network-intrinsic criterion to fix it. Neither option 1 (fix r) nor dropping r works here.

| count of eigenvalues (naive) or singular values (Wilson), massless, below | 0.4 | 0.6 | 0.8 | 1.0 | 1.2 | 1.5 |
|---|---|---|---|---|---|---|
| continuum (box 6⁴) | 0 | 8 | 8 | 8 | 56 | 56 |
| near-hypercubic naive (control) | 0 | 128 | 128 | 560 | 960 | 2880 |
| random network 0, naive | 1068 | 1604 | 2136 | 2688 | 3280 | 4224 |
| random network 1, naive | 1036 | 1552 | 2064 | 2600 | 3188 | 4096 |
| random network 0, Wilson r = 0.25 (singular values) | 0 | 8 | 12 | 572 | 1558 | 3004 |
| random network 0, Wilson r = 0.5 (singular values) | 0 | 8 | 8 | 8 | 56 | 358 |
| random network 0, Wilson r = 1.0 (singular values) | 0 | 8 | 8 | 8 | 8 | 56 |

Frozen forecasts: N1 (random-network n_eff at 0.6 and 0.8 in [0.7, 3]) **FAILED** badly (n_eff about 200 and 270). N2 and N3 (κ at r = 0 and 0.25) were **not run**: at mass 0.6, the r = 0 vacuum would be dominated by the spurious band, so κ there would only measure junk. This is a deviation from the row, made for that reason (about 0.5 core-h saved).

## Checks
The control reproduces the exact naive count (16× continuum at L = 0.6 and 0.8). The V-symmetrised naive operator is Hermitian to 1.6e-16. Two random networks agree to 3%.

## Next (not run, not approved)
- **Option 3:** quantities in which the spurious sector cancels, for example the r-dependence divided out by a second species measured at the same r, or the light-mode share of κ (κ at r minus the heavy-band part, with the band modelled from its spectrum).
- **Option 2 on a better substrate:** a doubler structure with an exact count (staggered or Dirac–Kähler tastes) needs a shape-regular network. That is a new substrate study, the same direction EX-GC227 Stage A pointed to.

Files: src/exgc232.py (spectrum, sv), results/EX-GC232/spectrum.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.
