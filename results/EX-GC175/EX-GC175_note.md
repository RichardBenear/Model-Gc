# EX-GC175 — Do condensate (composite) bosons cancel the fermion's uniform-shear vacuum term?

2026-12-23 · EXPLORATORY · Claude · CVM, our construction · PI CLOSED 2026-12-24 00:04 UTC ("close 175").
[Plan](../../spec/EX-GC175_plan.md) (committed f0945b75 before the run). Engine `src/exgc175.py` → [results.json](results.json);
separate real-space recompute `src/exgc175_recompute.py` → [recompute.json](recompute.json). Cost ~0.01 cloud core-h
(main run 0.4 s, recompute 33 s). Source: point 1 of the [review](../../review/discussion_2026-12-23_vacuum_ordering_claude_review.md)
of the [2026-12-23 discussion](../../discussions/2026-12-23_fermion_derived_bosons_and_spontaneous_vacuum_ordering.md).

## Conclusion
**No.** Bosons made from the fermions' own condensate do not bring back GC174X's cancellation. Four independent
scalars on the fermion's operator cancel the uniform-shear term exactly. The condensate's sigma and pi modes, which
are the same fermions counted again at next order, cancel only **-1% to +17%** of it. The fraction is about 1%
when the condensed mass is well below the cutoff (the regime that matters), changes sign near the threshold, and
reaches 17% only when the mass is at the cutoff scale. So there is no identity behind it, as forecast. The condensate
route can still give mass and scalar modes (P20), but it does not replace independent bosons for the vacuum
cancellation. With N_f fermion flavours the fraction falls further, as 1/N_f.

## Setup (from the plan)
4D Euclidean lattice L^4, naive Dirac fermion (antiperiodic). It keeps an exact axial U(1), which favours this
route: pi is an exact Goldstone mode. NJL attraction in the sigma and pi channels via auxiliary fields; mean-field
gap; next-order fluctuation term (1/2) Tr ln of the sigma/pi kernels. Uniform volume-preserving shear
t = (e^eps, e^-eps, 1, 1). R = (shear curvature of the composite term) / (minus that of the fermion vacuum).

## Results
| L | g/g_c | condensed mass | fermion c | composite c | R |
|---:|---:|---:|---:|---:|---:|
| 12 | 1.05 | 0.238 | -3.237 | -0.048 | **-0.015** |
| 12 | 1.20 | 0.496 | -3.000 | +0.039 | **+0.013** |
| 12 | 1.50 | 0.819 | -2.581 | +0.189 | **+0.073** |
| 12 | 2.00 | 1.196 | -2.067 | +0.354 | **+0.171** |
| 16 | 1.05 | 0.230 | -3.236 | -0.037 | **-0.011** |
| 16 | 1.20 | 0.487 | -3.008 | +0.036 | **+0.012** |
| 16 | 1.50 | 0.810 | -2.592 | +0.185 | **+0.071** |
| 16 | 2.00 | 1.187 | -2.077 | +0.351 | **+0.169** |

(c = d^2F/d eps^2 per site. Lattice units: the cutoff is about 1, so mass 1.2 is cutoff-scale.)

## Forecasts (frozen in the plan)
- F0 control, four free scalars on the fermion's operator cancel it: **pass** (exact, 0).
- F1 exact Goldstone, K_pi(0) = 0: **pass** (<= 6e-16).
- F2 |R - 1| > 0.5 at every g and both L: **pass** (R between -0.015 and +0.171).
- F3 R changes by > 20% from g/g_c 1.05 to 2.0: **pass** (it changes sign).
- Box check: L = 12 and 16 agree to <= 0.004 in R.

## Recomputation
A separate path builds the Dirac operator in position space with explicit gamma matrices, inverts it, forms the full
sigma/pi Hessian (cross block included), and takes the log-determinant with the one Goldstone zero mode dropped.
At L = 4 (g/g_c 1.2 and 2.0; eps 0 and 0.02) it matches the FFT path to 1e-12 in F and 4e-12 in the strain difference.
The sigma-pi cross block vanishes, as expected.

**Deviation (found by the recompute, before scoring):** the first FFT version dropped the q = 0 mode of both channels.
Only the pi zero mode should go; sigma(q = 0) is massive. Fixed before the forecasts were scored. The first version
(not committed) gave R = -0.0147, +0.0129, +0.0733, +0.1714 (L 12) and -0.0114, +0.0120, +0.0715, +0.1690 (L 16) at
g/g_c 1.05, 1.2, 1.5, 2.0, so the fix moved R by at most 0.0002. Before the fix the two paths differed by up to 19%
in the strain difference at L = 4, where one mode is a large share of the total.

## Why (reading)
The fermion's shape term comes from cutoff-scale momenta. A composite boson behaves like a free particle only below
its compositeness scale (about twice the condensed mass). At large momenta its kernel is 1/g plus a bubble, whose
strain dependence is weak, so it contributes little there. Only when the condensed mass is itself at the cutoff does
the composite reach the momenta that matter, and even then it gives 17%.

## Limits
Regular hypercubic lattice and naive fermion, not construction B (Wilson terms would break the Goldstone symmetry and
need tuning). Only the sigma and pi channels the interaction creates; one loop in the auxiliary fields is controlled
only at large N_f (at N_f = 1 it is indicative). Uniform shear only; no ripple (k^2) or odd-in-mass test. Platform:
Linux cloud, Python 3.13.18, numpy 2.5.3, scipy (pip).
