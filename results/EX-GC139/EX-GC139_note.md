# EX-GC139: exact-geodesic curved construction (EXPLORATORY, development)

CVM, our construction. PI 2026-12-11 19:57 UTC: "Go ahead and rebuild the construction" (default cap 2 core-h;
used ~1.25, cloud). Dev seeds 139700000+. Status: done. **PI CLOSED 2026-12-12 13:42 UTC.**

## Conclusion
The rebuilt construction is exact under coordinate changes, and with it the GC138 discrepancies largely disappear:
at L12 the gravity-wave (TT) response now matches the continuum, and the scalar (conformal) response has the
continuum's sign and is 0.39 +- 0.24 of its size (8 samples). GC138's large lattice-minus-continuum differences
(-0.074 TT, -0.30 conformal) were construction error. A real one-G test now needs more samples (noise ~0.06 per
sample), which is a long run.

## What changed (src/exgc139.py)
- Each vertex star is built in exact Riemann normal coordinates: y_j = E_i v_ij with v_ij the initial velocity of the
  geodesic x_i -> x_j (inverse exponential map by vectorised RK4 shooting, chord Newton, damped Newton fallback;
  residual <= 1e-11; far candidate pairs that do not converge are dropped, edges must converge).
- Edge length = geodesic length; edge directions at both ends from the same geodesic; spin transport = parallel
  transport along that geodesic (Spin(3) lift).
- Christoffels tabulated on a 20,000-point grid with only non-zero components kept (15x speed-up over the first
  version; a build is ~4x the old engine: L8 ~19 s, L12 ~65 s).

## Gates (L8, one sample each)
| check | old construction | exact geodesics |
|---|---|---|
| transverse pure gauge (eps 0.3), PV | -0.0008 (L12 mean) | -2e-10 |
| longitudinal pure gauge (eps 0.5), PV | 2.57 (L12 mean) | -9e-8 |
| constant metric vs old engine | - | 0 (identical edges) |

## Dev check at the GC138 L12 n1 point (eps 0.5, PV m .3/.6/.9/1.2; 8 samples)
| channel | lattice | continuum | GC138 lattice (old) |
|---|---|---|---|
| TT | -0.019 +- 0.023 (sd 0.065) | -0.0206 | -0.095 +- 0.008 |
| conformal | +0.032 +- 0.019 (sd 0.055) | +0.0812 | -0.220 +- 0.021 |

## Next (needs its own plan and cap)
Rerun GC138's design with this engine, gated on both gauge checks. With sd ~0.06 per sample, ~100 samples per point
give SE ~0.006 (about 30% of the TT signal, 8% of the conformal). Cost ~6 min per L12 sample and ~15 min per L16
sample, so roughly 25 core-h: suited to the PI's PC.
