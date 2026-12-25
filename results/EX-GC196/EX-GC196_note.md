# EX-GC196 — one ordinary field on a random 1+1 network gives space a negative size term

2026-12-25 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-25 20:10 UTC), cap 2 core-h |
**PI CLOSED on merge of PR #260** (unless Richard writes "it's open"). CVM, our construction. This is gate A of EX-GC195.

- **Forecasts:** LOG row, commit abbf935c, and amendment 1, commit 6e64effe. Both were committed before production.
- **Code:** `src/exgc196.py` (network), `src/exgc196_run.py`, `src/exgc196_score.py`, `src/exgc196_recompute.py`. Records in
  `results/EX-GC196/`. Cloud, 4 cores, Python 3.13, numpy 2.5.3, scipy 1.18.1.

## Conclusion

1. **Gate A passes.** One ordinary scalar field, with no partner fields, gives the scale of space a negative term when the network is rebuilt
   for each geometry. The strength is 0.949 ± 0.033 of the exact continuum value, −1/(24π).
2. **The sign does not depend on the noise reduction.** The plain average gives 0.931 ± 0.062, 15 standard errors from zero.
3. **Rebuilding the network is what matters.** When the same points and links are kept and only the lengths are stretched, the term is
   positive and 12 times larger. This is the wrong sign seen in our fixed-cutoff vacuum (EX-GC180 R0), here in a different setting.
4. **This confirms our construction against a known result. It is not a discovery**, and it is not gravity: 1+1 dimensions has no gravitational
   force or waves.
5. **Time is still counted like space here.** Whether the same network can describe real time is gate B, not tested.

## What was measured

- A square torus with metric e^{2φ}δ, φ = ε cos(2πnx/L).
- N random points, one per unit of proper area. The mesh, its link weights and the field's vacuum term W use geodesic lengths only.
- W[φ] − W[0], compared with the exact value −(1/24π)∫(∂φ)² = −πn²ε²/12. "c" is the ratio of the two, so c = 1 is exact agreement.

| arm | N = 500 | 1000 | 2000 | 4000 | large N |
|---|---|---|---|---|---|
| R1: ε 0.5, n 1 | 0.926 ± 0.018 | 0.895 ± 0.023 | 0.975 ± 0.038 | 1.030 ± 0.066 | **0.949 ± 0.033** |
| R2: ε 0.8, n 1 | — | 0.928 ± 0.021 | 0.981 ± 0.029 | 1.057 ± 0.041 | 1.070 ± 0.042 |
| R3: ε 0.8, n 2 | — | — | 0.781 ± 0.005 | 0.888 ± 0.007 | 0.994 ± 0.015 (post hoc, two points) |
| R4 control, plain average | — | −12.00 ± 0.06 | −12.00 ± 0.06 | −12.02 ± 0.06 | — |

## Scores against the frozen forecasts

| forecast | result | verdict |
|---|---|---|
| A1 (main): large-N c positive by 3 SE and within 3 SE of 1 | 0.949 ± 0.033: 29 SE above 0, 1.6 SE below 1 | PASS |
| A2: N 2000 and 4000 agree | 0.975 and 1.030, 0.7 SE apart | PASS |
| A3: plain and noise-reduced averages agree; mean shifts of the local quantities in R3 within 4 SE of zero | 0.931 ± 0.062 against 0.835 ± 0.004, 1.6 SE apart; largest shift 2.7 SE | PASS |
| A4: same c at the larger amplitude | 1.070 against 0.949, 2.3 SE apart | PASS |
| A5: the network that is not rebuilt gives a different answer | c = −0.77 by the frozen estimator | PASS |

- **A3's pooled values are below 1** because the n = 2 arm, which dominates them, has the strongest curvature and the largest finite-size error. They test
  agreement between methods, not the size of c.
- **A4 is the weakest pass.** The two amplitudes lie on either side of 1 and differ by 2.3 SE.
- **In A5 the frozen estimator is not valid for the control.** It assumes that local quantities do not shift, and in the control they shift by
  up to 147 SE. The plain average, c = −12.0, is the proper reading. A5 passes either way.

## How the noise was reduced

W is dominated by short-range noise. I subtracted a fitted combination of six short-range quantities. Their average shift should vanish at large N if the
construction treats all coordinates alike. That is an assumption, so A3 checks it with the plain average. The noise fell about 16-fold.

## Checks

- **Separate network code.** It has its own geodesics (solved as a differential equation), meshing, link flips and dense eigenvalues. On 8 small
  cases it gives the same W differences to 0.0003 to 0.002 in six, and to 0.006 and 0.026 in the two with the strongest curvature. The main code's path
  formula is approximate, and its error falls quickly as the network is refined. On flat networks the two agree to 1e-13.
- **Separate statistics.** With coefficients fitted on one half of the pairs and applied to the other, every point agrees with the main
  score to within 0.005. Leaving out N = 500 gives 1.066 ± 0.059 for R1.
- **Separate route to the target.** The standard one-loop gradient term for a heavy field with M² = m²e^{2φ} is (1/96π)∫(∂M²)²/M⁴ = +(1/24π)∫(∂φ)².
  A massless field minus such a regulator therefore gives −1/(24π). This uses a textbook formula quoted from memory.

## Deviations and limits

- **Crash.** R2 first stopped on a sample with a large empty patch at the box edge (1 in 3,000). I made the mesh code retry with a wider margin,
  stopped the R3 run that was already going, and ran R2 and R3 from the start with the same seeds. No results had been read.
- **Mesh rule.** On a curved surface both choices of a link can have a slightly negative weight. The better one is kept and set to zero.
  This rule was in place before the benchmark.
- **Cost:** 1.22 core-h recorded for production, about 1.6 with the benchmark, the interrupted runs and the recompute (estimate).
- One massless scalar, a smooth ripple in one direction, and an imaginary-time network. No spinors.

## What follows

Gate B asks whether the averaged network is a legitimate quantum theory when one direction becomes time. This is where the idea could still fail. EX-GC180
found that ordinary particles in real time never give a negative term. If gate B fails, the good sign exists only in imaginary time.
