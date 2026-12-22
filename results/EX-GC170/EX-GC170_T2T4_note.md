# EX-GC170 options 2 and 4 — rings around curvature hinges, and a balance point for the ring size (EXPLORATORY)

2026-12-22 · Claude · plan [spec/EX-GC170_plan.md](../../spec/EX-GC170_plan.md) section 8 (frozen before the run) ·
go-ahead Richard 21:28 UTC ("go ahead") · cap 0.3 cloud core-h, **used 0.028** · status: done, **PI CLOSED 2026-12-22 (21:42 UTC, "close those checks")** ·
Our construction. Code `src/exgc170_t2t4.py`, record `t2t4.json`.

## Result in one paragraph
**All eight frozen forecasts pass. The news is mostly negative for both options.**
- **Option 2.** A ring made from the cells around a random hinge is short and irregular: 4.9 cells on average in 4D,
  anywhere from 3 to 14. That gives fermion masses spread over a factor of 4.5, all at the lattice scale. Curvature
  does reach the ring as expected: on a triangulated 3-sphere the deficit angles add up to the right total curvature
  (Regge sum 0.995 of the exact value). But at this sample density curvature shifts the mass by only 0.17%, 165 times
  less than the spread from the cell counts. So the hinge ring gives no definite particle mass, and its curvature
  coupling is buried.
- **Option 4.** Without regulators the ring vacuum has no balance point. Its energy falls steadily as the ring gets
  more sites (by the same amount, 22.09 per cell, for each added site) and as the hop gets stronger. The steady fall is
  the uncancelled vacuum energy that the regulators used to remove. The small Casimir piece pulls the other way (it
  favours small rings per site) but is a million times weaker. A balance needs an added elastic term, which brings
  back a free knob.

## Scores (frozen, not re-scored)
| item | forecast | result | score |
|---|---|---|---|
| T2-F1 (gate) | 3D tetrahedra per edge 5.228 +- 0.05 | 5.247 | pass |
| T2-F2 | 4D 4-simplices per triangle in [4.7, 5.3] | 4.904 | pass |
| T2-F3 (gate) | flat deficit <= 1e-9 | 2.0e-13 | pass |
| T2-F4 | S^3 Regge sum = 6 pi^2 r within 3%, mean deficit > 0 | 0.9949; +0.0110 | pass |
| T2-F5 | mass spread from counts >= 10x that from deficits | 165x | pass |
| T4-F1 | E(t) at n = 12 falls monotonically (minimum at the largest t) | yes, t = 2 | pass |
| T4-F2 | E(n) at t = 0.5 monotonic | falls, -22.09 per added site | pass |
| T4-F3 | per-site Casimir part below the n = 32 value for all n < 32 | yes (-6.4e-3 at n 2, -3.0e-7 at n 12) | pass |

## Numbers
- 3D Poisson-Delaunay (20,000 points, 66,984 interior edges): tetrahedra per edge 5.25 +- 1.59, range 3-15.
- 4D (20,000 points, 43,761 interior triangles): 4-simplices per triangle 4.90 +- 1.49, range 3-14. Lightest ring
  mass 2t sin(pi/2n) at t = 0.5: 0.112-0.500, standard deviation of ln(mass) 0.28.
- Triangulated S^3, r = 1, 4,000 points (26,639 tetrahedra, 30,639 edges): cells per edge 5.22 +- 1.56; deficit
  +0.0110 +- 0.0110 rad; mean mass shift -0.17%. The deficit grows like curvature x spacing^2, so on any sample fine
  enough to be smooth it stays far below the count spread.
- Ring vacuum (light field, theta = pi, per 4D cell): E(t, n = 12) from -261.3 (t 0.05) to -302.0 (t 2); E(n, t 0.5)
  = -22.09 n plus a Casimir part that falls from -6.4e-3 (n 2) to -3e-7 (n 12) per site.

## What it means
- Option 2 (ring length from the substrate): **drop as a mass mechanism.** The count is real and the curvature coupling
  is real, but random hinges give lattice-scale masses with a broad spread, and curvature is a tiny correction. A
  definite mass would need a rule that locks n_h, which the random substrate does not have.
- Option 4 (balance): **drop without an added term.** There is no balance from the vacuum alone. The steady fall with
  ring size is the uncancelled vacuum energy, so this is the same job the regulators did on the gravity side (J3).
- Counting weight of a hinge loop (needed for universal fall): not computed. It is moot after the above.
- Where EX-GC170 stands: the only surviving route is the combined 1b + 3 rule from the desk checks (a true spinor
  following its cell through a winding-2 shape cycle per tick). It gives a mass with no regulator and correct fall,
  but it does not yet fix n, t or the winding, and it gives no localized particle. The regulators' gravity-side jobs
  remain open.

## Reproducibility and deviations
`python src/exgc170_t2t4.py` (about 100 s on one core). Samples drawn with numpy seed 20261222; Delaunay and hull by
scipy/qhull. Platform: Linux cloud container, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. Deviation (stated in the frozen
spec): fresh qhull samples instead of the GC137 periodic builder, with interior hinges only (3 spacings from the faces).
Same-author analysis: the forecasts and gates are internal checks, not an independent recomputation.
