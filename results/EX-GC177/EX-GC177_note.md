# EX-GC177 — Uniform springs on the random 4D substrate

2026-12-24 · EXPLORATORY · Claude · CVM, our construction · PI CLOSED 2026-12-24 03:35 UTC ("close 176 and 177").
[Plan](../../spec/EX-GC177_plan.md) (committed 4da68f36 before the run). Code `src/exgc177.py` → [G0.json](G0.json),
[results.json](results.json); post hoc `src/exgc177_posthoc.py` → [posthoc.json](posthoc.json). Cost about 0.15 cloud
core-h (own stop 0.5, default cap 2).

## Conclusion
**The spring idea does not survive the move to the random substrate.** The GC176 match was one lattice artefact
cancelling another.
- Springs whose rest lengths follow the current geometry, with the network rebuilt as the points move (the intrinsic
  rule), give **no** uniform-shear term on random points (post hoc: mean change 0.0000 +- 0.0014 per vertex at
  eps 0.1). That is the same as the random-substrate fermion (GC137). There is nothing to cancel and nothing added.
- Springs whose rest lengths remember the reference sample act as an elastic solid with a preferred shape. They give
  a clear, extensive shear term per vertex, which is a new graviton-mass term. So the variant that "worked" on the
  regular lattice would bring the problem back on the random one.
- On the random substrate the bosons are still needed for the odd-in-mass and ripple (k^2) parts (GC174X), not for
  the uniform term. Displacement springs don't address those.

## Registered results (fixed connectivity, eps = +-0.01, 8 seeds per box)
| box L | vertices | fixed rest lengths c | relaxed rest lengths c |
|---:|---:|---:|---:|
| 4 | ~256 | +0.5845 +- 0.0018 | -0.4737 +- 0.0014 |
| 5 | ~625 | +0.5836 +- 0.0018 | -0.4739 +- 0.0012 |
| 6 | ~1300 | +0.5860 +- 0.0008 | -0.4761 +- 0.0005 |

(c = d^2F/d eps^2 per vertex; F = (1/2) ln det' of the spring Hessian.)

## Forecasts (frozen in the plan)
- G0 pinned-vertex determinant vs dense det': **pass** (3e-11).
- F1 relaxed averages to zero: **fail**. It is extensive and steady at -0.474 to -0.476 per vertex.
- F2 fixed positive, > 5 SE: **pass**.
- F3 fixed extensive (L 6 vs L 4 within 20%): **pass** (ratio 1.003).

## Why F1 failed (post hoc, after scoring)
The desk argument behind F1 (a sheared Poisson process is again a Poisson process) applies to the rule as a whole,
including the network rebuilding itself when points move. The registered method held the connectivity fixed. That
is exact for an infinitesimal shear of one sample, but a spring network with one stiffness per edge jumps when a
Delaunay edge flips. Unlike the fermion's Voronoi weights, a spring does not fade to zero as its dual facet closes.
Across many samples, the flips cancel the smooth curvature. By eps 0.1 about 4% of edges have been replaced (874 edges added or removed).

Check (L = 5, 8 seeds, network rebuilt from the sheared physical points at finite eps):

| | eps 0.1 | eps 0.2 |
|---|---:|---:|
| relaxed, network rebuilt | -0.0001 +- 0.0014 | -0.0018 +- 0.0018 |
| relaxed, fixed connectivity | -0.0025 +- 0.0001 | -0.0095 +- 0.0002 |
| fixed rest lengths, network rebuilt | -0.0078 +- 0.0015 | -0.0337 +- 0.0020 |
| fixed rest lengths, fixed connectivity | +0.0031 +- 0.0002 | +0.0119 +- 0.0004 |
| edges added or removed | 874 | 1741 |

Relaxed and rebuilt matches zero, as the desk argument says. With fixed rest lengths, the term stays nonzero and
grows as eps^2 either way. Its sign depends on whether new edges get rest lengths from the reference coordinates.
Either sign is a preferred-shape (elastic) term.

## Limits
Springs are one displacement cost; the fermion side is taken from GC137 (PV-paired), not recomputed. Boxes 4-6
only. The post hoc rebuild uses finite eps, so it measures the averaged energy change, not a curvature at one point.
