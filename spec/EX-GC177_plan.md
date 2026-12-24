# EX-GC177 plan: uniform springs on the random 4D substrate

2026-12-24 · EXPLORATORY · Claude · CVM, our construction. Written and committed before the run.
PI go-ahead: "try the spring idea" (Richard, 2026-12-24 01:31 UTC), the follow-up named in the
[EX-GC176 note](../results/EX-GC176/EX-GC176_note.md). Cap: exploratory default 2 core-h; own stop 0.5 cloud core-h.

## Question
EX-GC176 found that event-displacement springs with fixed rest lengths cancel the regular-lattice Wilson fermion's
uniform-shear term at a tuned stiffness ratio. On a random Poisson-Delaunay substrate every edge follows one rule
(one stiffness, which drops out), so there is nothing to tune. What uniform-shear coefficient do the springs give there?

## Expectation set out before running (desk argument)
A volume-preserving linear map of a Poisson process is again a Poisson process of the same density. So any vacuum
term that depends only on the current geometry has an ensemble-mean uniform-shear coefficient that vanishes in large
boxes; only the torus-shape (finite-box) part survives. GC137 found exactly this for the PV-paired Wilson fermion on
this substrate (extensive coefficient 0.4% of the regular grid's, consistent with zero). Therefore:
- springs whose rest lengths follow the current geometry ("relaxed") should also average to zero;
- springs whose rest lengths remember the reference sample ("fixed") are an elastic solid with a preferred shape.
  They should give a nonzero, extensive shear term. That is a new graviton-mass term, not a cancellation.
If this holds, the GC176 match was one lattice artefact cancelling another, and the random substrate does not need
these bosons for the uniform term at all.

## Prior-work check
```
Prior-work check
- Question: what uniform-shear vacuum term do uniform Delaunay springs give on the random 4D substrate?
- Searches run: build_catalog --search phonon; spring; displacement; elastic; uniform shear; graviton mass; Poisson.
- Closest earlier studies:
  GC176 (closure pending): fixed-rest-length springs cancel the regular-lattice fermion shear term at tuned k2/k1 ~ 2.
  GC137 (PI CLOSED): random-substrate PV-paired fermion has no extensive uniform-shape term (0.4% of grid).
  GC133D/E (PI CLOSED): same for 2+1D and 4D Hodge fields. GC151: added spacing brings the term back.
  GC159-P24 (Codex, open): moving cells ~ a coordinate change at long wavelength.
- What is new: displacement (spring) modes on the random substrate; fixed vs relaxed rest lengths.
- Could existing data answer it? partly (the Poisson-invariance argument above; GC137 for the fermion side).
- Would the result change our direction? yes: it decides whether event-wobble bosons are needed or harmful on the
  random substrate.
- Class: extension.
- Recommendation: run, small.
```

## Method
- Points: Poisson, density 1, periodic 4D box of side L (L = 4, 5, 6), 8 seeds per L (seed = SeedSequence
  [20261224, 177, L, s]). Periodic Delaunay by padded replicas (scipy Delaunay); edges = unique periodic edges.
- Shear: constant metric M(eps) = [[a, eps], [eps, a]] in the (x0, x1) block, a = sqrt(1 + eps^2), det 1 (the GC147
  'uni' metric). Physical edge vectors l = M^(1/2) (x_j + L o - x_i).
- Springs: one stiffness on every edge (drops out). Hessian H = sum_e [l^ l^T + (1 - l0/|l|)(I - l^ l^T)] blocks;
  fixed: l0 = flat length; relaxed: l0 = |l|. F = (1/2) ln det' H per vertex; det' by pinning one vertex (removes
  the four translations; constant offset independent of eps, checked against dense eigenvalues at L = 4).
- Coefficient c = d^2 F / d eps^2 at 0 (eps = +-0.01, central difference, fixed connectivity; Delaunay flips do not
  occur at small enough eps generically). Report mean and standard error over seeds.
- Reference: the GC176 regular-lattice fixed-rule value (+1.80 per site at k2/k1 = 2) and fermion value (-1.76 to
  -1.88 per site); the regular lattice uses a different shear axis, so compare magnitudes only.

## Forecasts (frozen)
- F1 relaxed: |mean c| < 3 SE at every L, or |mean c| < 0.1 x |mean c (fixed)| at the same L.
- F2 fixed: mean c > 0 and > 5 SE at every L (an elastic shear modulus, extensive).
- F3 fixed is extensive: mean c per vertex at L = 6 within 20% of L = 4.
- G0 gate: pinned-vertex ln det matches the dense det' up to an eps-independent constant (difference of second
  derivatives < 1e-8 relative) at L = 4, one seed.

## Cost
Delaunay of ~1.3e4 padded points (L = 6) and sparse LU of 5,184 x 5,184: seconds per build. Total well under 0.1 core-h.

## Not claimed
Springs are one displacement cost. No fermion is recomputed here (GC137 supplies that side). Only Richard closes this
study and approves compute.
