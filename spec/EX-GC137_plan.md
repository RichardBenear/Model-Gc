# EX-GC137 Stage A plan: 4D random spinor substrate, flat checks and strain response (EXPLORATORY)

CVM, our construction. Design: `spec/EX-GC137_design.md`. PI go-ahead 2026-12-11 15:19 UTC ("Plan and run Stage A,
cap 2 core-h", decision card). Frozen before production; production records start only after this file is committed.

## Question
Does a Wilson-Dirac vacuum on 4D Poisson-Delaunay points (no labels) respond to a change of torus shape like the
continuum, with no extensive (volume-proportional) shape term, while a labelled hypercubic grid has one?

## Engine (src/exgc137.py), as built in development
- Points: Poisson, unit density, on the 4-torus R^4 / B Z^4, B = L diag(e^eps, e^-eps, 1, 1). Periodic Delaunay in the
  metric (qhull, margin 3.5 length units), re-linked at every eps (same fractional points).
- **Weights are the true Voronoi facet volumes** |*e_ij| (convex hull of the circumcentres of the simplices around
  the edge, in the bisector hyperplane); V_i = sum l |*e| / 8 = Voronoi cell volume. Development change from the
  design note: the P1 finite-element weight is NOT the Voronoi weight in 4D (47% of P1 off-diagonal weights had the
  wrong sign on a Delaunay mesh); the Voronoi weights are all >= 0 (0.02% zero).
- Operator K = sum_edges (|*e|/2)[gamma.n U + r(1 - U)] + m V (4-component, Euclidean Hermitian gammas), r = 1, global
  frames (flat), antiperiodic spinors in all four directions (edge signs). ln|det K| by sparse LU (COLAMD).
- Labelled control: hypercubic grid with spacings a_mu = diag(B)/L, i.e. its own Voronoi boxes (the standard Wilson
  fermion on a rectangular lattice), evaluated exactly by Fourier (`grid_fourier`), cross-checked against the sparse
  engine.
- Vacuum: PV set carried over unchanged from GC136: m (0, 0.6, 0.9), c (1, -1.8, 0.8) (STr M^0 = STr M^2 = 0).
- Exact target: continuum finite-size part for each mass from the image sum with Bessel K_2
  (`cont_F`; m = 0 gives Delta(0.3) = 0.596180). Because the PV partners are not heavy at L 4-6 (mL ~ 2-5) they carry
  their own finite-size response, so the target is the **PV-combined** continuum value at each L:
  L4 0.0549, L5 0.1058, L6 0.1690 for eps = 0.3 (-> 0.596 as L grows). Grid (exact): 2.375, 5.458, 10.872, i.e. an
  extensive term 8.7e-3 L^4 (8.0e-3 as L -> infinity); 50x the target at L5.
- Observable per sample: Delta = (F(+0.3) + F(-0.3))/2 - F(0), F = sum_k c_k ln|det K(m_k)|.

## Development (disclosed)
Dev seeds 137900000+ (not reused). 4 samples at L4 and 3 at L5 were looked at before this plan with the PV set above:
L4 Delta 0.059 +- 0.024 (target 0.055), L5 0.23 +- 0.055 (target 0.106); per-sample sd 0.05 (L4), 0.10 (L5).
The grid numbers above are exact and were computed before freezing. Cost: L4 ~15 s, L5 ~50 s, L6 ~150 s per sample
(3 strains x 3 masses); L7 sparse LU 65 s per log-det (too costly). Dev compute ~0.55 core-h (counted in the cap).

## Production (seeds 137000000 + 1000 L + s)
- gate job (L5, seed s = 999), 2 spectrum jobs (L5, s = 900, 901, unstrained), random tori: L4 80, L5 40, L6 6 seeds.
- 4 workers, cloud. In-run stop at 1.40 core-h of production (cap 2 including dev). Estimate 1.2 core-h.

## Gates
- G1: hop anti-Hermitian <= 1e-12; random-Spin(4)-frame gauge copy ln det <= 1e-8; sparse vs dense LU <= 1e-8;
  sum of simplex volumes and of V_i = L^4 to 1e-9 (gate and every record); grid sparse vs Fourier <= 1e-8;
  image sum R 10 vs 14 <= 1e-6.
- G2: zero-weight edge fraction <= 1e-3 in every record.

## Forecasts (scored)
- S1 free spectrum: Wilson (r = 1, m = 0) lowest 64 singular values of V^-1/2 K V^-1/2, mean / (2 pi / L) in
  [0.8, 1.4] for both spectrum seeds (continuum: 64 values at 2 pi/L; exact grid gives 1.11).
- S2 doublers: naive (r = 0) has >= 8 singular values below 0.5 (2 pi / L); Wilson has none.
- T1 (main) no extensive shape term: from the L4 and L5 random means, a = (Delta5 - Delta4)/(5^4 - 4^4) satisfies
  |a| <= 8.7e-4 (one tenth of the grid's 8.7e-3), and Delta_rand(L5)/Delta_grid(L5) <= 0.1.
- T2 continuum size: Delta_rand / Delta_target in [0.5, 3] at both L4 and L5 (a loose band: at L 4-5 the lowest
  antiperiodic mode has |p| ~ 1.3-1.6 per mean spacing, so discretisation is large; the pilot hints ~2 at L5).
- Readings (not scored): L6 ratio (6 seeds), whether a differs from 0 by more than 3 SE, per-sample noise vs L.

## Recompute (separate path, src/exgc137_recompute.py)
Rebuild 6 random records (2 per L) from their seeds and recompute ln det by dense slogdet; recompute the Voronoi
volumes from scipy.spatial.Voronoi cell volumes (convex hulls of Voronoi regions, central copy) for 2 records;
recompute the continuum targets by direct quadrature of the heat-kernel t-integral image by image; recompute the
grid by the sparse engine at L4/L5. Agreement required: ln det 1e-8, V_i 1e-8 relative, targets 1e-6.

## What the outcomes would mean
- T1 pass: the random substrate's vacuum has no extensive shape term (no graviton-mass-like term), unlike the
  labelled grid, now in 4D. T1 fail: the 4D random vertex construction carries a local shape term; rethink weights.
- T2 is only a coarse size check; a real continuum-limit test needs L >= 8, which needs Stage B's stochastic methods.
