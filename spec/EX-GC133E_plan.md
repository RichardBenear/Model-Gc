# EX-GC133 Stage E plan: the random-substrate test in 4D (Hodge forms) — EXPLORATORY

Status: frozen before production (this commit). PI go-ahead 2026-12-10 00:24 UTC ("go ahead with the 4D forms test");
no cap named, so the default exploratory cap of 2 core-h applies (in-run stop 1.85). Cloud. CVM, our construction.
Claude: all roles.

## Question
Stage D showed that, in 2+1D, a Poisson Delaunay-in-metric substrate has no extensive uniform-strain
(graviton-mass-type) term, while the regular lattice does. Does the same hold in 4D (3+1D Euclidean)?

## Engine (src/exgc133e.py, general dimension; src/exgc133f.py, Bloch sums for the regular lattice)
- Same construction as Stage B/D: count star on vertices, Whitney mass matrices for 1- to 3-forms, 1/volume on
  4-simplices. W = −Σ_k log det(Δ_k + m²) via coexact SPD pieces (CHOLMOD, installed for this stage).
- Checks done: d = 3 reproduces the 3D engine (≤ 3e-11); in 4D the SPD route equals the full block-matrix route
  (1e-10 on W ~ 7e4); d∘d = 0; Bloch equals the direct engine on the regular lattice (exact to print precision).
- Element keys now use integer periodic image offsets (a first version rounded coordinates and broke d∘d on random
  complexes; caught by the gates before any use).
- Regular lattice: Kuhn triangulation (24 simplices per hypercube), connectivity fixed. Random: Delaunay of the
  strained Poisson points, so it is intrinsic.

## Design
- Masses 1.0 (+1); PV 1.3, 1.6, 1.9 (weights as Stage D; STr 1 = M² = M⁴ = 0, which also cancels the 4D divergences).
- Off-diagonal (xy) shear ±0.3 at fixed volume, plus 0. Diag channel not run (its lattice finite-box tail at L 4 is
  +0.013 on 0.005, too large to read).
- Box L 4 (≈ 256 points), 48 Poisson samples (seeds SeedSequence(20261209, (1335, 4, k))). Cost about 120 s per sample,
  1.6 core-h. L 5 costs ~8× more per sample and is left out under this cap.
- Lattice reference (exact Bloch, dev; recorded again by the gates), off: L 4 0.00978, L 5 0.01051, L 6 0.01100,
  L 8 0.01132, L 10 0.01137 (large-box value ≈ 0.0114; the L 10 value from the gates is used as K_R(∞); L 8→10 changes it by 0.4%).
- Development (6 throw-away Poisson samples at L 4, other seeds): off −0.0022 ± 0.0026 (sd 0.0063); diag 0.0112
  (the diag tail at L 4 is large on both substrates).

## Gate
G1: direct (sparse) regular-lattice K at L 4 equals the Bloch value, ≤ 1e-6 relative.

## Frozen forecasts
- E1 (no extensive term on the random substrate): |mean K_P| ≤ 3 SE + |K_R(4) − K_R(∞)| (the lattice's own L 4 tail,
  ≈ 0.0016, as allowance for the random substrate's unknown tail).
- E2 (the substrates differ): K_R(4) − mean K_P ≥ 5 SE.
Reported: mean K_P / K_R(∞), sd, element counts.

## Recompute
src/exgc133g_recompute.py: per-flavour sums from raw records, 10% trimmed mean with bootstrap SE and median, E1–E2
re-evaluated; plus the block-matrix W (independent factorisation, SuperLU) for 2 samples at ε = 0 and +0.3.

## Consequence
If E1 and E2 hold, the 2+1D result carries to 4D for Hodge forms. The remaining step to the CVM design is the
4D random spinor substrate (spin connection from simplex frames), a multi-day build.
