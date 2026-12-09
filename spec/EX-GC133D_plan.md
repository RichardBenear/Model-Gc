# EX-GC133 Stage D plan: does a random substrate remove the lattice's extensive uniform term? — EXPLORATORY

Status: frozen before production (this commit). PI go-ahead 2026-12-09 23:07 UTC ("go ahead with the next idea";
the proposed cost was 2–4 core-h, so cap 4, in-run stop 3.6). Cloud. CVM, our construction. Claude: all roles.

## Question
Stage C showed the regular 3D lattice's PV-balanced Hodge Dirac–Kähler vacuum has an extensive (graviton-mass-type)
uniform-strain term, plus a finite-box tail. Does the Poisson, Delaunay-in-metric substrate lack the extensive term?

## Desk forecast
For the intrinsic Poisson substrate, the expected W depends only on the torus's flat geometry. In infinite volume the
substrate is statistically isotropic, so the extensive response to a volume-preserving shape change is exactly zero in
expectation. Only a finite-box tail (∝ e^{−mL}) can remain.

## Design (chosen with exact lattice sums before freezing; values in gates.json)
- Masses: 1.0 (+1); PV 1.3, 1.6, 1.9, weights −2.4375, +1.9714, −0.5339 (STr 1 = M² = M⁴ = 0). These are heavier than
  Stage B's, so the tail is small at L 10–12.
- Strain ±0.3 (diag, off) and 0. Stage B showed the PV residual roughness barely depends on strain, so a larger
  strain cuts the curvature noise. The lattice reference uses the same finite difference (Bloch, exact).
- Lattice reference, K_R per volume: L 10 diag 0.001356, off 0.003971; L 12 0.001165, 0.003991; L ∞ (64) 0.001126,
  0.003994. Off is the clean target (tail < 1%).
- Poisson samples: 40 at L 10, 16 at L 12 (src/exgc133d.py; seeds SeedSequence(20261209, (1334, L, k))).
- Gate G1: sparse regular-lattice K equals the Bloch value at L 10, ≤ 1e-6 relative (1.1e-9, 4.7e-11: pass).

## Frozen forecasts
- F1 (no extensive off term): |mean K_P(off)| ≤ max(3 SE, 0.1 K_R(∞, off) = 0.0004) at L 10 and 12.
- F2 (no extensive diag term): |mean K_P(diag)| ≤ 3 SE + |K_R(L) − K_R(∞)| (the lattice tail as allowance) at L 10, 12.
- F3 (the substrates differ): K_R(L, off) − mean K_P(off) ≥ 5 SE at L 10 and 12.
- F4 (noise is local): sd(K_P) at L 12 / L 10 in [0.5, 0.95] in both channels (V^{-1/2}: 0.76).

## Recompute (src/exgc133d_recompute.py)
Per-flavour sums redone from raw records; 10% trimmed mean with bootstrap SE and the median; F1–F3 re-evaluated.

## Cost
L 10: 5 W sets × ~17 s; L 12: 5 × ~52 s → about 2.1 core-h, ~2.5 with parallel slowdown.

## Consequence
If F1–F3 hold, the random intrinsic substrate removes a genuine lattice graviton-mass-type term in 2+1D. That is
the go signal for the 4D random spinor build. If F1 fails, randomness alone is not enough.
