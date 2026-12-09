# EX-GC133 Stage B plan: uniform strain of a 2+1D random substrate with a PV-balanced vacuum — EXPLORATORY

Status: frozen before production (this commit). PI go-ahead 2026-12-09 21:35 UTC ("go ahead with stage B"); no cap
named, so the default exploratory cap of 2 core-h applies (in-run stop 1.9). Cloud. CVM, our construction. Claude:
design, code, run, analysis.

## Why this step
Stage A (1+1D) showed that a pure relabelling is free on a Poisson substrate built intrinsically. The full 4D build
(random spinor substrate) is multi-day, and the plan named its main risk: does the *random* part of the vacuum's
response cancel across Pauli–Villars (PV) flavours the way the mean does? This step measures exactly that, in the
cheapest dimension where it is non-trivial (3D, i.e. 2+1D Euclidean), with all form degrees (Hodge Dirac–Kähler, DK).
The observable is the uniform traceless strain of the torus at fixed volume, the channel that carries the lattice
graviton-mass artefact on regular lattices (GC113–GC124). For a covariant vacuum it costs nothing except exponentially
small finite-size terms.

## Engine (src/exgc133b.py)
- Complex: Poisson points (density 1) in a periodic box B = L·A, A = exp(ε S), S traceless unit (diag: (1,−1,0)/√2;
  off: xy shear/√2). P: Delaunay in the strained metric (intrinsic; flips happen as ε changes). R: cubic grid with the
  Freudenthal 6-tet split, connectivity fixed (labelled).
- Stars: 1 per vertex (count), Whitney 1- and 2-form mass matrices, 1/volume on tets.
- W(m) = −Σ_k log det(Δ_k + m²) by an SPD Hodge reduction (checked against the full block matrix).
- Flavours: m = 0.5 (weight +1) and PV 0.8, 1.1, 1.4 with weights −2.1818, +1.56, −0.3782 (STr 1 = M² = M⁴ = 0).
- Per sample: ε ∈ {±0.05, ±0.1, ±0.2} in both channels, common random numbers (same points for all ε).
- Samples: P at L 8 (40) and L 10 (16); R at L 8 and 10.

## Development (throw-away, L 8, 4 Poisson samples, not scored)
- R: per-flavour uniform curvature 5.4–7.9 per volume; PV sum 0.0099 (diag), −0.0009 (off): a non-zero, anisotropic
  artefact.
- P: per-flavour finite-difference curvatures are huge and random (−280 to +280) and depend on ε. The cause is that
  the 3D Whitney/Delaunay vacuum jumps when a tetrahedral flip happens (unlike 2D, where cocircular flips are
  continuous). The jumps are almost the same for every mass, so the PV sum cancels them to ~1e-4. The PV residual is
  0.005–0.07 at ε 0.05 and smaller at ε 0.1.

## Gates (run before production; gates.json)
G1 block-matrix route = SPD route ≤ 1e-9 (2.2e-16); G2 zero modes at m = 0 equal the torus Betti sum 8 on R (L 3) and
P (L 4) (8, 8); G3 W invariant under a rigid periodic translation of the points ≤ 1e-9 (0.0). All pass.

## Frozen forecasts (scored by `python src/exgc133b_run.py score`)
K = 2b from a least-squares fit a ε + b ε² + c ε³ of ΔW_PV/V over the six strains. ΔW = W(ε) − W(0).
- B1 (labelled artefact): R PV curvature |K_R(diag)| ≥ 0.005 and ≥ 2 |K_R(off)| at L 8 and 10.
- B2 (no uniform term on average): for P, the sample mean of K is within 3 standard errors of 0, both channels, L 8 and 10.
- B3 (roughness cancels across flavours): sd(ΔW_PV(ε=0.1)/V) ≤ 1e-3 × sd(ΔW_{m=0.5}(ε=0.1)/V), both channels, L 8 and 10.
- B4 (roughness is local): sd(ΔW_PV(0.1)/V) at L 10 over L 8 in [0.50, 0.93] (independent local jumps: (8/10)^{3/2} = 0.716).
- B5 (jumps are lattice-scale): sd(ΔW_{1.4}(0.1))/sd(ΔW_{0.5}(0.1)) in [0.97, 1.05], both channels, both L.
Reported, not scored: sd of ΔW_PV versus ε (√ε for jumps, ε² for smooth random curvature), mean flip counts,
per-flavour R curvatures, the size of the P roughness relative to the R artefact.

## Recompute (src/exgc133b_recompute.py)
Separate estimators from the raw records: curvature from the ε = ±0.1 central difference and robust spreads
(1.4826 × median absolute deviation), re-evaluating B1–B5; plus the block-matrix W for 4 L 8 samples at ε = ±0.1
(diag), compared with the records (≤ 1e-9 relative).

## Cost
Timed: L 8 one W set (4 masses) 2.2 s, L 10 17 s → about 1.4 core-h, ~1.6 with parallel slowdown. In-run stop 1.9.

## What would follow
If B2–B4 hold, the random substrate removes the uniform artefact on average and its PV-balanced roughness is a small,
local noise, which is the go/no-go input for the 4D random spinor build. If B3 fails, the roughness does not cancel
and a smoother intrinsic discretisation (e.g. a circumcentric or weighted-Delaunay Hodge star) would be needed first.
