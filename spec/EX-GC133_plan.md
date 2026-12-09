# EX-GC133 plan — does a random substrate remove the relabelling defect behind GC132's growing modes?

2026-12-09 | EXPLORATORY | Claude | PI request 20:37 UTC ("let's go ahead with the random Poisson substrate test"). **Not run.** Needs the PI's go-ahead and a cap: requested **0.5 core-h**, cloud (estimate ~0.2). Forecasts frozen with this commit. Development: one throw-away script, seconds, values quoted below. Counted-Vacuum Model (CVM), our construction.

## Summary first

GC132 traced the CVM's finite-spacing problem to **relabelling non-invariance**. On the regular counted lattice, a pure relabelling of events (a coordinate change, which in GR costs nothing) has a small cost. That cost turns GR's constraint sectors into slowly growing modes. GC128 showed that in 1+1D a random substrate with one event per unit area removes the *uniform* shape cost that the regular lattice has.

**Desk result (Stage 0): on a random substrate, relabelling invariance is exact in expectation, provided two rules hold.**

1. Events are Poisson-distributed in **proper** volume (number = volume).
2. Everything the vacuum sees is built **intrinsically** from the geometry: connectivity from the geometry (Delaunay in the metric), not from labels, and edge lengths equal to true distances.

The argument: a relabelling φ maps such a substrate onto one with exactly the same statistics and exactly the same distances, so every vacuum cost is unchanged sample by sample. A labelled lattice fails rule 2 (fixed connectivity, fixed cell shape). A random point set with frozen connectivity also fails it.

**So the 1+1D question is not whether randomness helps, but which construction rules are needed and how big the leftover is when a rule is only approximate.** Development (L 16/32, three samples each, mass 0.5, strain 0.12) already shows the pattern. Values are the pure-relabelling cost K per unit area per strain², the GC128 normalisation:

| Substrate | Shift-type ξ_t(x) | ξ_x(t) | Longitudinal ξ_x(x) | Diagonal ξ_t(t + x) |
|---|---|---|---|---|
| R: regular, labelled connectivity | 0.276 | 0.278 | 0.617 | 0.460 |
| P-fix: random points, connectivity frozen from coordinates | 0.54 ± 0.16 | 0.50 ± 0.06 | 0.48 ± 0.15 | 0.56 ± 0.05 |
| P-int: random, Delaunay in the metric, GC128's midpoint-metric lengths | −0.002 ± 0.002 | −0.003 ± 0.004 | **−0.014 ± 0.001** | −0.010 ± 0.006 |

- **Randomness alone does nothing.** P-fix is as bad as the regular lattice.
- **Intrinsic connectivity removes almost all of it.** What is left on P-int scales as q². The longitudinal channel gives −0.0031, −0.0096 to −0.0144, and −0.048 at q = 0.20, 0.39 and 0.79, so K ≈ −0.08 q².
- That leftover is the error of the midpoint-metric length rule, of order (q × edge length)². It is the same order as GC132's defect, and **2–3 times larger** than the regular lattice's own q² part (R: about −0.03 q² after its uniform cost).
- **With exact distances it must vanish.** That is the clean test this plan registers.

**Why this matters for the mechanism goal.** If a random, intrinsic substrate makes relabelling free at every order, GC132's growing modes cannot arise there. Whatever remains is the substrate's randomness, a zero-mean disorder.

A desk estimate from GC124's numbers: for the Pauli–Villars (PV) balanced 4D vacuum, the disorder per wavelength-sized region is about |Π(0)| / (4π² F(0)) of the gravitational stiffness. That is ≈ 2×10⁻³ at s = 1 and ≈ 3×10⁻⁴ at s = 1/2. This **assumes** the random part balances across flavours the way the mean does, which is not yet shown.

## Stage A (this request): 1+1D, GC128 engine

**Engine.** `src/exgc128_vac.py` / `exgc128_geom.py`: Euclidean Dirac–Kähler vacuum, W = −2 log det(Δ₁ + m²), Whitney edge weights, counts 1 per vertex and ½ per triangle, torus, mass 0.5, nothing subtracted.

**Perturbation.** A pure relabelling φ(y) = y + (ε/|q|) sin(q·y) ê, with ε = ±0.12 and the symmetric second difference. Channels (ê, q̂):

- shift-type ξ_t(x): (t, x̂). This is the mixed time–space channel where GC132's deficit sits;
- ξ_x(t): (x, t̂);
- longitudinal ξ_x(x): (x, x̂);
- longitudinal ξ_t(t): (t, t̂);
- diagonal ξ_t(t + x): (t, (1,1)).

Momenta are q = 2πn/L with n = 1, 2, 4 (diagonal: n = 1, 2), at L = 32. The scaling checks add L = 16 and 48 at n = 1, and the longitudinal channel at L 48 n 3 (A5).

**Substrates.**

| | Points | Connectivity | Lengths |
|---|---|---|---|
| R | regular grid at its labels | fixed (the labelled lattice) | exact pull-back metric g = (∂φ)ᵀ∂φ, midpoint rule |
| P-fix | X = φ⁻¹(Y), Y flat Poisson (so X is Poisson in proper area) | Delaunay of X in coordinates, frozen | same metric, midpoint rule |
| P-mid | X = φ⁻¹(Y) | Delaunay in the metric (GC128 flips) | midpoint rule (GC128) |
| P-exact | X = φ⁻¹(Y) | Delaunay with the exact lengths | exact distances \|φ(x_j) − φ(x_i)\| (minimal image) |

Pairing: each random sample uses the same Y for +ε, −ε and the flat reference. This is common random numbers, so the random part cancels and only the construction's defect is measured. It is legitimate because X = φ⁻¹(Y) has exactly the number = volume statistics. Samples: 20 per (channel, q, L) for P-fix and P-mid, 10 for P-exact, and 1 for R (deterministic). Seeds: SeedSequence(entropy 20261209, spawn key (133, substrate, L, sample)), fresh, not the development seeds.

### Forecasts (frozen)

| | Prediction | Pass if | Confidence |
|---|---|---|---|
| A1 | **labels cost:** R keeps a relabelling cost in every channel | K_R ≥ 0.2 for all channels at n = 1, L = 32 | high |
| A2 | **randomness alone does not help** | P-fix mean ≥ 0.2 and ≥ 5σ in every channel at n = 1, L = 32 | high |
| A3 | **random + intrinsic + exact distances = free relabelling** | \|K_P-exact\| ≤ 1e-6 for every sample, channel, q, L | high (identity up to round-off and Delaunay ties) |
| A4 | **midpoint rule leaves an O(q²) defect** | P-mid longitudinal ξ_x(x): K/q² in [−0.16, −0.04] at n = 1, 2, 4 (L 32), and log–log slope of \|K\| vs q in [1.6, 2.4] | moderate |
| A5 | **the defect is a lattice-scale effect** | P-mid longitudinal at fixed q = 2π/16 (L 16 n 1, L 32 n 2, L 48 n 3): each within ±40% of the three-point mean (it depends on q × edge length, not on L; development gave −0.0144 and −0.0096 ± 0.004) | moderate |
| A6 | **all P-mid channels are small** | \|K_P-mid\| ≤ 0.05 K_R (same channel) at n = 1, L = 32 | moderate |

**Reported, not scored:**
- the R O(q²) part, K_R(q) − K_R(q → 0) from n = 1, 2, 4, per channel;
- the P-mid channel dependence of the q² coefficient (the shift channel looked smaller in development);
- flip counts;
- a Simpson line-integral length rule as a third length option (development only if time allows).

### Gates

- **G1.** P-exact flat reference equals the GC128 engine on the same Y to 1e-12.
- **G2.** The inverse map φ⁻¹ reaches |φ(X) − Y| ≤ 1e-12.
- **G3.** R at ε → 0 matches GC128's K_R(0) for the cv channel (0.6175 ± 0.5%), as an engine-continuity check.

### Cost

About 0.08 s per determinant at L 32 (development), so ~0.2 core-h for the whole job list. Cap requested 0.5 core-h, in-run stop 0.45.

### Recompute

The recompute will rebuild K with a least-squares fit over ε = ±0.06, ±0.12 (scorer: one second difference) and recompute P-exact with lengths from the Gram matrix of the displaced points (scorer: direct coordinates). Shared dependencies: the engine and the records.

## What the outcomes mean

- **A1–A3 pass (expected):** the 1+1D statement is exact. The relabelling defect is a property of labels, or of approximate distances, not of discreteness. A substrate of random events whose relations are intrinsic has no relabelling cost at any order, so GC132's mechanism for growing modes is absent there.
- **A4–A6:** these show how much an approximate distance rule costs. That matters for any later 4D build, since the error of the midpoint rule is the same order as GC132's deficit.
- **What 1+1D cannot show:** whether the random substrate still gives one G, light-speed tensor waves and small disorder. In 2D gravity has no propagating modes, and a covariant massive vacuum has no q² response at all.

## Stage B (outlined only, separate go-ahead): the 4D question

This would be a 4D random intrinsic substrate with the spinor + PV vacuum: Poisson events in a 4D box, Delaunay connectivity, a spin connection from simplex frames, and GC132's measures. It is a new engine and a multi-day build. Its main risk is the disorder estimate above, which assumes the PV balance of the random part.

A cheaper intermediate is a 2+1D Hodge Dirac–Kähler vacuum on Poisson points. In 2+1D gravity still has no waves, but the q² Einstein–Hilbert response is non-trivial, so one G and relabelling could both be measured. That intermediate would get its own plan.

## Parked (PI, 2026-12-09)

GC130/131's small negative frame-rotation term and its possible cosmological role.
