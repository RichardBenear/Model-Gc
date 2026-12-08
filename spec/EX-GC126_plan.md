# EX-GC126 plan — a consistent periodic spinor vertex, then the exact spectral-weight test again

2026-12-08 | EXPLORATORY | Claude | Richard: "close gc125 then go ahead with the suggested next step" (19:16 UTC). No cap named, so the default **2 core-h** applies; in-run stop 1.9. Cloud. CVM, our construction.

## Why, and a correction to GC125's diagnosis

GC125 found that the spinor response Π(Q) jumps at the zone edge, Q = π. The jump gives a mass-independent 1/τ² tail that dominates the spinor time correlator and blurs the sign test. GC125 put this down to V_R not being periodic. Development for this plan (dev 0.01 core-h) refines that:
- **The Hodge vertex** places the metric perturbation h at cell centres, with phase e^{it·(y+½)}. That phase flips sign under t → t + 2π.
- **GC116's V_R** differences h between integer sites, i·2 sin(t_b/2) e^{iΣt/2}. That phase does not flip.
- **Each vertex alone** gives a periodic Π, but their **cross term** flips sign, so the full spinor Π is not periodic.

**Consistent form (`src/exgc126.py`, `VRp`):** take the centred difference of the centre-placed h, i sin(t_b) e^{iΣt/2}. This agrees with GC116's vertex to O(t²): the block difference is t²/8, about 3e-4 at t = 0.05. The vertex depends only on the external momentum, so GC116–124's long-wavelength results (q ≤ 0.15) change by at most a few parts in 10³ of the V_R part. Development check on a small lattice (Ls 4, T 16, m 0.2): the jump Π(π + δ) − Π(π − δ) is −0.046 for the old vertex and 1e-17 for the new one.

## Method

GC125's exact periodic-time lattice unchanged: T = 64 antiperiodic, mapped space Ls = 12, Q_n = 2πn/T for n = 0…32, C(τ) by inverse transform, even τ only. Series with the new vertex: spinor m 0.1 × and +, spinor m 0.2 ×. The Hodge control does not use V_R, so its GC125 records (which passed P1) are reused, not rerun.

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| G0 | \|C(τ)\| ≥ 1e-10 \|C(0)\| for even τ ≤ 32; imaginary parts ≤ 1e-12; zone-edge jump \|Π(π + δ) − Π(π − δ)\| ≤ 1e-12 for spinor m 0.1 × (one extra evaluation) | high |
| P2 | **Spinor weight positive:** each series keeps one sign for even τ 4–30, and every Hankel window [C(τ₀ + 2i + 2j)], i, j = 0…3, τ₀ = 4…18, has min eigenvalue ≥ −1e-8 × max | moderate–high |
| P3 | **The tail is now fermion pairs:** effective energy ½ ln[C(16)/C(18)] ≥ 0.9 × 2m for both masses (≥ 0.18 for m 0.1, ≥ 0.36 for m 0.2) | moderate |

## Frozen reading

- **G0, P2, P3 pass.** The spinor-coupled lattice fermion has positive TT spectral weight in both polarisations, and the correlator is made of fermion pairs. Below the first PV threshold only these fields contribute. Together with GC124 B3 (normal-residue graviton on the light cone, no other zero below 1.8μ), the spinor + PV tensor sector has no ghost below the regulator scale. That is the claim the paper can make, with the PV sector negative-norm by construction.
- **P2 fails.** The spinor fermion carries negative weight: no ghost-free claim.
- **P3 fails, P2 passes.** Some non-pair tail remains, so P2 is not clean. Report what dominates.
- **G0 fails.** Unresolved; fix the vertex before reading.

## Budget

99 jobs at about 27 s = 0.75 core-h, plus one zone-edge evaluation. Cap 2, stop 1.9.
