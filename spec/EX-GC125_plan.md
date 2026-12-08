# EX-GC125 plan — sign of the CVM tensor spectral weight on an exact periodic time lattice

2026-12-08 | EXPLORATORY | Claude | Richard: "go ahead" (18:36 UTC), after GC124's note named a higher-precision spectral-weight test as the next step. No cap named, so the default **2 core-h** applies; in-run stop 1.9. Cloud. CVM, our construction.

## Why

GC124's Euclidean-time test (B1, B2) failed its gate: on the mapped L = 20 grid, C(τ) for τ ≥ 6 sat at the grid-error floor, so neither the Hodge control nor the spinor flavours said anything about the sign of the spectral weight. That sign is what a ghost-free claim for the spinor + PV tensor sector still lacks (GC124 B3 already shows a normal-residue graviton on the light cone in both polarisations).

## Method (the fix)

Put the loop on a lattice whose time direction is exactly periodic: T = 64 points, uniform, antiperiodic for the fermions (p₀ = 2π(n + ½)/T). Space keeps the mapped grid (a = 0.9, Ls points per axis). External Q_n = 2πn/T then lands on the grid, and C(τ) = (1/T) Σ_n e^{iQ_nτ} Π(Q_n) is the finite-T lattice correlator itself: no quadrature in time or in Q. Positive spatial weights are a legitimate sum over spatial modes, so the sign test is exact up to round-off at any Ls.

Engine `src/exgc125.py` (`respT`): exgc116.resp's operator and vertex with this grid. Development check (0.01 core-h): with the time axis mapped instead it reproduces exgc116.resp to 1e-16; one job at Ls 12, T 64 takes 27 s.

Series (Q_n, n = 0…32; Π is even in Q):
- spinor m 0.1, × (xy) and + ((xx − yy)/√2); spinor m 0.2, ×; all at Ls 12;
- Hodge control m 0.1, × at Ls 12 (known negative-norm: Weyl coefficient −56, GC115);
- spinor m 0.1, × at Ls 14 (spatial check).

For positive spectral weight (reflection positivity), C(τ) on even τ is a positive combination of real exponentials, including the finite-T terms. So C keeps one sign, and every Hankel matrix [C(τ₀ + 2i + 2j)], i, j = 0…3, is positive semidefinite. Even τ only, so lattice (−1)^τ partners drop out; τ ≥ 4, so contact and low-order local terms drop out.

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| G0 | Resolution: \|C(τ)\| ≥ 1e-10 \|C(0)\| for every even τ ≤ 32, and imaginary parts ≤ 1e-12 | high |
| P1 | **Control discriminates:** the Hodge series shows negative weight, i.e. its C(τ) has the opposite sign to the spinor m 0.1 × series at some even τ in 4–30, or some 4 × 4 Hankel window (τ₀ = 4, 6, …, 18) has min eigenvalue < −1e-8 × max | moderate |
| P2 | **Spinor weight positive:** for spinor 0.1 ×, 0.1 + and 0.2 ×, C(τ) has one sign for all even τ in 4–30, and every Hankel window (τ₀ = 4…18) has min eigenvalue ≥ −1e-8 × max | moderate–high |

Reported, not scored: effective energies ½ ln[C(τ)/C(τ + 2)] against the two-fermion threshold; the Ls 12 vs 14 change; the same tests on the Ls 14 series.

## Frozen reading

- **G0, P1, P2 pass.** The test discriminates, and the spinor-coupled lattice fermion has positive TT spectral weight in both polarisations. Below the first PV threshold only these physical fermions contribute, so with GC124 B3 the spinor + PV tensor sector is ghost-free below the regulator scale. Negative norm sits only in the PV sector, by construction.
- **P1 fails.** The test does not tell positive from negative norm here, and P2 cannot support a claim.
- **P2 fails (P1 passing).** The spinor lattice fermion carries negative weight somewhere. The paper must not claim ghost-free.
- **G0 fails.** Unresolved.

## Budget

165 jobs: 4 series × 33 at Ls 12 (27 s each) = 0.99 core-h, plus 33 at Ls 14 (about 43 s each) = 0.39 core-h, for about 1.4 core-h in all. Cap 2, stop 1.9.
