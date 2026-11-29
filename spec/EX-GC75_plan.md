# EX-GC75 — a bound knot as the gravitating body: lapse charge, shift source and a coasting knot

2026-11-29 | EXPLORATORY | Claude | **Plan only; not run.** Written at the PI's request (2026-11-29 17:23 UTC, "go ahead" to "write the plan for K1 and K2, with a K3 timing pilot"). The run waits for the PI's go-ahead. Requested cap: 2 core-h (expected about 1.3). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model (as in EX-GC26), not Model Gc.

## Why

66–74 used free Dirac wave packets as the bodies. They spread and carry stress, and 72–73 showed that this alone keeps the co-moving pair ratio R away from 1. GR's clean R = 1 holds for bodies in equilibrium, where the integrated stress vanishes (von Laue). A Skyrme knot is such a body: it is held together by its topology, and in the continuum its static stress integrates to zero by the Derrick balance E₂ = E₄. The knot is also made from the substrate field itself, which is closer to the mechanism goal than a hand-placed packet.

This study puts the EX-GC26 knot into the lapse-plus-shift lattice of 51–74 (lapse N with A = 1/N, shift β with coupling −β·P), in place of the Nordström scalar of 26. It does the statics (K1) and one coasting knot (K2), and times a pair (K3 pilot). The pair test itself needs a separate go-ahead and budget.

Background from the attached paper (Vera 2025, arXiv:2503.03872): exact self-gravitating skyrmions exist when the metric is matched to the knot's symmetry, which is the "matter sets its own geometry" idea tested here. Its solutions need tuned couplings and a closed (S³) or boxed space, so they are used only as context, not as targets.

## The coupling (derived before any run)

Skyrme Lagrangian in the 51 metric ds² = −N²dt² + N⁻²(dx + β dt)², for a unit four-vector field φ. Each term picks up a fixed power of N from √−g and the inverse metric:

| term | continuum weight | lattice weight (this study) |
|---|---|---|
| quadratic kinetic \|D_tφ\|² | A³/N = N⁻⁴ | N_x⁻⁴ on the site |
| quartic kinetic | A/N = N⁻² | N_x⁻² on the site |
| quadratic gradient e₂ | NA = 1 | 1 |
| quartic gradient e₄ | N/A = N² | N_x² on the site |

Here D_tφ = φ̇ − βⁱ∂ᵢφ, which gives the matter the coupling −β·P with P the knot's momentum density, as for the Dirac matter. The shift source is the PN2 rule of 66–74 (N_xN_{x+a} P on links), so λ = 4 keeps its meaning as the reference.

**Consequence.** The lapse charge q = ∂H/∂N at N = 1, integrated, is

  Q = 4K₂ + 2K₄ + 0·E₂ + 2E₄,

which is exactly ∫(T⁰⁰ + Tⁱⁱ) in the continuum (the quadratic term has Tⁱⁱ = 3k − e; the quartic term is traceless). At rest Q = 2E₄. This equals the rest energy E = E₂ + E₄ only under the Derrick balance. That is the mechanism statement under test: the "hop counted twice" stress term of 69–71 cancels for a bound body because binding enforces the balance. The total depends only on the N exponents, so it does not depend on where the weight sits within the stencil; the local distribution does, but at separations of 9 or more this is a near-field effect.

**What the lattice already says.** The lattice breaks the balance (26A): E₂/E₄ = 0.880 at h = 0.2 and 0.932 at h = 0.15. So the lattice knot's rest lapse charge is Q/E = 2E₄/E = 1.0640 and 1.0352. The lattice gives a static bound body a 6.4% (3.5%) active-mass excess that shrinks with h. This is the lattice analogue of a von Laue violation, of order h².

## Setup (frozen)

- **Knot.** 26E1's B = 1 rest state, rebuilt in the cloud by 26E1's `static` (h = 0.2 and 0.15, L = 7, 300 iterations; its committed `static_B1.json` energies must be reproduced, C3). The stencil, projection and RK4 are 26E1's. Boosts use 26B's Lorentz initial data (`exgc26b_mass.init_boost`).
- **Fields.** Lapse by 51's slowness transport (f = −1/(2N²), op(N, f) = κq), shift by the 54/55 link field with source λκ·N_xN_{x+a}P. Both live on a field box of half-width 17 with zero walls (26C), and the matter grid sits at its centre with the same h. Lattice operators scale with h (κ absorbs h²).
- **Strength.** κ = 4π·G with G = 0.01 per unit of 12π² energy, so that 1 − N ≈ 0.01 at the knot's edge (as in 26C). λ = 4.
- **Code.** `src/exgc75.py`, new kernel `src/exgc75_stencil.cpp`: 26E1's stencil with the four separate weights and the shift term. A NumPy reference of the same kernel is used for checks only.

## Parts

- **K1, statics (no evolution), h = 0.2 and 0.15.**
  - The rest knot: E₂, E₄, Q by the formula, and Q by a finite difference of the weighted energy under N → 1 + ε.
  - Boosted knots at u = 0.1, 0.2, 0.3: H, momentum J = ΣP, Q = 4K₂ + 2K₄ + 2E₄ (each term measured), and η = J(1 + v²)/(Qv). From these, 69's source-balance value λ*_knot = 4/η, which is frozen here as the K3 prediction.
- **K2, one coasting knot (h = 0.2).**
  - Rest knot from Φ = 0 (N = 1, β = 0), dynamic fields, T = 12: the lapse field forms and settles.
  - The settled knot and its fields boosted to u = 0.2, T = 8, against a no-field control (κ = 0) from the same start.
- **K3 pilot (h = 0.2).** A rest pair and a u = 0.2 pair at separation 9.2 across the motion, fields on, T = 0.5. Timing only, to budget K3; no physics readout.

## Predictions (written before any run)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | K1 rest Q/E, h = 0.2 and 0.15 | 1.0640 and 1.0352 (± 0.001) | 2E₄/E from 26A's committed energies |
| P2 | K1 boosted J/(γuE₀), u = 0.1–0.3 | 1.000 ± 0.005 | 26B3's momentum ÷ (γvE₀) = 1.001 (0.997 at h = 0.15). The continuum stressed-body value, 1 + S/3E = 1.021, would fail |
| P3 | K1 boosted Q/(γE₀) at u = 0.2, h = 0.2 | 1.103 ± 0.005 | Continuum boost of a body with isotropic rest stress S = E₄ − E₂: Q = γ(E + v²S/3) + γ(v²E + S/3) + 2S/(3γ). Dust would give 1.040 |
| P4 | K2 rest lapse field: r(1 − N) over r = 3–10 | constant to 2%, equal to κQ/4π to 1% | 1/r field of the knot's own charge (26C reached 0.995 for its source) |
| P5 | K2 shift field: far-field strength | λκJ/4π to 3%, co-moving fore/aft ratio within 2% of 1 | 54's link field; 26D's co-motion |
| P6 | K2 drag: centroid speed change, coupled minus control, over T = 8 | below 1e-4 in magnitude | 26D: −7e-5 and +5e-6 |

If P2 and P3 both hold, η = 1.000·1.04/1.103 = 0.943 and λ*_knot = 4.24 at h = 0.2. That number is frozen by K1 before K3, and the h = 0.15 value gives its h trend.

Readings (no gate):
- Q − E and J − γuE₀ against h: do they shrink as h²?
- The split of Q into its four terms for the boosted knot.
- Energy in K2 with the fields frozen at their t = 0 values (should be conserved to 1e-8); with dynamic fields the lapse equation is not variational, so the total is only reported.
- K3 pilot: wall time per unit time per pair run on the cloud, and an estimate for the PI's PC (×2.4, from 72).

## What K3 would then test (not run here)

A rest pair and a co-moving pair (u = 0.2) at λ = 4, each with a κ = 0 control from the same start to remove the direct Skyrme push (26F). The force is the coupled minus control ⟨P_y⟩ slope. R is scored against two targets: 1 (the continuum equilibrium value) and 4/η from K1 (the lattice body's own source balance). At h = 0.2 they differ by about 0.24 in λ. h = 0.15 would show which way the gap closes. K3 gets its own plan, cap and go-ahead after this study.

## Checks

- **C1.** With N = 1 and β = 0 the new kernel reproduces 26E1's energies and accelerations to 1e-12 (rest and boosted states).
- **C2.** The site lapse charge from the kernel matches a finite difference of the weighted energy at 5 random sites to 1e-6 relative.
- **C3.** The rebuilt rest states reproduce 26E1's and 26E2's committed E₂, E₄ and E to 1e-6.
- **C4.** The shift coupling is consistent: ∂H/∂β on each link equals −P to 1e-10, and the frozen-field energy is conserved to 1e-8 over T = 2.

C1–C3 run first (seconds to minutes); a failure stops the study.

## Recompute

Q, J and η by a second path: the NumPy reference kernel's densities, summed directly, against the C++ kernel's. K2's field strength by a fit of r(1 − N) on the stored radial profile, separate from the run's own fit. Shared: 26E1's stencil, grid and rest state.

## Budget

- K1: two rest-state rebuilds (about 90 s and 200 s, from 26E1/E2's `cpu_total`), boosts and sums under 60 s.
- K2: three runs (rest formation T = 12, coupled boost T = 8, control T = 8), about 2000 s each on the cloud (26C took 2045 s for T = 12 with one field; the shift field adds to that): about 6000 s.
- K3 pilot: two pair runs to T = 0.5, about 400 s each.

Total about 7300 s (2.0 core-h) at the upper end; about 1.3 core-h expected if the shift field costs less than the knot. **Cap 2 core-h.** If K2 runs over, the control run is dropped first (26D already showed the no-drag result for the scalar field) and that is recorded as a deviation.

## Not done

- The pair test itself (K3), which is the decisive step and needs its own budget, probably on the PI's PC.
- B = 2 knots and h = 0.1.
- A Model Gc (consumed-carrier) version of the knot.
