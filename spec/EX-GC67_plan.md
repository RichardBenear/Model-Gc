# EX-GC67 — is λ* = 4.26 a property of the shift or of the lattice? A held-out test and a finer lattice

2026-11-28 | EXPLORATORY | Claude | PI go-ahead 2026-11-28 21:11 UTC ("read the review of 65/66 and proceed with the next step"). Cap 2 core-h (expected about 1.8). Responds to `review/EX-GC66_codex_review.md`, priority 1. Reciprocity in an evolving well (priority 2) is the following study. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

EX-GC66 found two things:
- The momentum source weighted by the two-site coincidence rate (PN2) makes the pair ratio R depth-flat.
- R stays offset by about 0.008. At linear order that is equivalent to λ* ≈ 4.26 instead of 4.

The review points out that the shift, the scalar field, the lattice matter dispersion and the force readout all enter R, so a fitted λ can compensate an error in any of them. It asks for:
1. a frozen, held-out test of 4.26 at a new depth and a second boost;
2. a finer lattice with the physical setup fixed;
3. a scalar-only control at each resolution.

## Rules and setup

- **P** (53) and **PN2** (66: source N_xN_{x+a} P, coupling −β·P), as frozen.
- **Base lattice:** n = 49, m = 0.6, σ = 5, separation 14, T = 8, dt = 0.1. κ is set as in 55/64, so that the potential at the separation is 0.01 × kscale.
- **Refined lattice (spacing ×2/3):** n = 73, m = 0.4, σ = 7.5, separation 21, T = 12, dt = 0.1. Everything physical is fixed in units of the base spacing: Compton length, packet width, separation, box, observation time, V and the potential at the separation.
- R = F₁(V)/F₁(0)/√(1 − V²), with each run's own rest control where listed.

## Parts and predictions (written before any run)

Inputs from 66: intercept R₀ = 1.0076; depth slope of P −0.00894 per κ₀; λ-slope −0.0292 (κ₀/2). λ* = 4.26 is frozen.

| | Run | Prediction | Basis |
|---|---|---|---|
| P1 | PN2, λ = 4.26, new depth κ₀/3, V = 0.2 (own rest at λ = 4.26) | R = 1.000 ± 0.002 | 66 PN2 flat + frozen λ* |
| P2 | P, λ = 4, κ₀/3 (own rest) | R = 1.0046 ± 0.001 | 66 line |
| P3 | P, λ = 4.26, κ₀/3 (own rest) | R = 0.9970 ± 0.0015 | line − 0.0292 × 0.26 |
| P4 | V = 0.3 at κ₀/2: P (λ = 4) and PN2 (λ = 4.26) | P: R = 1.0070 ± 0.003; PN2: R = 1.000 ± 0.004 | R − 1 ∝ V² if the offset behaves like a λ error |

**Resolution and scalar control (readings registered now; no gate).** R at κ₀/2, V = 0.2, for P at λ = 4 and for the scalar-only rule at λ = 0, on both lattices. Δ = R(refined) − R(base) for each.
- If Δ(λ = 0) ≈ Δ(λ = 4) (within 0.001), the change lives in the scalar/matter sector, not the shift.
- If Δ(λ = 0) ≈ 0 and Δ(λ = 4) ≠ 0, it is shift-sector discretisation.
- If the λ = 4 offset (R − 1 minus the depth part −0.00447 at κ₀/2) shrinks by about (2/3)² = 0.44, it is an O(a²) lattice effect, and the continuum λ* is closer to 4.

## Checks

- **C1.** At V = 0, PN2 (λ = 4.26) and P (λ = 4.26) rest forces agree with P (λ = 4) to 10⁻³. The shift vanishes at rest.
- **C2.** The refined setup's potential at the separation equals the base one's to 1% (from the solved initial N).
- **C3.** Base-lattice P at κ₀/2, V = 0.2, λ = 4 reproduces 64's record exactly (same code path).

## Recompute

F₁ by an explicit design matrix (full window and t ≥ 2) for every R and Δ. Shared: builders, evolve.

## Budget

- Base lattice: about 240 s per run (64/66), 10 runs → 2400 s.
- Refined lattice: about (73/49)³ × 1.5 ≈ 3.3 times a base run per unit cost, plus heavier statics; about 1300 s per run, 3 runs → 3900 s.

Total about 6300 s (1.75 core-h). I time the first refined run and stop to ask if the projection passes 2 core-h.
