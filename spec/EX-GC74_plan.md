# EX-GC74 — where does the linear calculation's ~8% absolute force miss live?

2026-11-29 | EXPLORATORY | Claude | PI go-ahead 2026-11-29 16:53 UTC ("Yes write the diagnostic and run"). Codex EX-GC73 review, items 1 and 2. Requested cap: 2 core-h (expected about 0.3). Our construction; not LaViolette's Model G and not Chain Theory.

## Why

73's linear calculation (LAT) matches the measured force ratios R to about 0.002, but overpredicts the absolute forces. For the base m = 1.0 pair (λ = 4, κ₀/2), measured F₁ is below LAT by 8.36% at rest and 8.17% moving; the review found 8.8% and 8.6% for the larger-geometry m = 1.2 pair. These were computed from existing records while writing this plan. The difference cancels in the ratio. Before any further GR comparison we need to know where it comes from. The candidates are:
- **H_op:** the force formula −Σq∂ᵧφ + Σj∂ᵧβ is not the run's actual momentum response.
- **H_nl:** field-strength (order κ²) effects, for example sources and probes weighted by N < 1 in their own wells.
- **H_dyn:** dynamics over the fit window (field relaxation, retardation, spreading in the wells).
- **H_box:** the box boundaries.

## Parts

All parts use the base geometry, m = 1.0, PN2, V = 0.2, nominal preparation. Code: `src/exgc74.py`.

- **74A, t = 0, no evolution.** The exact d⟨k_y⟩/dt of packet 1 (pair minus single, the run's observable) under the run's full Hamiltonian H_m(N) + PN2 coupling. It is taken by a ±h RK4 step with frozen fields, in two field sets:
  - **run:** the run's own initial fields (67's `initial_field`, sources refreshed in the solved N, and the co-moving shift);
  - **lin:** linear fields (lattice co-moving Poisson of the flat-N sources, Dirichlet zero faces, shift from the flat source).

  Both are compared with 73's LAT formula at t = 0, at κ₀/2, κ₀/4 and κ₀/8, for V = 0 and 0.2.
- **74B, weaker-field pairs.** Rest and λ = 4 pairs at κ₀/4 and κ₀/8 (4 runs), with measured F₁ and R against LAT, which scales exactly as κ.

## Predictions (written before any 74A or 74B number is computed)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | 74A: exact force in linear fields over the LAT formula, t = 0, κ₀/2, both V | within 1% of 1 | H_op false: q = ∂H/∂N and −β·P are the run's own couplings |
| P2 | 74A: exact force in the run's fields over linear fields, t = 0: departure from 1 at κ₀/4 over that at κ₀/2 | 0.5 ± 0.125 | H_nl: the departure is linear in κ |
| P3 | 74B: rest D = F₁(meas)/F₁(LAT) − 1 at κ₀/4 | −4.18% ± 1.0% (half of −8.36%) | H_nl |
| P4 | 74B: R_meas − R_LAT at κ₀/4 | +0.00103 ± 0.0005 (half of +0.00206) | H_nl |

Readings:
- **κ₀/8** for P2–P4, and linear extrapolations of D and of the R residual to κ → 0.
- **The t = 0 share of the miss:** run-field t = 0 force over measured F₁, at each κ. A large remainder at small κ points to H_dyn or H_box.

## Checks

- **C1.** The ±h estimate is stable: h = 1e-4 against 5e-4 within 1e-6 relative.
- **C2.** The κ₀/2 rerun inputs reproduce 71's κ exactly.

## Recompute

D and R by an explicit design-matrix F₁ from the records (full and t ≥ 2). Shared: builders, `evolve`, `run_pair`.

## Budget

- 4 base pair runs × about 215 s = 860 s.
- 74A: 12 field solves plus 24 momentum derivatives, about 300 s.

Total about 0.33 core-h. Cap 2 core-h.
