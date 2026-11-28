# EX-GC68 — the weighted rule's calibration on the finer lattice, and where the speed dependence lives

2026-11-28 | EXPLORATORY | Claude | PI go-ahead 2026-11-28 22:21 UTC ("Ok, go ahead with 68 and combine those two"). Cap 2 core-h (expected about 1.75). Responds to `review/EX-GC67_codex_review.md`, next decisions 1 and 2. Reciprocity (decision 3) is the following study. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

EX-GC67 left two gaps that the review named:
1. The weighted rule PN2 (source N_xN_{x+a} P, coupling −β·P) was never run on the finer lattice. Its fine-grid calibration is unmeasured.
2. At V = 0.3 both rules fell about 0.004 below leading V² scaling. Two speeds, with the rule and the multiplier changing between arms, cannot say where this comes from.

## Setup (frozen)

- Rules, lattices, depth and fit are exactly as in 67 (`src/exgc67.py` `run_pair`, `GRID`). All runs are at κ₀/2.
  - **Base lattice:** n = 49, m = 0.6, σ = 5, separation 14, T = 8.
  - **Fine lattice (spacing × 2/3, physical setup fixed):** n = 73, m = 0.4, σ = 7.5, separation 21, T = 12.
- **Force estimator (predeclared).** F₁ is the linear coefficient of a quadratic fit to the pair-minus-single y-momentum history.
  - The primary fit uses the full window.
  - The secondary fit uses t ≥ 2 on the base lattice and t ≥ 3 on the fine one (the same physical time).
  - Departures from V² scaling are always formed with the same window at every speed.
- **Normalisations.**
  - Primary (as in all earlier studies): R = F₁(V)/F₁(0)/√(1 − V²) with the nominal V.
  - Secondary: R_E = F₁(V)/F₁(0) × γ_E, where γ_E = ⟨E⟩_V/⟨E⟩_0 is the free packet's energy ratio over the same packet shape.
- **Measured velocity (`velocity()` in `src/exgc68.py`).** The free packet's velocity is computed two ways:
  - from its k-space weights, ⟨v_g⟩ and its spread;
  - from the lattice commutator 2 Re⟨ψ|x(−iHψ)⟩.

  These are static inputs. They were computed while writing this plan, before any pair run:

  | V | base: ⟨v⟩, γ_E | fine: ⟨v⟩, γ_E | nominal γ |
  |---|---|---|---|
  | 0.1 | 0.0860, 1.00404 | 0.0878, 1.00411 | 1.00504 |
  | 0.2 | 0.1730, 1.01677 | 0.1764, 1.01694 | 1.02062 |
  | 0.3 | 0.2620, 1.04044 | 0.2667, 1.04024 | 1.04828 |

  The packets move about 13% slower than nominal, with a velocity spread of about 0.19. This changes R by 0.4% at V = 0.2. That is a normalisation question as large as the offsets under study, so both normalisations are reported for every number. Neither is re-chosen after the data are seen.

## Runs

- **A, calibration (V = 0.2):** PN2 at λ = 4 and 4.26, with V = 0 rests.
  - Base: PN2 λ = 4.26, V = 0.2 (new); PN2 λ = 4, V = 0.2 (a rerun of 66, check C4); PN2 λ = 4, V = 0 (new); PN2 λ = 4.26, V = 0 (from 67).
  - Fine: PN2 λ = 4 and 4.26 at V = 0.2, and one rest, PN2 λ = 4.26 at V = 0. The rest is shared between both λ on the fine lattice if C1 holds on the base lattice.
- **B, speed (base lattice, PN2 fixed):** λ = 0, 4 and 4.26 at V = 0.1, 0.2 and 0.3. The rest is PN2 λ = 4.26, V = 0 (67).
  - New: λ = 0 at all three speeds, λ = 4 at V = 0.1 and 0.3, and λ = 4.26 at V = 0.1.
  - Reused: λ = 4, V = 0.2 (A's rerun), λ = 4.26, V = 0.3 (67) and λ = 4.26, V = 0.2 (A).

## Predictions (written before any pair run; primary estimator and normalisation)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | base PN2, λ = 4.26, V = 0.2: R | 1.000 ± 0.002 | 66 PN2 at λ = 4 (1.00778) plus 66's λ-slope (−0.0292 × 0.26) |
| P2 | fine − base, PN2 λ = 4, V = 0.2: Δ | +0.0010 ± 0.0007 | 67: P and λ = 0 both moved by +0.001 |
| P3 | λ-slope dR/dλ from λ = 4 and 4.26, fine vs base | equal within 0.003 | 67: refinement acted on the scalar/matter sector |
| P4 | λ-slope at V = 0.1 and 0.3 over V = 0.2 (λ = 4 vs 4.26) | 0.25 ± 0.05 and 2.25 ± 0.25 | leading shift effect ∝ V² |
| P5 | scalar-only λ = 0: (R(0.1) − 1)/(R(0.2) − 1) and (R(0.3) − 1)/(R(0.2) − 1) | 0.25 ± 0.03 and 2.25 ± 0.10 | leading preferred-frame term ∝ V² (52) |

Readings registered now (no gate):
- **Fine-grid λ\*.** λ\*(κ₀/2) = 4 + (R(4) − 1)/|dR/dλ| on each lattice. If the two agree within 0.05, the weighted calibration is resolution-stable at this depth. If the fine value moves toward 4 by more than 0.1, it is a lattice effect. In between, mixed. A zero-depth fine value needs a second fine depth and is not attempted.
- **Where the V = 0.3 departure lives.** D(λ) = R(0.3) − [1 + 2.25 (R(0.2) − 1)], with the same window, at λ = 0, 4 and 4.26.
  - If D(0) ≈ D(4) within 0.0015: the departure is in the scalar/matter sector or the readout.
  - If |D(0)| < 0.0015 and D(4) ≈ D(4.26) ≈ −0.004: it is in the shift.
  - Otherwise: mixed.

  The same is done at V = 0.1 with factor 0.25.
- **Normalisation.** Every R, slope, D and λ* is repeated with R_E and with V replaced by ⟨v⟩ in the V² factors. The reading is whether the departures shrink. This decides nothing about which normalisation is correct.

## Checks

- **C1.** Base PN2 rest forces at λ = 4 and 4.26 agree to 1e-4 (justifies one fine rest).
- **C2.** PN2 at λ = 0, V = 0.2 equals 67's P at λ = 0, V = 0.2 to 1e-6 relative (with no shift, the two code paths carry the same physics).
- **C3.** ⟨v_g⟩ and the commutator velocity agree to 1e-3 at every V and grid.
- **C4.** The base PN2 λ = 4, V = 0.2 rerun reproduces 66's F₁ to 1e-12 relative.

## Recompute

F₁ by an explicit design matrix (full and late windows) for every R, slope, D and λ*, plus both normalisations, from the saved histories. Shared: builders, evolve.

## Budget

- Fine: 3 runs × about 1450 s = 4350 s.
- Base: 9 runs × about 210 s = 1900 s.

Total about 6250 s (1.74 core-h). I time the first fine run and stop to ask if the projection passes 2 core-h.
