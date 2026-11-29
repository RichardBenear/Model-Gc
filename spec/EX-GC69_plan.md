# EX-GC69 — field generation and force normalisation, before any further pair calibration

2026-11-28 | EXPLORATORY | Claude | Plan only; not run. PI chose "Both, 69 first" on 2026-11-28 23:47 UTC: this study, then reciprocity, each with its own plan and go-ahead. Requested cap: 2 core-h (expected about 0.7). Responds to `review/EX-GC68_codex_review.md`, items 1 and 2. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

68 showed that the pair calibration λ* depends on how the moving packet is normalised (4.28 nominal, 4.14 with the energy ratio γ_E) and on speed (4.36 → 4.22). The review asks for two things before the multiplier is read as a coupling:
1. Measure field generation on its own, by checking the source the shift sees against the moving body's momentum.
2. Give the force normalisation its own control, in which the moving preparation is the boost of the rest preparation.

After this study, λ is left as a working calibration and the programme returns to the mechanism (reciprocity), as the PI chose.

## Setup (frozen)

- Base lattice and depth as in 67/68 (n = 49, m = 0.6, σ = 5, separation 14, T = 8, κ₀/2). The rule is PN2 (source N_xN_{x+a} P, coupling −β·P). The driver is 67's `run_pair` with only the packet builder changed (`src/exgc69.py`).
- **Two preparations.**
  - **Nominal** (all earlier studies): a lab-frame Gaussian of width σ centred at k₀(V).
  - **Boosted:** the rest packet's momentum distribution is Lorentz-boosted mode by mode. At lattice momentum K the amplitude is √(E_r/E) g(k_r), with k_r,x = γ(K_x − V E) and E_r = γ(E − V K_x).
  - The boost uses the lattice dispersion E, so it is approximate (O(k²) lattice error). At V = 0 it equals the rest packet; the overlap is 1 to 4.7e-15 (a code test, run while writing this plan).
- **Estimator and normalisations:** as in 68. F₁ is the linear coefficient of a quadratic fit to the pair-minus-single history, full window primary and t ≥ 2 secondary. R is reported with the nominal γ (primary) and with γ_E.

## Parts

- **69A, field generation (static, t = 0).** For one packet of the pair, nominal and boosted, at V = 0.1, 0.2 and 0.3 on both lattices, in flat N and in the pair's initial well:
  - energy E = ⟨H⟩;
  - lapse charge Σq;
  - shift charges Σj_x for P and PN2;
  - the commutator velocity, and the centre-of-energy velocity v_E (d/dt of the energy-weighted centroid).

  Two ratios are reported:
  - η_E = Σj_x/(E v_E): momentum source over energy × velocity, which is 1 for GR's T⁰ˣ of a moving body;
  - η_q = Σj_x (1 + v_E²)/(Σq v_E): shift source over lapse source, scaled by the continuum relation q = E(1 + v²).
- **69B, force normalisation (pair runs).** All with PN2 at κ₀/2, using the nominal rest PN2 λ = 4.26, V = 0 from 67 (a boost at V = 0 is the rest packet).
  - Boosted preparation: λ = 4 at V = 0.2 and 0.3; λ = 0 at V = 0.2 and 0.3; λ = 4.26 at V = 0.2.
  - Width scan, nominal preparation, PN2 λ = 4, V = 0.2: σ = 4 and 6.5, each with its own V = 0 rest.

## Predictions (written before any run or static measurement)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | boosted PN2, λ = 4, V = 0.2: R (nominal γ) | 1.0040 ± 0.0015 | H_E: the energy ratio is the right normalisation for the shifted-k preparation, so a true boost lands on 68's γ_E value (1.00399). Under H_nom it would be 1.0078 |
| P2 | boosted, λ = 0: (R(0.3) − 1)/(R(0.2) − 1) | 2.25 ± 0.10 | 68's 2.49 comes from the nominal preparation |
| P3 | boosted λ-slope (4 → 4.26) at V = 0.2 | −0.0281 ± 0.002 | the slope was preparation-insensitive in 68 (nominal −0.02807, γ_E −0.02796) |
| P4 | nominal preparation, σ = 4 and 6.5: R_nom × γ_E(σ)/γ_nom | 1.0040 ± 0.0015 at both | H_E. Under H_nom, R_nom stays at 1.0078 |

Readings registered now (no gate):
- **Boosted λ\*.** λ\*_B(0.2) = 4 + (R_B(4) − 1)/|slope_B|.
  - Within 4.00 ± 0.05: λ = 4 is exact once the moving packet is a boost of the rest packet.
  - Near 4.14: the energy normalisation is the right reading, and a 0.14 offset remains.
  - Near 4.28: the preparation does not matter.
- **Field generation.** If 4/η_q for PN2 (well, base, nominal, V = 0.2) is within 0.05 of 68's λ* = 4.28 and tracks its speed drift (4.36, 4.28, 4.22) within 0.05, the offset is set by the source normalisation: the momentum source is not quite energy × velocity on this lattice. Otherwise field generation is not the cause. The same is reported for η_E, for P, for both preparations and for the fine lattice.
- **Boosted V = 0.3 departure.** D(λ) = R(0.3) − [1 + 2.25 (R(0.2) − 1)] at λ = 0 and 4, compared with 68's +0.029 and −0.002.

## Checks

- **C1.** The boosted builder at V = 0 equals the rest packet (overlap 1 to 1e-12). This has already been run as a code test: 1 − 4.7e-15.
- **C2.** The boosted packet's centre-of-energy velocity v_E (flat N) equals V to 0.005 at V = 0.1, 0.2 and 0.3. This is an approximate boost, so the result is reported and a miss is not fatal. The nominal packet's v_E is reported alongside.
- **C3.** In the width scan, each σ's potential at the separation equals the σ = 5 value to 2%. κ is normalised by the rest packet's charge.

## Recompute

F₁ by an explicit design matrix (full and late windows) for every R, slope, λ* and D, in both normalisations. η by a second path: the analytic spectral sums Σw (m² + 2 sin²k)/E for q and Σw sin k_x for P (flat N). Shared: builders, evolve.

## Budget

- 9 base pair runs × about 215 s = 1950 s.
- Statics: 12 setups with field solves (6 on the fine lattice), about 300 s.

Total about 2250 s (0.65 core-h). Cap 2 core-h.
