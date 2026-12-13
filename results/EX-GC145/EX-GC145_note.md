# EX-GC145 note: the Λ-noise amplitude falls faster than forecast as the vacuum's fields get lighter (EXPLORATORY, 3D)

2026-12-13 | cloud (Linux, 4 workers) | Claude: all roles | CVM, our construction.
Plan `spec/EX-GC145_plan.md` (frozen in 9c90945). PI go-ahead 03:02 UTC (card "Run it, cap 2.5 core-h (cloud)").
Compute: 1.99 core-h production ledger + ~0.2 recompute (SuperLU re-factorisation of one L16 sample) ≈ 2.2 of 2.5.
Desk background: `EX-GC145_desk_note.md`. **PI CLOSED 2026-12-13 16:15 UTC** ("go ahead and add the lambda story into the paper and then close 145"). Registered verdicts unchanged (H4 fail stands).

## Result first
- **Lighter vacuum fields shrink the amplitude, and faster than forecast.** From s = 1 down to s = 0.25 (fields 4×
  lighter than the cell scale), the bare vacuum energy per event falls as s^2.96 (continuum s³), and the noise falls
  faster still: the noise-to-vacuum-energy ratio σ/ρ drops from 0.070 to 0.027 (slope s^0.65 ± 0.11). So the 3D
  amplitude falls as **s^2.11 ± 0.11** (forecast ~1.75), steepening at the smallest s.
- H1, H2, H3 pass. **H4 (box check) fails:** at s = 0.25 the noise in a 20-cell box is 1.45× that in the 16-cell box
  (window [0.75, 1.33]). With only 12 samples at L20 the ratio's uncertainty is about ±0.35, so this is 1.3σ from 1,
  but the registered failure stands. The vacuum density at s = 0.25 is also still moving with box size
  (L12 3.5e-4, L16 2.4e-4, L20 2.1e-4; continuum 1.9e-4). The s = 0.25 point is the least certain one.
- **What it means for 4D (reading, not scored):** if the 3D noise trend (σ/ρ ∝ s^0.65) carries over, the 4D amplitude
  falls as about s^2.65. From EX-GC144's α = 2.14 at s = 1, α ≈ 0.015 would need s ≈ 0.15. If the s = 0.25 point is
  box-inflated the other way, s ≈ 0.12. So **vacuum fields about 7–8× lighter than the cells** would bring the CVM's
  amplitude into the range everpresent-Λ cosmology uses. This is an extrapolation across dimensions and from s ≥ 0.25;
  only a 4D run at small s can confirm it.

## Scores (frozen forecasts)
| | forecast | result | score |
|---|---|---|---|
| H1 | (σ/ρ)(s 0.25) ÷ (σ/ρ)(s 1) in [0.3, 1.3] | 0.392 (slope 0.65 ± 0.11) | pass |
| H2 | ρ exponent over s 0.25–1 in [2.6, 3.4] | 2.96 | pass |
| H3 | α₃ exponent over s 0.25–1 in [1.2, 2.3] | 2.11 ± 0.11 | pass |
| H4 | σ(s 0.25, L20)/σ(s 0.25, L16) in [0.75, 1.33] | 1.45 (±~0.35) | **FAIL** |

## Per-scale values (3D, L16, 36 paired samples; α₃ = σ (8πG₃/a)^{3/2})
| s | σ_Γ per event | ρ per event | ρ ÷ continuum | σ/ρ | α₃ |
|---|---|---|---|---|---|
| 0.25 | 6.5e-6 | 2.36e-4 | 1.24 | 0.027 | 0.86 |
| 0.354 | 2.6e-5 | 5.90e-4 | 1.09 | 0.044 | 2.06 |
| 0.5 | 9.4e-5 | 1.68e-3 | 1.10 | 0.056 | 4.44 |
| 0.707 | 3.2e-4 | 4.90e-3 | 1.14 | 0.064 | 8.83 |
| 1 | 9.7e-4 | 1.39e-2 | 1.14 | 0.070 | 16.1 |
| 1.414 | 2.7e-3 | 3.68e-2 | 1.06 | 0.074 | 26.8 |
| 2 | 7.0e-3 | 8.84e-2 | 0.90 | 0.079 | 40.9 |
α₃'s absolute size has no cosmological meaning in 3D; only its slope in s is used.

## Recompute (`src/exgc145_recompute.py`, `EX-GC145_recompute.json`)
Numerical proper-time ρ_c and 1/G₃ (agree with the closed forms to 1e-6), jackknife and MAD noise, weighted exponent
fit: H1 0.392 (MAD 0.53), H2 2.96, H3 2.13 ± 0.11, H4 1.45. All scores reproduce. SuperLU re-factorisation of C3L16
sample 0 matches the stored W to 2.9e-13.

## Deviations and disclosures
- The in-run stop (2.2 with 4 × 200 s reserve) ended production at 1.99 core-h: C3L16 has 36 of 40 samples
  (the analysis pairs them with the same 36 EX-GC144 samples), C3L12 38 of 40, C3L20 12 of 12.
- Production jobs ran ~10% slower than the solo timing in the plan, as expected under parallel load.

## Caveats
- 3D, Hodge forms, Euclidean; 4D is inferred, not measured.
- The smallest-s point has a visible box effect (H4, and ρ still moving with L), so the steepening at s < 0.35 may be
  partly a box artefact.
- Light fields relative to the cells means the Planck length is many cells long. Whether the CVM can motivate that
  hierarchy is a separate, physical question.

## Possible next step (not requested)
A 4D check at s = 0.5 (and 0.35 if affordable) in boxes of 8+ cells: PC-scale (tens of core-hours). It would test
directly whether α₄ falls as ~s^2.6.
