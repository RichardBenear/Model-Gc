# EX-GC81 — the weak-field continuum limit of the moving-pair force (results)

2026-12-02 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC81_plan.md` (PI go-ahead 2026-12-02 03:58 UTC). Ran in the cloud (Linux, 4 cores, 15 GB). 2.59 core-h for 29 force jobs (summed wall time from `runner.log`) against a 6 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **The frozen forecast held.** At h = 0.15, G = 0.0025 the straight line through 80's two field strengths predicted R₀(4) = 1.004659 ± 0.0005. Measured: **1.004740** (off by 8e-5). The gap to the in-well point model was forecast at −0.002109; measured −0.001990. R₀ is linear in G to within 4.5e-5 at every spacing: there is no hidden curvature.
- **In the weak-field continuum limit the moving bound pair has ~~GR's co-moving gravity~~ the GR-motivated co-moving force ratio at λ = 4** [Correction after the Codex review: the observable is the ratio γ·F(moving)/F(rest) of the field-induced change in half-box momentum, at one speed and separation, motion transverse to the separation, prepared unrelaxed pairs. It does not fix the absolute force, show other matter falls the same way, or derive the shift coupling]. The joint fit R = R₀₀ + a h² + b G + c G h² over 12 points (4 spacings × 3 field strengths) gives **R₀₀(4) = 1.0017** and **λ*₀₀ = 4.04** (registered bands 1.000 ± 0.003 and 4.00 ± 0.08). The separate recomputation path agrees to 2e-7.
- **79's R∞(4) = 0.994 (λ*∞ 3.87) was a finite-G effect.** The G slope dR₀(4)/dG = −0.668 is the same at all four spacings (spread 6e-4), and ~~it sits almost entirely in the λ-independent part~~ it is dominated by the λ-independent part: the shift part B = R₀(3) − R₀(4) is 0.039–0.042 at every point and barely moves with G (slope −0.04 to −0.05, against −0.67 for R₀(4)). ~~This confirms Codex's reading of 80: the field-strength effect is in the lapse/normalisation sector, not in the shift coupling.~~ [Correction after the Codex review: since R₀(4) = A − 4B, the joint coefficients give dA/dG ≈ −0.87 and dB/dG ≈ −0.05, so the −4B term offsets about +0.20 of the net −0.67. A and B are a two-point slope and intercept on self-consistent fields, not a measured λ = 0 force, so attributing the effect to the lapse or rest normalisation needs a separate λ = 0 measurement.]
- **All six registered predictions pass** (P1–P6). Under the plan's decision rule (P2 and P3 pass), the registered reading applies: the moving bound pair has GR's co-moving gravity at λ = 4 (in the sense of the corrected first bullet) in the weak-field continuum limit, and 79's 0.995 was a finite-G effect.
- **What is not shown.** One speed (u = 0.2), one orientation (motion perpendicular to the separation), t = 0 forces on unrelaxed co-moving states, and the Skyrme knot as matter. R₀₀(4) − 1 = +0.0017 is inside the band but its uncertainty is not well determined: it rests on extrapolating in both h² and G, and the c (G h²) term is poorly constrained. The finite-G slope itself (−0.67 per unit G) is unexplained; a Nordtvedt-type self-gravity term is a candidate, not a finding.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | R₀(4), forecast point (h 0.15, G 0.0025, matter 13.2) | 1.004659 ± 0.0005 | 1.004740 | pass |
| P1b | measured − point model there | −0.002109 ± 0.0005 | −0.001990 | pass |
| P2 | R₀₀(4), joint fit | 1.000 ± 0.003 | 1.00166 | pass |
| P3 | λ*₀₀ | 4.00 ± 0.08 | 4.039 | pass |
| P4 | dR₀(4)/dG at every h | −0.66 ± 0.15 | −0.6674, −0.6677, −0.6679, −0.6680 | pass |
| P5 | B = R₀(3) − R₀(4), every (h, G) | 0.040 ± 0.002 | 0.0390 to 0.0416 | pass |
| P6 | single knot / pair, rest and mov4 | within ±1e-3 | 4.1e-5, 2.3e-4 | pass |

## Tables

R₀(4) (d = 9.6, matter 12.0, field 16.2, 80's stage-2 knots; G = 0.01 column is 80's data, as registered):

| h | G = 0.01 | G = 0.005 | G = 0.0025 | linear G → 0 | λ* at G → 0 |
|---|---|---|---|---|---|
| 0.2 | 1.00365 | 1.00693 | 1.00866 | 1.01031 | 4.261 |
| 0.15 | 0.99972 | 1.00301 | 1.00474 | 1.00639 | 4.156 |
| 0.12 | 0.99808 | 1.00137 | 1.00310 | 1.00474 | 4.115 |
| 0.1 | 0.99721 | 1.00051 | 1.00223 | 1.00388 | 4.093 |

R₀(3), shift part B and λ-independent part A = R₀(4) + 4B:

| h | G | R₀(3) | B | A | point model | measured − point |
|---|---|---|---|---|---|---|
| 0.2 | 0.01 / 0.005 / 0.0025 | 1.04269 / 1.04623 / 1.04803 | 0.0390 / 0.0393 / 0.0394 | 1.160 / 1.164 / 1.166 | 1.01417 / 1.01218 / 1.01114 | −0.0105 / −0.0052 / −0.0025 |
| 0.15 | 0.01 / 0.005 / 0.0025 | 1.04010 / 1.04365 / 1.04547 | 0.0404 / 0.0406 / 0.0407 | 1.161 / 1.166 / 1.168 | 1.00968 / 1.00774 / 1.00673 | −0.0100 / −0.0047 / −0.0020 |
| 0.12 | 0.01 / 0.005 / 0.0025 | 1.03901 / 1.04257 / 1.04438 | 0.0409 / 0.0412 / 0.0413 | 1.162 / 1.166 / 1.168 | 1.00778 / 1.00586 / 1.00486 | −0.0097 / −0.0045 / −0.0018 |
| 0.1 | 0.01 / 0.005 / 0.0025 | 1.03843 / 1.04200 / 1.04381 | 0.0412 / 0.0415 / 0.0416 | 1.162 / 1.167 / 1.169 | 1.00677 / 1.00486 / 1.00387 | −0.0096 / −0.0044 / −0.0016 |

Joint fits R = R₀₀ + a h² + b G + c G h²:

| | R₀₀ | a | b | c | largest residual |
|---|---|---|---|---|---|
| R₀(4) | 1.001656 | 0.2151 | −0.6682 | 0.021 | 1.4e-4 |
| R₀(3) | 1.044146 | 0.1405 | −0.7193 | 0.217 | 8.2e-5 |

λ*₀₀ = 4 + (R₀₀(4) − 1)/(R₀₀(3) − R₀₀(4)) = 4.039.

## Checks

- **Recomputation** (`src/exgc81_recompute.py`, separate path from the raw records): forecast R₀(4) 1.0047406, R₀₀(4) 1.0016556, R₀₀(3) 1.0441460, λ*₀₀ 4.03896. Agrees with the summary to 2e-7. Shared dependencies: the force records and the fit form.
- **Geometry.** The forecast point (matter half-width 13.2) and the grid point at the same h and G (12.0) agree to 2e-11, so the matter box plays no role.
- **Per-job checks.** ~~Momentum-balance residual C1 ≤ 1.8e-10; light-step check C2 ≤ 1.6e-6.~~ [Correction after the Codex review and a check of `src/exgc81_summary.py`: C1 is the final field-equation residual (≤ 1.8e-10), and C2 is the agreement of F_grav at δt = 0.01 and 0.005 (≤ 1.6e-6 relative), as in 79/80. Neither is a momentum-balance or light-step check.]
- **Quadratic in G.** Adding a G² term per spacing moves the G → 0 values by at most 1.4e-4.

## Readings and caveats

- **Per spacing, the G → 0 value approaches 1 as h falls** (1.0103, 1.0064, 1.0047, 1.0039), roughly following the lattice stress excess 75 showed vanishing as h². The joint fit's a h² term (0.215) carries that.
- **A small leftover against the point model.** At G → 0 the measured R₀(4) minus 76's in-well point model is +0.0002, +0.0006, +0.0008, +0.0010 at h = 0.2 → 0.1 (linear extrapolation of the gap column). It grows as h falls rather than shrinking. It is inside every registered band and was not a registered quantity; it is recorded here, not interpreted. The point model uses in-well charges, so part of this may be how those charges are defined on fine grids.
- **Rest pull.** F/G at rest rises as G falls (0.0160 → 0.0166 across the grid), consistent with the λ-independent finite-G effect acting on the rest normalisation too.
- **Limits of the claim.** One speed, one orientation, unrelaxed t = 0 states, one reference matter model, bound pairs only. The h → 0 and G → 0 limits are taken jointly from a four-parameter fit to 12 points; the uncertainty of R₀₀ is not a formal error bar.

## Codex review (2026-12-02)

`review/EX-GC81_codex_review.md` (revision 13ea57f) accepts the registered result and retains λ = 4. It recomputed the forecast, the point-model gap, R₀₀(3), R₀₀(4), λ*₀₀ and the single-knot ratios independently from the archived forces (same trajectories, no new evolutions) and got the same numbers. Its fit-sensitivity table puts R₀₀(4) between 1.00155 and 1.00206 across six fit variations (dropping a spacing, dropping the strongest field, adding h⁴ or G²): all inside the band, all above 1, and not a confidence interval. Corrections applied above: (1) name the observable; (2) the G effect is dominated by, not confined to, the λ-independent part, and its attribution to the lapse is unmeasured; (3) C1 and C2 were mislabelled.

## Files

`src/exgc81.py`, `src/run_exgc81.py`, `src/exgc81_summary.py`, `src/exgc81_recompute.py`; records in `results/EX-GC81/F_*` and `A_*`; `summary.json`, `recompute.json`, `runner.log`. Knots: 80's stage-2 knots (`local_raw/EX-GC80/`, metadata in `results/EX-GC80/knot_h*_s2.json`).
