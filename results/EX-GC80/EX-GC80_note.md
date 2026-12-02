# EX-GC80 — where does 79's shortfall come from? (results)

2026-12-02 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC80_plan.md` (PI go-ahead 2026-12-01 20:47 UTC). Ran in the cloud (Linux, 4 cores, 15 GB). 5.38 core-h (4.58 for ~~33~~ 39 force jobs [corrected after the Codex review: 12 + 12 + 9 + 3 + 3], 0.80 for knot tightening) against a 12 core-h cap; peak memory 13.8 GB. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **The knots, the separation and the field box do not explain 79's shortfall. Field strength does.**
- **Knot preparation: small, as predicted.** Tightening every rest knot to a projected gradient of about 2.5e-8 (stage 3 was not needed) raises R₀(4) by 0.0007 at h = 0.1 and 0.0002 at h = 0.12, and leaves h = 0.2 and 0.15 unchanged. The extrapolation moves from R∞(4) = 0.9944 to **0.9950** (λ*∞ 3.867 → **3.881**). P1–P3 pass.
- **Separation: small, and the wrong way for H_size.** At h = 0.15, R₀(4) = 1.0004, 0.9997, 0.9992 at d = 8.4, 9.6, 12.0 (P4 passes, |Δ| = 0.0012). It falls slightly with separation, so finite size is not hiding a value of 1 at large d.
- **Field box: negligible.** 21.0 instead of 16.2 changes R₀(4) by −8e-5 (P5, box part, passes).
- **Field strength: large. P5 fails.** Halving G (0.01 → 0.005) at h = 0.15, d = 9.6 raises R₀(4) from 0.9997 to **1.0030**, a change of +0.0033 (predicted within ±0.0005). The rest pull moves from 0.965 to 0.971 of Newton.
- **Reading (post hoc, two G values only): the shortfall is a finite-field effect, and the weak-field pair follows its lattice charges.** 76's point model with each run's own in-well charges, R = γ²(Q² − 4J²)/Q₀², gives 1.0097 at G = 0.01 and 1.0077 at G = 0.005. The measured value sits below it by −0.0100 and −0.0047: the gap is close to proportional to G. Extrapolating both linearly to G → 0 gives measured **1.0063** against point model **1.0058** (gap +0.0005). At h = 0.15 the G → 0 pair is therefore on 76's lattice-charge prediction, whose excess over 1 is the stress excess 75 showed vanishing as h².
- **What this means for 79.** At G = 0.01 each knot sits in its own well about ten times deeper than the companion's (self-potential about κQ/4πa ≈ 0.012). The moving pair loses about 1% of its pull relative to the point model from something that scales with G. Combined with a lattice stress excess that shrinks as h², this makes R₀(4) fall through 1 and level off near 1 − 0.005, which is the 79/80 extrapolation. On this reading the h → 0 limit at fixed G = 0.01 is not the weak-field continuum limit, and 79's λ*∞ = 3.87 measures a finite-G correction, not the shift coupling. A Nordtvedt-type self-gravity effect (strongly self-bound bodies falling differently; 40–45 found a nonzero lattice η) is one candidate. This is a reading from two field strengths at one spacing, not a result.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | R₀(4, final) − R₀(4, 79) | +0.0007 ± 0.0007 at h = 0.1; ±0.0007 elsewhere | +0.00068 (0.1); +0.00018, +3e-6, +7e-6 | pass |
| P2 | R∞(4), final knots | 0.995 ± 0.0015 | 0.99498 | pass |
| P3 | λ*∞, final knots | 3.88 ± 0.06 | 3.881 | pass |
| P4 | R₀(4, d = 12.0) − R₀(4, d = 8.4) | within ±0.0015 | −0.0012 | pass |
| P5 | box 21.0; G = 0.005 | each within ±0.0005 | −0.00008; **+0.0033** | **FAIL** (field strength) |
| P6 | rest pull ÷ Newton across d | spread ≤ 0.01 | 0.9633, 0.9646, 0.9650 | pass |

Decision rule: R∞(4) stays ≤ 0.996, P4 passes and P5 fails, so none of the three branches applies exactly. The registered branch closest to the data is the third (robust within the model), but P5's failure names finite field strength as the cause the plan's third branch assumed absent.

## Tables

R₀(4) by stage (d = 9.6, matter 12.0, field 16.2, G = 0.01):

| h | 79 (300 it.) | stage 1 (600) | stage 2 (1200) | knot gradient, 79 → stage 2 | flat Q/E − 1, 79 → stage 2 |
|---|---|---|---|---|---|
| 0.2 | 1.00364 | 1.00365 | 1.00365 | 6.9e-7 → 2.5e-8 | 0.0633 → 0.0634 |
| 0.15 | 0.99972 | 0.99972 | 0.99972 | 1.3e-5 → 2.9e-8 | 0.0349 → 0.0352 |
| 0.12 | 0.99790 | 0.99807 | 0.99808 | 6.2e-5 → 2.4e-8 | 0.0227 → 0.0241 |
| 0.1 | 0.99653 | 0.99722 | 0.99721 | 7.1e-5 → 2.6e-8 | 0.0114 → 0.0183 |

With the tightened knots the stress excess no longer drops off at h = 0.1, but it is not a clean h² either (1.59, 1.57, 1.67, 1.83 × h²); and the h² fit of R₀(4) has a largest residual of 1.1e-4 (79: 1.9e-4).

## Checks

- C1: field residuals ≤ 1.8e-10: pass.
- C2: pair F_grav at δt = 0.01 and 0.005 agree to 1.8e-6: pass.
- C3: matter SHA unchanged between on and off (asserted; all ~~33~~ 39 jobs completed).
- C4: each knot's from_sha matches the previous stage; E non-increasing across stages at every h: pass. At h = 0.2 and 0.15 stage 2 stopped at once on the optimizer's own gradient tolerance (identical knots), and its forces repeat stage 1's.

## Recompute

`src/exgc80_recompute.py` (δt = 0.01, antisymmetric pair force, closed-form h² line) gives R∞(4) = 0.99498, λ*∞ = 3.8805 and a separation difference of −0.00121, matching the summary to 1e-6. `src/exgc80_pointmodel.py` (post hoc) builds the point-model reading from the records' own charges (`pointmodel_reading.json`). Shared with the main path: the records, kernel and state construction.

## Review (Codex, 2026-12-02, `review/EX-GC80_codex_review.md`)

Reproduced all scores (five of six pass). Its points, all accepted:
- The G effect is not specific to the shift: halving G raises R₀(3) by 0.0036 as well as R₀(4) by 0.0033, so the slope per unit λ barely moves (−0.0404 → −0.0406). The scaled rest force (F/G) rises 2.3% and the moving one 2.7%; the rest normalization and the lapse sector must be examined before attributing the shift in R to gravitomagnetism.
- 0.9950 (h → 0 at fixed G) and 1.0063 (G → 0 at fixed h = 0.15) are different single limits; neither is the joint weak-field continuum value. Two G values fix a line and test no curvature; the point model shares its charges with the force data.
- A Nordtvedt-type reading would need compactness varied in a common external field; varying G changes self-fields and mutual attraction together.
- The job count was wrong (39, not 33); corrected above.

Its recommended next step: freeze the straight-line forecast R₀(4) = 1.004659 at G = 0.0025 (h = 0.15, d = 9.6) before running it, then cross the G and h limits at h = 0.10 and an intermediate spacing.

## Next (not approved)

A G → 0 series (G = 0.01, 0.005, 0.0025) at two or three spacings would test the reading directly: if R₀(4, G → 0) follows the lattice-charge point model at each h and that tends to 1 as h², the moving bound pair has GR's co-moving gravity at λ = 4 in the weak-field continuum limit, and 79's 0.995 is a finite-G (self-gravity) correction to be understood separately.
