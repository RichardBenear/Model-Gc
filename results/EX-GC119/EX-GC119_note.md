# EX-GC119 note — a fourth Pauli–Villars field and the uniform (graviton-mass) term

2026-12-05 | EXPLORATORY | Claude | PI CLOSED 2026-12-05 22:21 UTC ("close gc118 and gc119") | [Plan](../../spec/EX-GC119_plan.md) (committed before the run) | PI go-ahead 22:00 UTC, default cap 2 core-h; used **0.52 core-h** (40 records, in-run stop not reached). Cloud, Linux, Python 3.13.18, numpy 2.5.3. CVM, our construction.

## Result first

**U1 fails; U2 and U3 pass.** Under the frozen reading, the surviving uniform term is the continuum cosmological-type term, and it is removed by STr M⁴ ln M² = 0, which is a tuning of the PV masses.

- **The approved step (M6, STr M⁶ = 0) shrinks the uniform term but does not fix it.** |Π(0)| falls 4× (−2.75e-5 to −6.7e-6), but it stays tachyonic, with m_g = 1.79μ against the target < 1.49μ (U1 FAIL).
- **The cosmological-type condition is the lever.** Imposing STr M⁴ ln M² = 0 (M4ln) or both conditions flips Π(0) to **positive**: the graviton mass is no longer tachyonic. "both" has the smallest |Π(0)| of the three (3.0e-6; U2 pass).
- **M4ln is also the most covariant design so far.** One G 2K₊/K_N = **0.2500**, speeds **1.0001 / 1.0002 / 0.9999**, gauge residuals 2.1% / 0.6%.
- **M6 keeps GC118's passes** (U3 pass): F(0) 2.10e-4 > 0, F′(0) < 0, no ghost below 2μ, one G 0.2468, speeds 0.989–0.992, gauge 1.5% / 3.0%.

None of the three designs gives a massless graviton. Π(0) changes sign between M6 (−6.7e-6) and M4ln (+7.5e-6), so a design between them has Π(0) = 0 (post hoc, below).

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| U1 | m_g(M6) < 0.5 × m_g(GC118) = 1.49μ | 1.79μ, still tachyonic (Π(0) = −6.7e-6) | **FAIL** |
| U2 | \|Π(0)\| smallest for "both" | M6 6.7e-6, M4ln 7.5e-6, both 3.0e-6 | pass |
| U3 | M6 keeps GC118's passes (F(0) > 0, no ghost, one G ±5%, speeds ±5%, gauge ≤ 5%) | 2.10e-4; F′(0) −1.33e-5, no zero; 0.2468; 0.989–0.992; 1.5% / 3.0% | pass |

## All three designs (reported)

| Design | Π(0) | sign | m_g/μ | F(0) | one G | speeds [111]×, [110]+, [110]× | gauge ξ_t, ξ_y |
|---|---|---|---|---|---|---|---|
| GC118 (A) | −2.75e-5 | tachyonic | 2.98 | 3.10e-4 | 0.2447 | 0.982–0.987 | 2.6%, 4.6% |
| M6 | −6.74e-6 | tachyonic | 1.79 | 2.10e-4 | 0.2468 | 0.9894, 0.9925, 0.9912 | 1.5%, 3.0% |
| M4ln | +7.54e-6 | massive, normal sign | 2.30 | 1.42e-4 | 0.2500 | 1.0001, 1.0002, 0.9999 | 2.1%, 0.6% |
| both | +2.99e-6 | massive, normal sign | 1.77 | 9.6e-5 | 0.2486 | 1.0009, 1.0013, 0.9994 | 3.1%, 1.4% |

All designs: F′(0) < 0 and no zero of F(−ω²) below 2μ (positive norm, no ghost). Imaginary parts ≤ 2.8e-17.

## Post hoc (not scored): tuning the uniform term to zero

Responses are linear in the weights, and any affine mix of M6 and M4ln weights still satisfies STr M⁰,², ⁴ = 0. The mix with t = 0.528 of M6 (PV weights −16.08, +24.29, −14.26, +3.05) has Π(0) = 0 by construction. With the same records it gives F(0) 1.78e-4, no ghost, one G **0.2480**, speeds 0.993–0.995, gauge 1.3% / 2.1%. This is one tuned number, the counterpart of setting GR's Λ, and it is chosen after seeing the data.

## Reading

- The uniform term in GC118 was mainly the continuum cosmological-type piece STr M⁴ ln M² (the Λ-like vacuum energy of the induced action), not a lattice artefact: removing M⁶ alone left it tachyonic, while removing M⁴ ln M² flipped its sign and made one G and the light cone near-exact.
- So the CVM with PV-regulated spinor fermions reproduces the usual induced-gravity picture: G comes out positive and of the right one-G form without tuning, but the cosmological term needs one tuning, exactly as in continuum Sakharov gravity.
- The remaining residual after the cosmological condition (Π(0) of a few e-6, normal sign) is presumably lattice-scale (M⁶ and beyond). It is small but not zero.

## Limits

- Gauge residuals at L = 16 only; the L = 20 gauge check (about 1.5 core-h) was not run.
- PV masses 0.4–0.8 are not far below the lattice scale; weights are up to ±50 for "both".
- The post hoc Π(0) = 0 mix is a fit to these records, not a prediction.

## Recompute

`src/exgc119_recompute.py` solves the PV weights independently (least squares on the supertrace rows), writes K₊ out as 2a − xxyy/2, fits F with a Chebyshev series and finds zeros with polynomial roots. It reproduces the scorer for all three designs: one G to 1e-7, Π(0) and m_g to 1e-9 relative, F(0) and F′(0) to 1e-12, gauge residuals to 1e-6. Shared dependencies: the raw records and the response engine.

## Files

`spec/EX-GC119_plan.md`, `src/exgc119.py` (driver), `src/exgc119_score.py`, `src/exgc119_recompute.py`, `results/EX-GC119/records/` (40), `EX-GC119_results.json`, `EX-GC119_recompute.json`, `run.log`.

## Addendum (2026-12-06, after closure): the uniform TT term is not the cosmological term

The GC121 paper check found that the response engine measures uniform responses along g = exp(h), which preserves volume for traceless h. A covariant Λ√g therefore contributes nothing to the TT uniform term. The reading above, "the survivor is the continuum cosmological-type term", is withdrawn.
- The covariant vacuum energy sits in the trace direction: a = b ≈ ρ/4, matching the continuum STr m⁴ ln m² to 6–18%.
- The TT Π(0) is a non-covariant lattice term. STr M⁴ ln M² = 0 cancelled it as a lattice m⁴ ln m² dependence.
- The registered scores are unchanged. See `results/EX-GC121/EX-GC121_note.md`.
