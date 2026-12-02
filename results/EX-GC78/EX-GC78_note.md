# EX-GC78 — the t = 0 pair force with an identical-matter control (results)

2026-12-01 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC78_plan.md` (PI go-ahead 2026-12-01 05:48 UTC). Ran in the cloud (Linux, 4 cores, Python and NumPy versions in each record), 0.41 core-h against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **The clean control works, and the moving knot pair's gravity comes out GR-like as the lattice is refined.**
  - h = 0.2: R₀(4) = 1.0038, λ* = 4.098.
  - h = 0.15: R₀(4) = 0.9999, λ* = 3.997.
  - ~~At h = 0.15 the co-moving pair needs λ = 4 to one part in 10⁴~~ [Correction 2026-12-01, after the Codex review: 1e-4 is the size of the R₀(4) − 1 residual, not of λ. At h = 0.15, λ* differs from 4 by 0.003 (0.08%).] λ = 4 is the value the continuum (GR) shift coupling has.
- **~~The excess shrinks faster than predicted.~~** [Correction: R₀(4) − 1 changed sign, from +0.0038 to −0.0001. Two spacings with a sign change do not fix a convergence law; competing errors or a crossing near this resolution are equally possible.] P3 predicted the excess would fall as h² (ratio 0.56 ± 0.15, so R₀(4) ≈ 1.002 at h = 0.15). It fell to zero (ratio −0.03). P3 therefore fails, but in the direction of the continuum answer, not away from it. With two spacings we cannot tell the true power law.
- **The rest pull and the shift slope match their predictions at both spacings:** rest pull 0.944 and 0.964 of Newton (P4, 0.93 ± 0.05), slope −0.039 and −0.040 (P5, −0.038 ± 0.006).
- **P1 and P2 fail narrowly at h = 0.2:** λ* = 4.098 against 4.186 ± 0.06, and R₀(4) = 1.0038 against 1.006–1.018. The h = 0.2 value lies just inside H_GR's band (1.000 ± 0.004). The point model built from 75's lattice charges overstated the pair's excess even at h = 0.2.
- **What it means for the mechanism.** 75 showed the lattice's coincidence-weighted counting makes stress gravitate and that, for a bound knot, the stress excess vanishes as h → 0. This run shows the same for a *moving* bound pair: the gravitomagnetic (shift) part with the counting rule's λ = 4 gives the GR co-moving ratio R = 1 as the lattice is refined. So, for bound bodies, λ = 4 is what the lattice needs, not a fit. It does not say *why* the lattice counts by coincidences; that remains the open mechanism question.

## Scores (registered, not re-scored)

| | Quantity | Prediction | h = 0.2 | h = 0.15 | |
|---|---|---|---|---|---|
| P1 | λ* (h = 0.2) | 4.186 ± 0.06 | 4.098 | (3.997) | FAIL |
| P2 | R₀(4) (h = 0.2) | 1.006–1.018 (H_GR 1.000 ± 0.004) | 1.0038 | (0.9999) | FAIL (inside H_GR) |
| P3 | h² ratio | 0.56 ± 0.15 | −0.032 | | FAIL (excess changes sign) |
| P4 | rest F_grav ÷ Newton | 0.93 ± 0.05 | 0.944 | 0.964 | pass, pass |
| P5 | R₀(4) − R₀(3) | −0.038 ± 0.006 | −0.039 | −0.040 | pass, pass |

Decision rule: none of its three cases applies exactly. R₀(4) − 1 is 0.0038 at h = 0.2 (not within 0.002 of 1) and 0.0001 at h = 0.15; the ratio is far below 0.85, so the excess does go away with h ~~, faster than h²~~ [correction: at these two spacings; no rate can be inferred].

## Forces (lower knot, δt = 0.005, `summary.json`)

| | F_on | F_off (Skyrme push) | F_grav |
|---|---|---|---|
| h = 0.2 rest | −2.536e-4 | −4.300e-4 | 1.764e-4 |
| h = 0.2 mov4 | −2.475e-4 | −4.209e-4 | 1.735e-4 |
| h = 0.2 mov3 | −2.407e-4 | −4.209e-4 | 1.802e-4 |
| h = 0.15 rest | −3.185e-4 | −4.901e-4 | 1.716e-4 |
| h = 0.15 mov4 | −3.119e-4 | −4.800e-4 | 1.681e-4 |
| h = 0.15 mov3 | −3.051e-4 | −4.800e-4 | 1.749e-4 |

The direct Skyrme push is 2.3–2.8 times the gravitational pull, which is why 77's mismatched control was fatal and why the identical-matter control matters.

**Comparison with 76 (reading).** 76's T = 0.3 pipeline test from the same h = 0.2 starts gave R(4) = 1.0038, the same as R₀(4) here; its post hoc early window gave 1.005–1.008 and a rest pull of 0.94 Newton (0.944 here).

## Checks

- C1: final field residuals 3e-11 to 9e-11: pass (< 1e-9).
- C2: F_grav at δt = 0.01 and 0.005 agree to 1.2e-6 relative: pass (< 1e-3). (The summary's `C3` key lists the same comparison for F_on and F_off separately, 2e-5 to 5e-5.)
- C3: the matter arrays' SHA is unchanged between the on and off evaluations (asserted in code; every job completed).
- C4: rest knots are 75's at h = 0.2 and 75's rebuild at h = 0.15, SHA-checked (`rest_source` in each record).

## Recompute

`src/exgc78_recompute.py` (δt = 0.01 forces, least-squares line in λ) gives R₀(4) = 1.00381 / 0.99988, λ* = 4.0978 / 3.9970 and h² ratio −0.032, matching the summary to 1e-6. Shared with the main path: the records, the kernel and the state construction.

## Review (Codex, 2026-12-01, `review/EX-GC77-78_codex_review.md`)

The review reproduced every number above and accepted the same-state control. Its qualifications, all accepted:
- Spacing, separation (9.2 → 9.3) and grid parity changed together. `halves` drops the middle plane on the odd h = 0.2 grid but not on the even h = 0.15 grid. Neither effect has been measured.
- The total initial force on each knot is still outward (Skyrme repulsion); F_grav is the field-induced change of the half-box momentum flux, not yet shown to be a clean mutual two-body force (no single-knot baseline).
- `pair_state` adds the two knots' velocity arrays instead of using the product-rule velocity of the quaternion product.
- One speed, orientation and field strength.

## Limits

- Two spacings only, so the convergence power is unknown. h = 0.1 would settle it (roughly 3× the field grid per side; memory makes it a PC run).
- Unrelaxed knots: the force belongs to the instantaneous product-ansatz state in its self-consistent well. 76's evolved early window from the same starts agrees at h = 0.2.
- The h = 0.15 knot is 75's rebuild, which differs from 26E2's by 6e-4 in E₂ and E₄ (75's C3).
- One separation and one orientation.
