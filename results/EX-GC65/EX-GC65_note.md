# EX-GC65 — the in-plane miss is the source's near field, not the detector; the depth trend is physics, not the box

2026-11-28 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 | [Plan](../../spec/EX-GC65_plan.md) (pushed before any run; PI go-ahead 19:57 UTC; cap raised 2 → 2.2 core-h at 20:13 UTC) | 1.97 core-h on the cloud container (Linux, Python 3.13.18, numpy 2.5.3; 4 processes). Scoring: `src/exgc65_summary.py` → `summary.json`; recomputation: `src/exgc65_recompute.py` → `recompute.json`. Responds to `review/EX-GC64_codex_review.md`, priorities 1 and 2. This is our construction, not LaViolette's Model G and not Chain Theory.

## Conclusion

**1. The 64 in-plane spin miss is in the field, not the detector. My guess (Σ's shear response) was wrong.**
- The frozen 60 coefficients, applied to the probe-weighted gradients of each static field, predict the hybrid/PS Σ ratio before any probe runs: to 1.4 × 10⁻⁶ on axis, 2.9 × 10⁻⁴ in the plane at d = 16 and 6 × 10⁻⁵ at d = 24.
- J, which is almost shear-blind, shows the same deficit: 0.9879 at d = 16 and 0.9908 at d = 24, against the dipole ratio 0.9930.
- The deficit falls from 0.0051 to 0.0022 between d = 16 and 24, a factor 2.3. That is close to (24/16)² = 2.25, the fall-off of a moment two orders above the dipole relative to the dipole.
- So the counted orbital current and P differ in shape, not only in strength, and the difference shows in the near field in the plane. P2 (J at the dipole ratio) fails as registered.

**2. The momentum rule's dependence on well depth is a depth effect, not a box effect.**
- Going from the 49³ to the 65³ box changes the depth slope R(P, 2κ₀) − R(P, κ₀/2) by 1.8% (−0.0134 to −0.0132).
- The counted rule's offset from P carries over to the larger box to within 0.0001 at both depths.
- Own rest controls change R by 5 × 10⁻⁵.

| | What was scored | Result | Verdict |
|---|---|---|---|
| P1 | Σ ratio H/PS within 0.002 of the frozen-coefficient prediction (axis 16, plane 16, plane 24) | −1.4e-6, −2.9e-4, −6.1e-5 | PASS |
| P2 | J ratio within 0.003 of the dipole 0.9930 (plane 16, plane 24) | −0.0051, −0.0022 | FAIL (plane 16) |
| P3 | plane 24 closer to the dipole than plane 16 | −0.0030 vs −0.0073 | PASS |
| P4 | ΔR(D2-E1 − P) at n = 65 within 0.002 of n = 49 | shallow 0.00526 vs 0.00536; deep 0.00560 vs 0.00571 | PASS |
| P5 | own rest vs shared rest R within 0.001 | −4.7e-5, −5.1e-5 | PASS |
| reported | depth slope of R(P): n = 49 vs 65 | −0.01341 vs −0.01317 (−1.8%) | depth reading |

## Checks

| | | | |
|---|---|---|---|
| C1 | axis-16 PS rate = 64's | identical (0) | PASS |
| C2 | even part / odd part < 1e-6 | 1.5e-8 | PASS |
| C3 | reused 64 records unchanged (19 files) | hashes equal | PASS |

**Recompute.**
- Odd rates by lstsq on the saved angles agree with the scorer.
- The prediction rebuilt from the saved gradient matrices with K60 written out agrees.
- F₁ by design matrix gives the same R. With t ≥ 2, the n = 65 ΔR values are 0.00521 and 0.00550.
- Shared dependencies: records, builders, Hamiltonians.

## Post hoc (not scored): what the depth trend means

R(P) in the 49³ box at κ₀/2, κ₀, 2κ₀ is 1.0031, 0.9986, 0.9897. That is linear in κ (a quadratic fit's κ² coefficient is 1 × 10⁻⁴).
- Linear in κ in a force *ratio* means a κ² term in the force: a nonlinear (post-Newtonian) term that is not boost-invariant.
- In GR the co-moving pair is a boosted static solution, so R = 1 at every depth.
- So at λ = 4 this model's nonlinear sector breaks the boost at about 0.9% per κ₀.
- The κ → 0 intercept is 1.0076 (1.0077 with t ≥ 2).

Taken at face value, with the 52/53 slope dR/dλ = −0.0294, the linear (κ → 0) theory in this box would need λ ≈ 4.26 rather than 3.91. That number borrows a slope measured in a different box and fit window, so I give it as an indication only. What is solid is the qualitative point: **λ* = 3.91 was the value at one depth, and it mixes the linear coupling with a nonlinear error.** The λ question should be asked at κ → 0, and the nonlinear sector (how N weights the shift law and the coupling) needs its own test.

## Deviations

1. **The cap was raised from 2 to 2.2 core-h** (PI, 20:13 UTC) once the first n = 65 runs projected 2.05. Final: 1.97.
2. **P2's basis was wrong.** I expected J to read the dipole ratio because it is shear-blind. But the hybrid's local rotation differs from the dipole ratio too, so J follows the field, as P1 shows.

## What it means

- **Detector:** settled. The frozen calibration predicts the probe in the hybrid field to 3 × 10⁻⁴. Σ and J both follow the local field.
- **Source:** the counted current and canonical momentum agree in strength scaling (64) but not in near-field shape. A dipole match does not decide which is right. A test that can tell them apart needs the near field of a source with known GR multipoles.
- **λ:** the target moves. Lorentz invariance at λ = 4 holds only at one depth. The linear coupling and the nonlinear N-weighting need to be separated before an event count can be asked to give "the" λ.
- **Next: the mechanism step (EX-GC66, not approved).** A rule that tallies directed coincidences as events, scored at κ → 0 (two shallow depths, extrapolated) and with matter–field energy exchange recorded in a real well. Its count normalisation predicts a held-out pair force. The depth result is a second target for the same rule: if the coincidence weights are the mechanism, they should also fix the nonlinear (κ²) term.
