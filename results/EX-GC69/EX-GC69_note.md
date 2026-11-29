# EX-GC69 — the pair calibration λ* tracks a static source mismatch: the shift's source and the lapse's source are not the same body's energy and momentum

2026-11-29 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 (Richard: "you can close 69, 70, 71") | [Plan](../../spec/EX-GC69_plan.md) (pushed before any run; PI go-ahead 2026-11-29 02:39 UTC) | 0.55 core-h on the cloud container (Linux, Python 3.13.18, numpy 2.5.3; 4 processes). Scoring: `src/exgc69_summary.py` → `summary.json`; recomputation: `src/exgc69_recompute.py` → `recompute.json`. This is our construction, not LaViolette's Model G and not Chain Theory.

## Conclusion

**1. A static number computed at t = 0 predicts the dynamic pair calibration.** The registered field-generation reading is η_q = Σj_x (1 + v_E²)/(Σq v_E). It is the shift charge (here PN2's) over the lapse charge, scaled by the continuum relation q = E(1 + v²). For the nominal packets on the base lattice, 4/η_q gives:

| V | 4/η_q (static, t = 0) | pair λ* (68, dynamic) |
|---|---|---|
| 0.1 | 4.341 | 4.360 |
| 0.2 | 4.283 | 4.278 |
| 0.3 | 4.207 | 4.217 |

These agree within 0.02 and follow the speed drift, so the registered reading is met: **the source normalisation sets the offset.** It is less exact elsewhere:
- on the fine lattice, 4.373 against 4.316;
- for the boosted packet, 4.267 against 4.330;
- for the width scan (post hoc, not registered), 4.40 and 4.17 against 4.48 and 4.10 at σ = 4 and 6.5.

So η_q carries most of the variation, but not all of it.

**What η_q measures.**
- The lapse charge q = ∂H/∂N exceeds the energy even at rest: q/E = 1.1355 on the base lattice and 1.1367 on the fine one. The coincidence weights N_xN_y count the hopping energy twice.
- The momentum source P is close to energy × velocity (ΣP/(E v_E) = 1.038 in flat N at V = 0.2).
- So the shift's source and the lapse's source are not the energy and momentum of the same body in the same proportion as in GR. λ* compensates the ratio. GR's λ = 4 presupposes the two sources match.

*Interpretation.* The 4.26 is not a deficit of the frame-dragging coupling. It is the mismatch between two separately chosen source rules. A rule that derives both sources from one functional, the lapse source as ∂H/∂N and the shift source as ∂H/∂β of the same coincidence-weighted H, would remove the mismatch by construction. That is the reciprocity study, which is next.

**2. The registered force-normalisation predictions all failed.**
- **P1.** The boosted packet at λ = 4, V = 0.2 gave R = 1.0107 against the predicted 1.0040 ± 0.0015. That is not the energy-ratio value, and not the nominal 1.0078 either.
- **P3.** Its λ-slope is −0.0324 against −0.0281 ± 0.002.
- **λ\*.** Together these give a boosted λ* of 4.33. The registered reading is "preparation does not matter" (near 4.28).
- **P2.** The boosted scalar-only growth from V = 0.2 to 0.3 is 2.42 against 2.25 ± 0.10 (nominal 2.49). At λ = 4, the boosted V = 0.3 departure from V² scaling is +0.0006, against −0.0022 nominal.
- **Caveat (C2).** The boost is approximate: it uses the lattice dispersion in a continuum boost. The boosted packets move at v_E = 0.189 for V = 0.2 and 0.278 for V = 0.3, below V by 0.011 and 0.022 (C2 failed at V = 0.2 and 0.3). So P1 to P3 test an imperfect boost.
- **P4, width.** The width scan shows the largest effect in the study. At V = 0.2, R = 1.0136, 1.0078 and 1.0027 at σ = 4, 5 and 6.5 (λ* = 4.48, 4.28 and 4.10). The energy-ratio normalisation does not remove this: R_E = 1.0081, 1.0040 and 1.0003, so P4 failed.
  - The scan changed the depth by +3.4% and −8.2% (C3 failed). PN2's R was depth-flat to ±0.0002 over a factor of 4 in depth (66), so this cannot account for the width effect.
  - So the pair calibration depends on packet size at fixed separation, and the static η_q follows that trend in part.

| | What was scored | Result | Verdict |
|---|---|---|---|
| P1 | boosted PN2, λ = 4, V = 0.2: R = 1.0040 ± 0.0015 | 1.01068 | FAIL |
| P2 | boosted λ = 0 growth 0.3/0.2 = 2.25 ± 0.10 | 2.424 | FAIL |
| P3 | boosted λ-slope −0.0281 ± 0.002 | −0.0324 | FAIL |
| P4 | width σ = 4, 6.5: R_E = 1.0040 ± 0.0015 | 1.00812, 1.00032 | FAIL |
| reading | boosted λ* | 4.33 | "preparation does not matter" (near 4.28) |
| reading | 4/η_q tracks the pair λ*(V) within 0.05 (base, nominal) | 0.003–0.02 | source normalisation sets the offset |
| reading | boosted V = 0.3 departure, λ = 0 / λ = 4 | +0.0244 / +0.0006 | nominal: +0.029 / −0.002 |

## Checks

- **C1.** The boosted builder at V = 0 is the rest packet (1 − 4.7e-15): PASS.
- **C2.** The boosted v_E equals V to 0.005: FAIL at V = 0.2 and 0.3, as above. Reported, as planned. The boost is approximate.
- **C3.** The width-scan potential at the separation equals σ = 5's to 2%: FAIL (+3.4%, −8.2%). κ normalised by charge does not fix the midpoint potential when the packet width changes. Mitigated by PN2's depth-flatness (66).

## Recompute

- **F₁:** refitted by an explicit design matrix. The full window reproduces every R. With t ≥ 2, boosted λ* is 4.357, the boosted λ = 0 growth is 2.421, and the width R values are 1.0145, 1.0086 and 1.0031: the same pattern.
- **Flat charges:** a second path, spectral sums over the packets' k-weights, reproduces the lattice statics: q/E 1.1629 and P/(E v) 1.0384 at V = 0.2 nominal, against 1.16290 and 1.0384.
- **Shared:** builders and evolve. The width-scan η_q is post hoc.

## What this means

- The λ calibration question has an answer at the source level. The pair's λ* is set mostly by how the momentum source compares with the lapse source of the same packet. On this lattice the two differ by 6–9%, depending on speed, width and resolution, because the coincidence weights enter q and P differently.
- This points away from further calibration of λ and toward one interaction in which the lapse source and the shift source come from the same weighted Hamiltonian: the reciprocity study the PI chose next.
- The force-normalisation question, which preparation is the "right" moving state, is not settled. The approximate boost and the width scan show the pair ratio depends on the packet state at the 0.5–1% level.

## Deviations

- C2 and C3 failed (the approximate boost, and a depth change in the width scan); recorded above.
- The γ_E values for σ = 4 and 6.5 were computed after the runs. They are the deterministic quantity the plan names.
- The width-scan η_q is post hoc.
