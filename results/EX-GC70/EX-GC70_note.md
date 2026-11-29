# EX-GC70 — a reciprocal shift rule: result

2026-11-29 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 (Richard: "you can close 69, 70, 71") | PI go-ahead 2026-11-29 03:13 UTC ("run 70"). 0.42 core-h of a 2 core-h cap. Linux cloud container, Python 3.13.18, numpy 2.5.3. Plan `spec/EX-GC70_plan.md`; code `src/exgc70.py`; scoring `src/exgc70_summary.py`; recomputation `src/exgc70_recompute.py`. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion

Writing the shift interaction as one energy term works as bookkeeping, but it does not remove the λ offset. The reciprocal rule RL conserves energy in a non-uniform well about as well as the integrator allows, and the non-reciprocal PN2 rule does not (21 times worse). But the pair calibration comes out at λ* = 4.32, slightly further from GR's 4 than PN2's 4.28, and the depth-flatness PN2 had is lost (R rises with depth). So the offset is not caused by the missing reciprocity. 69's static predictor, which counts only the source side, also fails for this rule (it said 4.21).

## Scores (gates as registered)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | energy drift, P and RL | < 1e-4 | 7.5e-5, 7.8e-5 | PASS |
| P2 | drift, PN2 over RL | > 10× | 21× (1.6e-3) | PASS |
| P3 | RLq depth slope, κ₀/2 → 2κ₀ | \|slope\| < 0.002 per κ₀ | +0.0025 (R 1.0089, 1.0101, 1.0126) | FAIL |
| P4 | RLq λ*(κ₀/2) | 4.21 ± 0.06 (static predictor) | 4.32 (slope −0.0278 per unit λ) | FAIL |

Checks: C1 Hermiticity 3.9e-15 and expectation 2.4e-15 (PASS); C2 ∂H_β/∂N against finite differences 1.6e-7 (PASS); C3 RLq rest against 64's P rest at κ₀/2, 4.0e-6 (PASS).

Readings:
- **λ = 4?** No: 4.32 is "near 4.26" by the registered reading. Reciprocity does not bring λ* to 4.
- **Lapse back-reaction** (RLq − RL): −0.0003 at κ₀/2, −0.0009 at 2κ₀. Small, it lowers R, and it grows with depth. It flattens the depth slope a little (RL +0.0029, RLq +0.0025) but not enough.
- **RPN2** (reciprocal, exponent 4) also conserves energy (8.0e-5). Its 66 overshoot is a weighting effect, not a reciprocity one.

## Recomputation

The design-matrix F₁ reproduces every R, slope and λ* to 1e-15 (full window). Late window (t ≥ 2): λ* 4.34, depth slope +0.0036, back-reaction −0.0005 and −0.0016, so the conclusions hold in both windows. Energy drifts re-summed from stored components agree. Shared dependencies: records, builders, `evolve`, `coupling`.

## Deviations

- The plan's second path for Eb_w was "from stored B and gB". The energy records do not store B, so the loop recomputation checks the formula on a random state (agreement 1e-16) and the drift is re-summed from the stored components. It does not re-evaluate Eb_w on the run's own fields.
- The reciprocal rules' drift (7.5e-5 to 8.0e-5) sits close to the 1e-4 gate. All three reciprocal rules give about the same floor, which points to time-step error rather than the rule. No dt halving was registered, so none was run.

## What this says about the mechanism (post hoc, not scored)

- The offset is not a failure of action and reaction. Every rule that is reciprocal conserves energy here, yet the pair calibration stays at 4.26–4.32.
- 69's predictor worked for PN2 because only PN2's source is weighted. In RL the coupling is weighted too (N̄ < 1 in the well), which weakens the force the partner feels. A predictor for reciprocal rules would need the coupling side as well. This was not registered and is not tested here.
- What is left is the size of the moving body's momentum source relative to its lapse source, which on this lattice is not E·v to the accuracy GR needs (69: q/E = 1.135 at rest). A rule change that only rearranges where the N weights sit does not change that ratio enough. The next step that bears on the mechanism is to derive the lapse and shift sources from one counting rule for the moving body, rather than another weighting of P.

## Review corrections (after `review/EX-GC70_codex_review.md`, 2026-11-29)

- **The energy residual's cause is open.** The three reciprocal rules share an absolute endpoint change of about −6.7e-8 (PN2: +1.4e-6). The Deviations section's "points to time-step error" is withdrawn as unestablished. The energy recorder sums the interaction over the interior while the Hamiltonian couples links on the full grid, so boundary links are a candidate. A half-time-step rerun with the full interaction expectation and field snapshots would settle it.
- **What 70A establishes.** It covers one packet in a frozen well. Energy balance for the evolving pair, including the work done by the non-variational lapse law, is unverified. The force comparison does not establish momentum conservation or action–reaction.
- **Rest controls.** The scorer uses 64's P rests at κ₀ and 2κ₀; the rule's own rest was checked at κ₀/2 only.
- **Adopted white-paper claim:** "Using a common shift interaction reduced normalized energy drift about 21-fold in a frozen nonuniform well. With the lapse allowed to evolve, the same construction missed the predicted depth-flat force response and the source-based multiplier prediction. Energy conservation of the fully evolving system remains unverified."
