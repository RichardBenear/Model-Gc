# EX-GC68 — the weighted calibration is stable under refinement; its value depends on how speed is defined and on the speed itself

2026-11-28 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 | [Plan](../../spec/EX-GC68_plan.md) (pushed before any pair run; PI go-ahead 22:21 UTC) | 1.74 core-h on the cloud container (Linux, Python 3.13.18, numpy 2.5.3; 4 processes), under the 2 core-h cap. Scoring: `src/exgc68_summary.py` → `summary.json`; recomputation: `src/exgc68_recompute.py` → `recompute.json`. This is our construction, not LaViolette's Model G and not Chain Theory.

## Conclusion

**1. Refining the lattice by 2/3 does not move the weighted rule's calibration toward 4.**
- The coincidence-rate rule PN2 at κ₀/2 and V = 0.2 has R(λ = 4) = 1.00780 on the base lattice and 1.00885 on the fine one.
- The λ-slope is −0.02807 on the base lattice and −0.02803 on the fine one.
- λ*(κ₀/2, V = 0.2) is therefore 4.278 on the base lattice and 4.316 on the fine one, a difference of +0.04. That is resolution-stable by the registered reading.
- The +0.001 shift is the same one 67 found for the plain and scalar-only rules.

So the offset is not a leading lattice-spacing effect at these two resolutions. A third spacing would be needed to test a continuum trend.

**2. About half of "4.26" comes from how the speed is defined.**
- The packets' mean velocity is 13% below the nominal V, because the momentum spread sits on a curved dispersion. Their energy ratio γ_E is 1.0168 at V = 0.2, against the nominal γ of 1.0206.
- With γ_E in place of the nominal γ, λ* is 4.14 on the base lattice and 4.19 on the fine one.
- The registered primary is the nominal normalisation; the γ_E form is the predeclared secondary. Neither is shown to be the right one.

**3. The speed dependence lives in both sectors at once, and no single λ makes R = 1 at every speed.** With the PN2 rule fixed:
- The scalar-only arm (λ = 0) and the shift's λ-slope both grow faster than V². From 0.2 to 0.3 they grow by 2.49 and 2.53 times, where V² scaling gives 2.25.
- At λ = 4, the V = 0.3 departure from V² scaling (−0.0022) is the small difference between two large higher-order pieces: +0.029 from the scalar sector and about −0.031 from the shift.
- Because the two grow at slightly different rates, the calibration drifts with speed:
  - nominal normalisation: λ*(V) = 4.36, 4.28 and 4.22 at V = 0.1, 0.2 and 0.3;
  - γ_E normalisation: 4.21, 4.14 and 4.11.

*Interpretation.* At higher order in V, a scalar lapse plus a shift with one multiplier cannot cancel the preferred-frame effect at every speed in this rule set. In GR the higher-order cancellation also involves the spatial metric and the source's γ factors, which this model carries only through N. This is a reading, not a test.

| | What was scored | Result | Verdict |
|---|---|---|---|
| P1 | base PN2, λ = 4.26, V = 0.2: R = 1.000 ± 0.002 | 1.00050 | PASS |
| P2 | fine − base, PN2 λ = 4: Δ = +0.0010 ± 0.0007 | +0.00105 | PASS |
| P3 | λ-slope fine = base within 0.003 | −0.02803 vs −0.02807 | PASS |
| P4 | λ-slope ratios V 0.1/0.2 = 0.25 ± 0.05; 0.3/0.2 = 2.25 ± 0.25 | 0.237; 2.530 | FAIL (V = 0.3, by 0.03) |
| P5 | λ = 0 ratios 0.25 ± 0.03; 2.25 ± 0.10 | 0.242; 2.494 | FAIL (V = 0.3) |
| reading | fine λ* within 0.05 of base | 4.316 vs 4.278 | resolution-stable |
| reading | D(0) ≈ D(4) within 0.0015 (sector of the V = 0.3 departure) | D(0) +0.0293, D(4) −0.0022, D(4.26) −0.0042 | mixed: both sectors, nearly cancelling |
| reading | measured-velocity normalisation shrinks the departures | λ* 0.13–0.15 lower; D(4) −0.0012 | partly |

## Checks

- **C1.** Base PN2 rests at λ = 4 and 4.26 agree to 3.0e-5: PASS (gate 1e-4). One fine rest is therefore justified.
- **C2.** PN2 at λ = 0 equals 67's P at λ = 0, V = 0.2 exactly (relative difference 0): PASS.
- **C3.** The k-space and commutator velocities agree to 2.5e-6: PASS.
- **C4.** The base PN2 λ = 4, V = 0.2 rerun reproduces 66's F₁ exactly: PASS.

## Recompute

F₁ was refitted by an explicit [1, t, t²] design matrix, with the full window and with t ≥ 2 (t ≥ 3 on the fine lattice), in both normalisations:

| Window | λ*(V) at V = 0.1, 0.2, 0.3, nominal | γ_E | fine λ*, nominal / γ_E | Growth from 0.2 to 0.3: λ-slope, λ = 0 |
|---|---|---|---|---|
| full | 4.360, 4.278, 4.217 | 4.210, 4.143, 4.110 | 4.316 / 4.186 | 2.530, 2.494 |
| t ≥ 2 | 4.389, 4.308, 4.247 | 4.241, 4.172, 4.141 | 4.348 / 4.218 | 2.524, 2.489 |

Shared with the scoring path: records, builders, evolve.

## What this means for λ = 4

- The calibrated number is not a property of the shift coupling alone. It depends on the speed definition (0.13–0.15) and on the speed (about 0.14 between V = 0.1 and 0.3).
- It is stable under one refinement (+0.04).
- At the lowest speed tested and with the measured packet energy, λ* is 4.21. The extrapolation V → 0 is not attempted from three speeds with this curvature.
- What can be said: in this rule set, λ = 4 is GR's leading value up to an offset of about 0.1–0.4 that the experiment cannot yet attribute.

The cleanest next test of the coupling itself is not this pair at all. It is a direct readout of the shift's frame-dragging strength from a prescribed moving source, which 57 and 61 already do at the 1% level.

## Deviations

- None in procedure. P4 and P5 failed at V = 0.3 as registered.
- The γ_E and ⟨v⟩ inputs were computed while writing the plan, before any pair run, and are recorded there.

## Review notes (2026-11-28, after `review/EX-GC68_codex_review.md`)

- "About half of 4.26 comes from how the speed is defined" goes further than the data. The data show normalization sensitivity (4.28 → 4.14). Assigning the change physically needs an independent force-transformation benchmark.
- "No single λ makes R = 1 at every speed" needs an accuracy target. One frozen 4.26 gives 1.00067, 1.00050 and 0.99691, a largest error of 0.31%.
- The D3 shift-on versus shift-off difference (−0.0315) is an operational comparison. It is not a pure shift-sector term.
- The recompute's D3 uses the nominal factor 2.25 under γ_E as well. With the measured velocity ratio, as the plan specifies, D(4) is −0.00138 instead of −0.00121. The conclusion is unchanged.
