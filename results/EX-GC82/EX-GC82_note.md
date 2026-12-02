# EX-GC82 — does internal stress gravitate, and does binding cancel it? (results)

2026-12-02 | EXPLORATORY | Claude | Plan `spec/EX-GC82_plan.md` (PI go-ahead 2026-12-02 13:53 UTC; trimmed after the pilot stop by the PI's choice at 15:07 UTC, cap 5 core-h). Ran in the cloud (Linux, 4 cores). About 4.4 core-h (3.98 for the three h = 0.2 runs; 0.35 for state building, the stopped pilot and timing; under 0.05 for the statics and calibration). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **Stress gravitates in this model, with the weight the counting rule gives it.** Two knots with the same energy (to 8e-9) but opposite internal stress start with lapse charges that differ by 21% of their energy (h = 0.2: Q/E = 1.163 squeezed vs 0.953 stretched; h = 0.15: the same 21.8% gap). An energy-only source would give no difference. This part is by construction (Q = Σ∂H/∂N), so it checks the implementation, not the mechanism.
- **Binding cancels it, in the one window measured.** Released, the two knots breathe in opposite phase. Each one's in-well Q/E swings through the relaxed value (squeezed 1.17 → 1.03 → 1.07; stretched 0.97 → 1.13 → 1.04 → 1.07). Averaged over t = 4–12, the 21% difference shrinks to −1.7% of E (ratio −0.08 of its start; P6 passes). Each averaged remnant gravitates like the relaxed knot (within −0.004 and +0.008 in Q/E; P7 passes). The source rule does not know about this: the cancellation comes from the matter's own oscillation, as the dilation identity says it should.
- **But the registered checks that make this a clean test failed, so by the plan's own rule P6 and P7 do not count as confirmation.** The lattice dilation identity Q = E + dD/dt drifts by up to 0.033E (P4, band 0.01E). The radiation readout (P5) measured the knots' static tails, not radiation. The exterior-field check (P2) ignored the field box's zero walls.
- **Reading.** The pattern GR needs is there: stress sources gravity instantaneously and averages out for a bound body. It is seen in one breathing cycle, at one spacing, with a lattice identity error about an eighth the size of the effect. It is not yet a result. Whether radiation counts twice is not answered (one post hoc estimate of 1.8, one unreadable).

## Scores (registered, not re-scored)

P1–P3 at h = 0.2 (9.6 box, t = 0 of the runs) and h = 0.15 (14.4 box, statics); P4–P7 at h = 0.2 only (PI's trimmed run). A prediction passes only where every scored spacing passes.

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | Q(0) = 2E₄ | to 1e-6 | exact (0.0) at both h | pass |
| P2 | Q_ext / Q, t = 0 and 6 | 1.000 ± 0.01 | 0.5664–0.5666 for every state, time and h | **FAIL** (comparator) |
| P3 | ΔQ(0) = 2(E₄c − E₄d) at equal E | ±1e-3 relative, nonzero | exact; ΔQ(0)/E = 0.211 (h 0.2), 0.218 (h 0.15) | pass |
| P4 | identity residual ρ(t) − ρ(0) | within ±0.01E | 0.028E (c), 0.033E (d), 0.009E (relaxed) | **FAIL** |
| P5 | Q_out / E_out, t = 6–12 | 2.0 ± 0.2 | 0.57 (c), 0.59 (d) | **FAIL** (readout) |
| P6 | ⟨ΔQ_in⟩ over t = 4–12 vs ΔQ(0) | below 0.2 | −0.081 | pass |
| P7 | ⟨Q_in⟩/⟨E_in⟩ − relaxed Q/E | within ±0.02 | −0.004 (c), +0.008 (d) | pass |

Decision rule: the pass branch needed P3, P5 and P6. P5 failed. The plan's rival reading for a P4 failure says P6 and P7 "cannot be read", and that is the registered outcome: the cancellation is observed but not established.

Note: P3 equals P1 by construction (at rest Q = 2E₄ term by term), as the plan said; it confirms that the stress weight is in the source, not that the substrate supplies it.

## What went wrong, and what the numbers say post hoc

- **P2: the comparator ignored the box walls.** The static lapse solve uses zero walls at 16.2, so r(1 − N) is not constant over r = 5–10. A unit point charge on the same box and window gives 0.56642 (h 0.15) and 0.56660 (h 0.2) (`src/exgc82_pointcal.py`, written after P2 was seen). Divided by that, every state's exterior charge equals its Q to 1e-4, at t = 0 and t = 6. The propagation is fine; the registered prediction was wrong. (74 already found a fixed-wall box effect; the plan should have used it.)
- **P5: the outer region holds the knot's tail, not just radiation.** Even the relaxed knot has 1.1% of its energy beyond r = 4, mostly gradient energy, which carries no lapse charge (weight 0). The stressed knots radiate only about 0.4–0.6% of E by t = 12, so the tail dominates the ratio. Post hoc, subtracting the relaxed run's outer region gives 1.8 for the squeezed knot (close to 2) and nothing usable for the stretched one (its tail is larger than the relaxed one's). Not a result.
- **P4: the lattice identity residual depends on the knot's shape.** At t = 0, ρ is 0.096E (squeezed), 0.070E (relaxed) and 0.049E (stretched): the lattice excess grows as the knot gets finer relative to h, as expected. As the knots breathe, ρ follows the shape, so it drifts by about 0.03E. That is about an eighth of the 0.21E stress swing, so the cancellation in P6 is larger than the identity error, but the plan set the band at 0.01E.
- **The relaxed knot also moves.** Padded from its 7.2 box into 9.6, it relaxes its tail and its in-well Q/E wanders by ±0.014 (1.048–1.076). P7's reference (its t = 0 total Q/E) carries that uncertainty.
- **Window.** The breathing period is roughly 8, so t = 4–12 is about one cycle. The amplitude decays slowly (squeezed: 0.10 → about 0.04 by t = 4–12). A longer run would show whether the average stays at the relaxed value.

## Checks

- C1 padding: E reproduced to 1.4e-12 (both h).
- C2 energy conservation over T = 12: |ΔE|/E ≤ 2.2e-10.
- C3 momentum: |ΣP| ≤ 2.4e-8.
- C4: not a check (plan error recorded before the run); ρ(0) reported above.
- C5 recomputation (`src/exgc82_recompute.py`, own differencing and windows): P3, P4, P5, P6 and P7 agree with the summary to 1e-15.
- States: E_c − E_d = 9.2e-9 (h 0.2), 2.3e-9 (h 0.15); s_d = 1.1217 and 1.1235.

## Limits

One spacing for the dynamics, one breathing cycle, one matter model (Skyrme, B = 1), spherical stress only, weak-field limit. S1 (universal tick and hop counting) and S2 (q = ∂H/∂N) are supplied, as the plan states. Nothing here derives them.

## Files

`src/exgc82.py`, `src/run_exgc82.sh`, `src/exgc82_summary.py`, `src/exgc82_recompute.py`, `src/exgc82_pointcal.py` (post hoc). Records `results/EX-GC82/run_h0.2_L9.6_{c,d,r}_T12.json`, `static_h0.15_L14.4.json`, `states_*.json`, `summary.json`, `recompute.json`, `pointcal.json`, logs.
