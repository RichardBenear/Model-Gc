# EX-GC84 Stage A — does a bound knot's stress excess average out? (results, h = 0.2)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 82-84") | Claude | Plan `spec/EX-GC84_plan.md`, Revision 1, Stage A (PI go-ahead 2026-12-02 19:46 UTC, cap 12 core-h, PI's PC). Ran on the PI's PC (Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), four single-core jobs in parallel, about 4.9 h wall. **15.70 core-h, over the 12 core-h cap by 3.7 (31%)**; see Deviations. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **P2 passes for both states, with a wide margin.** In the second window (t = 8–16) the squeezed and stretched knots' mean core stress excess, minus the relaxed control's, is +0.038 (squeezed) and −0.031 (stretched) of its t = 0 value at r < 6, and +0.031 and −0.030 at r < 4 (band ±0.20). All validity conditions hold (A1, P1, P4, P5). By the registered decision rule: **in this model the mean core stress excess of the prepared knots approaches the relaxed knot's within 20% in the second window, at h = 0.2** (in fact within about 4%).
- **How it happens: ~~mostly the knots relax, not only that the swing averages~~ both a smaller swing and averaging across it** [Correction after the Codex review: the evidence supports both; the energy ledger cannot say how much of the stress reduction is radiation]. The breathing amplitude of (Q − E)_r6 falls from 0.148E / 0.146E in W1 to 0.028E / 0.025E in W2 (about a factor of 6). The absorber took up 0.0037E from each run, about 83% of the 0.0045E energy the stressed states carry above the relaxed knot, ~~So the knots radiate away most of their excess stress energy within one breathing period (about 10 time units) and settle toward the relaxed knot; what remains oscillates around it.~~ [Correction after the Codex review: that 83% is by t = 16. By t = 10 the absorber had taken only 8.5% (squeezed) and 21.5% (stretched), because waves take time to reach it. The final ledger shows substantial energy export over the run, but not when energy left the core, and it cannot assign the stress reduction to radiation. Also, the signed W2 mean is 3–4% of the starting contrast, but the RMS instantaneous contrast in W2 is about 11%, and the signed mean over 8-unit windows starting at t = 4–8 ranges from −0.027 to +0.058 (squeezed) and −0.046 to +0.066 (stretched).] Both routes (radiation and averaging of the remaining swing) are what GR expects of a bound body, but this run cannot separate "the stress averages out over undamped cycles" from "the stress radiates away".
- **What stays is the relaxed knot's own ~~lattice~~ excess.** The relaxed control has (Q − E)_r6 = 0.0616E, ~~and almost all of it is the lattice term~~ [Correction after the Codex review: it has two parts, −F = 0.0576E (the discrete momentum-balance residual) and B − K = 0.0039E (a surface term, which a finite aperture can have even in the continuum)]: its ⟨−F + B − K⟩_r6 equals ⟨Q − E⟩_r6 to 1e-6E because Ḋ = 0. The stressed knots' remnant ⟨−F + B − K⟩_r6 in W2 differs from the control's by +0.0001E (squeezed) and +0.0017E (stretched). 83 found this lattice term falls roughly like h²; Stage A does not test that.
- **Validity is clean.** The absorber passes (outgoing pulse below 5% of its energy inside r = 7.5 by t = 5.4, reflected 0.3% of it). The control knot re-optimised on the 12.0 box is stationary (|Ḋ_r6| and |Δ(Q − E)_r6| below 2e-6E, 100 times inside the bound; this fixes 83's R1 failure). The window identity (P4) closes to 1.5e-6E. Returning energy (P5) is under its bound for both runs, narrowly for the squeezed knot (0.0017E against 0.0020E).

## Scores (registered, Revision 1, Stage A; not re-scored)

| | Quantity | Prediction | Squeezed (c) | Stretched (d) | |
|---|---|---|---|---|---|
| A1 | pulse inside r < 7.5: by t = 6; reflected over 6–16 | < 0.05 E_inc; ≤ 0.01 E_inc | 0.0042 E_inc at t = 6 (below 0.05 from t = 5.4); reflected 0.0030 E_inc | (same run) | pass |
| P1 | control, T = 4: \|Ḋ_r6\|, \|Δ(Q − E)_r6\| | ≤ 2e-4E | 1.7e-6E, 1.9e-6E | (same run) | pass |
| **P2** | **C_W2 at r < 6** | **\|·\| ≤ 0.20** | **+0.038** | **−0.031** | **pass** |
| P2b | C_W2 at r < 4 | \|·\| ≤ 0.20 | +0.031 | −0.030 | pass |
| P4 | ⟨Q − E⟩ − [ΔD/τ + ⟨B − K⟩ − ⟨F⟩], W1 and W2, r < 4 and r < 6 | ≤ 2e-4E | ≤ 9.0e-7E | ≤ 1.5e-6E | pass |
| P5 | returning energy (positive increments of E_{r<7.5} after its first minimum) | ≤ 0.02\|C₀\|E | 0.00174E vs 0.00198E (first minimum t = 8.9) | 0.00057E vs 0.00182E (first minimum t = 2.4) | pass (c narrowly) |

C₀ (the t = 0 contrast at r < 6) is +0.0988E (squeezed) and −0.0909E (stretched). The control's time mean over T = 4 is the reference.

## Readings (not scored)

| | Squeezed (c) | Stretched (d) |
|---|---|---|
| C_W1 at r < 6 (r < 4) | −0.014 (−0.015) | +0.074 (+0.063) |
| C_W2 at r < 6 (r < 4) | +0.038 (+0.031) | −0.031 (−0.030) |
| W1 → W2 trend (floor 0.02) | larger in size (0.014 → 0.038) | smaller (0.074 → 0.031) |
| Breathing amplitude of (Q − E)_r6, W1 → W2 | 0.148E → 0.028E | 0.146E → 0.025E |
| ⟨Q − E⟩_r6, W2 (control 0.0616E) | 0.0650E | 0.0585E |
| ⟨F⟩_r6, W2 | −0.0579E | −0.0569E |
| ⟨B − K⟩_r6, W2 | 0.0035E | 0.0060E |
| ΔD/τ, r < 6, W2 | +0.0036E | −0.0045E |
| Remnant ⟨−F + B − K⟩_r6 minus control, W2 | +0.0001E | +0.0017E |
| Maxima of D_r6 (prominence ≥ 1e-3E, separation ≥ 3) | t = 2.2, 12.0 | t = 7.3 |
| Phase-matched cycles | one (2.2–12.0): C = −0.087 | none |

- **No trend between windows.** Both windows are already small, and the change goes opposite ways for the two states, so the windows do not show a steady improvement. That fits a knot that relaxes in its first swing: once the large first swing is inside W1, W1 averages close to the control too.
- **Period.** The squeezed knot's D_r6 maxima are 9.8 apart, longer than 82's estimate of about 8. Only one phase-matched cycle fits (squeezed), and none for the stretched knot, so the plan's fallback to fixed windows was needed, as Revision 1 expected.
- **Time series.** (Q − E)_r6/E for the squeezed knot: 0.160 (t = 0), 0.012 (t = 4), 0.081 (t = 9), 0.054 (t = 13.5), 0.059 (t = 16). Stretched: −0.030, 0.116 (t = 4), 0.044 (t = 9), 0.069 (t = 13.5), 0.064 (t = 16). Both are damped oscillations around the control's 0.0616.
- **Returning energy.** For the squeezed knot E_{r<7.5} falls by 0.0055E to t = 9, then 0.0017E comes back inward by t = 15. The pulse test reflects only 0.3% of its energy, so most of this is probably slow, long-wavelength radiation (the Skyrme field has massless pions) that the absorber takes up poorly, or knot tail moving back. It is under the P5 bound, but it is the closest margin in Stage A. For the stretched knot the count starts at a flat minimum at t = 2.4 and includes the tail drawn inward as the knot contracts (t = 5–9), so it is a conservative upper bound.

## Checks

- C1 Σ(q − H − T_ii) = 0 on every snapshot and aperture: ≤ 3.1e-17E.
- C2 E_box + damping work = E(0): 3.8e-9E (squeezed), 7.6e-8E (stretched), 2.4e-6 E_inc for the pulse (8.7e-10 absolute). Bound 1e-6E. [Correction after the Codex review: relative to the pulse's own energy, the pulse misses the 1e-6 tolerance (2.35e-6 E_inc). I read it in absolute units, which was the wrong scale. Both stressed runs pass. A1's margin is large, so the decision is unaffected; a half-step pulse rerun would settle it.]
- C3 Ṗ ε-check: **not done**. `src/exgc84.py` does not take the second-ε snapshot (an omission, see Deviations). 83 measured it at 4e-12 with the same code.
- C4 equal energies of the stressed states: 3.9e-9 (bound 1e-8).
- C5 separate recomputation (`src/exgc84_recompute.py`, own loops, Simpson quadrature instead of the trapezoid): all pass/fail outcomes agree. The contrasts agree to 1e-5 (quadrature) and the P4 residuals fall to ≤ 2.4e-9E (so the summary's 1e-6E residuals are trapezoid error). Shared dependency: the per-snapshot sums written by `exgc83.snapshot`.

## Deviations

- **Budget overrun: 15.70 core-h against a cap of 12.** Setup 0.20, pulse 4.40, control 1.37, squeezed 4.86, stretched 4.87. The setup benchmark (one acceleration, 1.52 s, measured alone) projected 10.61. Run in parallel, each job used about 1.6–1.8 times the benchmarked CPU per step, probably memory-bandwidth contention among four jobs on the 121³ grid. The driver checked only the projection and had no in-run stop, so the overrun was not caught while running. I should have benchmarked under the same parallel load or added a stop. Lesson for any later stage: benchmark with all jobs running, and put a CPU guard in the driver.
- C3 not computed (above).
- The knot re-optimisation on the 12.0 box converged in 521 iterations (gradient 2.7e-8) and lowered E by only 1.8e-11; padding alone was already nearly relaxed on this box. P1 passing while 83's R1 failed is then mainly the larger box, not the extra optimisation.

## Codex review (2026-12-03)

`review/EX-GC84A_codex_review.md` (revision 092060e) accepts the registered Stage A result at h = 0.2 and reproduces P2/P2b, A1, P4 and P5 from the saved sums. Corrections applied above: both a smaller swing and averaging matter (RMS contrast ~11%, window-shift range given); the 83% energy export is a t = 16 figure and does not attribute the stress reduction; the relaxed offset is −F plus a surface term; the pulse misses C2 in relative units; C3 omitted. Its recommendations: a matched Stage B at h = 0.15; repair C2/C3, benchmark under parallel load with a CPU stop; and, for the mechanism, move the absorber outward to check that the relaxation does not depend on the boundary. PI closed 82–84 on 2026-12-03 and chose to go to EX-GC85 (deriving the source counting rule) instead of Stage B.

## Limits

One spacing (h = 0.2), T = 16 (one to two breathing periods), one matter model (Skyrme B = 1), spherical stress only, flat evolution, one momentum/traction choice for F. Radiation damping is strong here, so the test shows the excess decays and the core returns to the relaxed knot's stress; it does not test averaging over many undamped cycles. The relaxed knot's absolute excess Q − E = 0.0616E at r < 6 is the lattice term F (83), not addressed by Stage A. Stage B (h = 0.15) would show whether the remnant and the contrasts hold on a finer grid; at the measured parallel cost it would be about 35 core-h, not the 24 in the plan.

## Files

`src/exgc84.py`, `src/run_exgc84.py`, `src/exgc84_summary.py`, `src/exgc84_recompute.py`; records `results/EX-GC84/setup.json`, `knot_h0.2_L12.json`, `states_h0.2_L12.json`, `pulse.json`, `run_r_T4.json`, `run_c_T16.json`, `run_d_T16.json`, `summary.json`, `recompute.json`, `logs/`. The re-optimised knot `local_raw/EX-GC84/knot_h0.2_L12.npy` (56.7 MB) stays on the PI's PC, SHA-256 dd0f23dd6d50043e0c2c49a7a2ab0b6364d4edebc243f35d0a85b01c63b5499a.
