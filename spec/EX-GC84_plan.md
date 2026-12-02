# EX-GC84 — does a bound knot's stress average out over several breathing cycles? (plan)

2026-12-02 | EXPLORATORY | Claude | Written at the PI's request (2026-12-02 19:35 UTC, "yes" to planning the multi-cycle binding test), following the Codex EX-GC83 review's next step. **Not run; needs the PI's go-ahead.** Requested cap: 18 core-h, best run on the PI's PC (cloud background jobs stop at 2 h). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

82 and 83 established the bookkeeping: for any region, Q − E = Ḋ + (B − K) − F. Here Q is the lapse source, E the energy, D = Σ x·P, B − K the effective surface term and F the lattice residual (83's mismatch between the canonical momentum derivative and the stress divergence, which decreased on refinement). What is still untested is the physics: **a squeezed or stretched knot starts with a large stress excess Q − E (±0.1–0.2E); does that excess average out over the breathing cycles, leaving only what a relaxed knot has?** In GR's terms: does a bound body's active mass return to its energy (von Laue), with the matter's own dynamics doing the cancelling? 82 saw one cycle with a signed mean that could still be oscillation. 83 covered only a quarter cycle.

## Design (frozen)

**Box and absorbing layer.** Matter box half-width 12.0 (2L/h even at h = 0.2 and 0.15). To keep radiation from returning to the core without paying for a much larger box, an absorbing layer acts on r > 9: the acceleration gets an extra −γ(r)·v with γ = 2·((r − 9)/3)², projected to the tangent space. The layer is outside both core apertures (r < 4, r < 6), so their balances are untouched. The whole box is not used for scoring. **Reflection check (registered):** the inward energy flux through r = 7.5 (from 83's face tractions: −Σ faces v·t, signed inward) integrated over the run stays below 1e-4E for the relaxed control, and its time profile is reported for every run.

**Relaxed control, prepared on the run box.** 80's stage-2 knot, padded to 12.0, then the 26A2 optimizer continued on the 12.0 box (80's projected-gradient criterion, ≤ 3e-8). It is then verified stationary before any stressed run (P1).

**Stressed states.** As in 82, but scaled from the new control: compressed s_c = 0.90, stretched s_d by bisection to equal lattice energy (to 1e-8).

**Spacings and length.** h = 0.2 and 0.15; T = 16 (82's breathing period is about 8, so two cycles). The relaxed control runs T = 4 (enough for stationarity and the reference values).

**Cycles (defined blind to Q).** Cycle boundaries are the times of successive local maxima of D_r6(t), the dilation moment of the r < 6 core, found on the 0.1 snapshots and refined by a parabola. A window from one maximum to the next has the smallest possible ΔD term. If fewer than two complete cycles fit in T = 16 for a state, the fixed windows [0, 8] and [8, 16] are scored instead, and that fallback is reported.

**Readouts.** 83's full decomposition (Q, E, D, Ḋ, S, K, B, F; apertures r < 4 and r < 6; and r < 7.5 for the flux check) every 0.1, with actual time stamps. Per cycle and aperture:
- the raw mean of Q − E (no corrections);
- ΔD/τ;
- the mean of B − K;
- the mean of F;
- the breathing amplitude, max − min of (Q − E) within the cycle.

## Predictions (written before any run)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | relaxed control over T = 4, both h: \|Ḋ_r6\| and \|Δ(Q − E)_r6\| | each ≤ 2e-4E | stationarity of a box-relaxed knot (fixes 83's R1 failure) |
| P2 | **raw cycle-mean (Q − E)_r6, stressed minus relaxed control, cycle 2**, each stressed state, both h | \|·\| ≤ 0.2 × \|its t = 0 value\| | **binding averages the stress out** (82's one-cycle mean was −0.08 of the start; 82's half-window values were −0.26 and +0.10) |
| P3 | same quantity, cycle 2 vs cycle 1 | \|cycle 2\| < \|cycle 1\| | the averaging improves with time, not just luck of one window |
| P4 | breathing amplitude of (Q − E)_r6, cycle 2 vs cycle 1 | decreases | radiation damping of the breathing mode |
| P5 | cycle-2 remnant: mean(−F + B − K)_r6 minus the relaxed control's, each stressed state | within ±0.01E at h = 0.2; smaller in magnitude at h = 0.15 | what is left is the relaxed knot's lattice excess, which falls on refinement |
| P6 | numerical control: raw mean(Q − E) − [ΔD/τ + mean(B − K) − mean(F)] per cycle and aperture | ≤ 2e-4E | 83's identity, by quadrature |
| P7 | reflection check: inward energy through r = 7.5, relaxed control | ≤ 1e-4E | absorbing layer works |

**Rival readings, stated in advance:**
- *Stress does not average out:* the cycle-2 raw mean stays near its starting value or does not shrink from cycle 1 (P2 or P3 fails). Then bound stress keeps gravitating in this model, against GR.
- *Oscillation, not cancellation:* P2 passes in one cycle but P3 fails, or the sign flips with a large magnitude. That reading needs more cycles.
- *Lattice remnant does not converge:* P5's remnant does not shrink at h = 0.15. Then the lattice adds a shape-dependent active-mass term that survives refinement.

**Decision rule.** If P1, P2, P3 and P5 pass (P6 and P7 as controls), the record says: in this model a bound body's stress excess averages out over its own breathing cycles, so its active mass returns to that of the relaxed body. The remaining difference from E is a lattice term that decreases on refinement. This is GR's von Laue behaviour arising from the matter dynamics, with the source rule (universal tick and hop counting, q = ∂H/∂N) supplied. If P2 or P3 fails, that is recorded as the finding. If P1 or P7 fails, the run is not interpretable and the fault is fixed before anything else.

## Checks

- C1. Σ(q − H − T_ii) = 0 to 1e-12E (83's identity).
- C2. Energy inside r < 9 plus the integrated outward flux through r = 9 is conserved to 1e-6E (the layer removes energy only outside).
- C3. Ṗ ε-check (ε = 1e-4 vs 2e-4) at two snapshots per run, 1e-6E.
- C4. Equal energies of the stressed states to 1e-8.
- C5. Separate recomputation of P1–P7 from the saved snapshot sums.

## Budget

From 83's timings scaled by site count (121³ at h = 0.2, 161³ at h = 0.15): acceleration about 1.7 s and 4.0 s; the decomposition every 0.1 adds about 15%.

- h = 0.2: about 1.9 core-h per T = 16 run.
- h = 0.15: about 5.7 core-h per T = 16 run.
- Stressed runs: 2 states × (1.9 + 5.7) ≈ 15 core-h.
- Controls (T = 4, both h) ≈ 1.9 core-h.
- Knot re-optimization ≈ 0.5 core-h.
- Total about 17 core-h.

On the PI's PC with 4 workers this is about 6 hours of wall time (overnight); the longest job is about 5.7 h. In the cloud each job would exceed the 2-hour background limit, so it would need restartable chunks (not planned). A timing pilot (0.1 time units per spacing) runs first; if its projection exceeds 18 core-h, the study stops and asks. Requested cap: 18 core-h.

## Limits

Two cycles only, one matter model (Skyrme B = 1), spherical stress only, flat evolution (no gravitational feedback), and one choice of momentum and traction for F. The absorbing layer is a numerical device outside the measured regions. This tests whether the dynamics remove the stress excess. It does not derive the source rule. Radiation's own weight is a separate test (a clean outgoing pulse), not part of this study.
