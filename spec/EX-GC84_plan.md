# EX-GC84 — does a bound knot's stress average out over several breathing cycles? (plan)

2026-12-02 | EXPLORATORY | Claude | Written at the PI's request (2026-12-02 19:35 UTC, "yes" to planning the multi-cycle binding test), following the Codex EX-GC83 review's next step. PI go-ahead for Stage A 2026-12-02 19:46 UTC ("Go ahead with stage A"; up to 8 cores and under 13 GB on the PI's PC).

> **Revised before any run (2026-12-02, after `review/EX-GC84_plan_codex_review.md`).** The sections from "Design" to "Budget" below the line marked *Original (superseded)* are kept for the record; **Revision 1** at the end replaces them. The original budget was wrong by about a factor of two (see Revision 1). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

82 and 83 established the bookkeeping: for any region, Q − E = Ḋ + (B − K) − F. Here Q is the lapse source, E the energy, D = Σ x·P, B − K the effective surface term and F the lattice residual (83's mismatch between the canonical momentum derivative and the stress divergence, which decreased on refinement). What is still untested is the physics: **a squeezed or stretched knot starts with a large stress excess Q − E (±0.1–0.2E); does that excess average out over the breathing cycles, leaving only what a relaxed knot has?** In GR's terms: does a bound body's active mass return to its energy (von Laue), with the matter's own dynamics doing the cancelling? 82 saw one cycle with a signed mean that could still be oscillation. 83 covered only a quarter cycle.

---

*Original (superseded by Revision 1):*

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

---

## Revision 1 (supersedes Design, Predictions, Checks and Budget above; written before any run)

### What the review changed

1. **The energy-flux check was not well defined.** "v·t" contracts a four-component field velocity with a momentum-flux traction; they are not compatible. Revision 1 uses no local energy current. It uses **aperture energy budgets** (sums of the stencil's site energy H over a region), which need no allocation of energy to faces, and a separate **absorber test** with an outgoing pulse.
2. **A stationary control cannot test the absorber**: it sends almost nothing outward. The absorber is now tested with an outgoing pulse, and every stressed run records returning energy with positive increments counted separately, so cancellation cannot hide it.
3. **Two maximum-to-maximum cycles need three maxima**, and a T = 16 run is likely to give one. The primary endpoint is now two **fixed time windows**, W1 = [0, 8] and W2 = [8, 16]. Phase-matched cycles are reported but not scored.
4. **P2 is the physical gate; P3 becomes a reading.** The contrast is defined exactly: the time average over the window of (Q − E)_r6 for the state minus the relaxed control's time average for the same aperture and spacing, divided by the absolute t = 0 value of that same contrast.
5. **The budget was wrong.** With dt = 0.05h and four accelerations per RK4 step, 1.7 s and 4.0 s per acceleration give about 3.0 and 9.5 core-h per T = 16 run, not 1.9 and 5.7. The full two-spacing study is about 33 core-h. Revision 1 splits it into stages and costs only Stage A (h = 0.2) here.
6. **Codex's check of 82's data** (for the GC84 contrast, r < 4, against the relaxed control): signed mean / initial contrast −0.028 (compressed) and −0.073 (stretched) over 0–8, and −0.150 and −0.199 over 2–10. This supports a 20% band and shows that the choice of window matters. It is disclosed as seen; it is not a cycle-2 prediction for r < 6 on the new box.

### Stage A (this request): h = 0.2 only

**A0. Setup.** Control knot re-optimised on the 12.0 box (80's criterion, gradient ≤ 3e-8). Stressed states as before (s_c = 0.90, s_d by bisection to equal energy, 1e-8). Timing benchmark on the 12.0 box: one acceleration and one decomposition. If the projected Stage A total exceeds the cap, stop and ask.

**A1. Absorber test (numerical control; gates A3).** A weak outgoing spherical pulse on the vacuum: φ = (cos θ, sin θ · x̂), θ = a·exp(−(r − 3)²/0.5) with a = 0.01, released with the outgoing velocity θ̇ = −∂_r θ (linear regime), absorber as in the original design (γ = 2((r − 9)/3)², r > 9), T = 16. Readouts every 0.1: E_{r<7.5}, E_{r<9}, E_box.
- Incident energy E_inc = E_{r<7.5}(0) (the pulse starts inside 7.5); floor: E_inc ≥ 1e-6 in lattice units, else the amplitude is doubled once.
- Outgoing check: E_{r<7.5} falls below 0.05 E_inc by t = 6.
- **Reflection gate:** the sum of positive increments of E_{r<7.5}(t) over t = 6–16 ≤ 0.01 E_inc.

**A2. Control.** The relaxed control, T = 4, every 0.1. Stationarity: |Ḋ_r6| and |Δ(Q − E)_r6| each ≤ 2e-4E.

**A3. Stressed runs** (only if A1 and A2 pass). Compressed and stretched, T = 16, 83's full decomposition for r < 4, r < 6, r < 7.5 and r < 9 every 0.1. For each run, the **returning-energy record**: the sum of positive increments of E_{r<7.5}(t) after its first minimum, reported with its time profile.

### Predictions, Stage A (frozen)

| | Quantity | Prediction | Role |
|---|---|---|---|
| P1 | control stationarity (A2) | \|Ḋ_r6\|, \|Δ(Q − E)_r6\| ≤ 2e-4E | validity |
| A1 | pulse: outgoing by t = 6; reflected ≤ 0.01 E_inc | as stated | validity |
| **P2** | **contrast C_W2 = [⟨(Q − E)_r6⟩_W2(state) − ⟨(Q − E)_r6⟩(control)] / \|same contrast at t = 0\|**, each stressed state | **\|C_W2\| ≤ 0.20** | **physical gate: the excess mean core stress approaches the relaxed knot's** |
| P2b | same at r < 4 | \|·\| ≤ 0.20 | robustness to aperture |
| P4 | numerical control: ⟨Q − E⟩ − [ΔD/τ + ⟨B − K⟩ − ⟨F⟩] per window and aperture | ≤ 2e-4E | a failure invalidates the run |
| P5 | returning energy in each stressed run (sum of positive increments of E_{r<7.5} after its first minimum) | ≤ 0.02 \|C_0\| E (see note) | contamination small enough for P2 |

P5 note: the returning energy must be below 0.02 \|C_0\|E, where C_0 is the t = 0 contrast in units of E. That keeps any returned energy, even at the radiation weight 2, under a fifth of P2's band.

**Readings (not scored):**
- C_W1 against C_W2 (formerly P3; trend only, with an absolute floor of 0.02: differences below it are reported as "no trend").
- Breathing amplitude per window (formerly P4).
- Phase-matched cycles, with boundaries at maxima of D_r6 (prominence ≥ 1e-3E, separation ≥ 3), when three maxima fall in T = 16, with ΔD/τ measured at each radius.
- The remnant ⟨−F + B − K⟩_r6 against the control's (formerly P5, coarse grid only here).

**Decision rule, Stage A.** If A1, P1, P4 and P5 hold (validity), then:
- If P2 holds for both states: the record says that in this model the mean core stress excess of the prepared knots approaches the relaxed knot's within 20% in the second window, at h = 0.2.
- If P2 fails: the record says it does not within T = 16 for these states and windows. That is evidence about these runs, not by itself a conflict with GR or a continuum statement (Codex).

Absolute active mass equal to energy, a continuum scaling law and a microscopic derivation of the source remain separate claims.

### Stage B (not requested now)

h = 0.15 with the same design. Projected about 24 core-h: 2 × 9.5 core-h stressed, 2.4 for the control, and diagnostics. It gets its own costing and go-ahead after Stage A, and only if Stage A is valid.

### Checks

- C1. Σ(q − H − T_ii) = 0 to 1e-12E.
- C2. Energy: E_{r<9}(t) + E_{r≥9}(t) + damping work = E(0) to 1e-6E. The damping work ∫Σγ|v|² is accumulated each step; the absorber lives entirely in r ≥ 9 (any site density touching r ≥ 9 is assigned there).
- C3. Ṗ ε-check at two snapshots per run, 1e-6E.
- C4. Equal energies of the stressed states to 1e-8.
- C5. Separate recomputation of the P- and A-quantities from saved sums.

### Budget, Stage A (costed from the plan's own timings; benchmark first)

dt = 0.01 (0.05h), four accelerations per step at about 1.7 s each on 121³:
- stressed runs: 1600 steps × 4 × 1.7 s ≈ 3.0 core-h each, 6.0 for two;
- control (T = 4): 0.75;
- pulse (T = 16): 3.0;
- decomposition every 0.1 (about 7 s each, 160 per stressed run): +0.6;
- knot optimisation: about 0.3.

**Total about 10.7 core-h. Requested cap: 12 core-h**, on the PI's PC (each stressed run is about 3 h of wall time, over the cloud's 2-hour background limit). With 4 workers, the wall time is about 3.5 h. The benchmark in A0 replaces these projections; if it projects more than 12, the study stops and asks.

### Pre-run implementation notes (Stage A, before any run)

- **Order of jobs.** A1 (pulse), A2 (control) and A3 (stressed) run at the same time, to save about 3 hours of wall time on the PI's PC. The gate is unchanged: A3 is interpreted only if A1 and A2 pass. If they fail, the A3 compute (about 6 core-h) is recorded as spent and not scored.
- **Damping work (C2).** The site kinetic density k₂ + k₄ is quadratic in that site's velocity, so the damping −γv removes energy at the rate 2Σγ(k₂ + k₄). It is integrated each step by the trapezoid rule.
- **Pulse.** θ = 0.01·exp(−(r − 3)²/0.5) with θ_t = −θ_r − θ/r (outgoing for rθ). Its energy is about 3.7e-4 (above the 1e-6 floor).
- **Knot optimisation** on the 12.0 box: L-BFGS from the padded 80 knot, up to 3000 iterations, gtol 3e-8. Its cost is part of the setup and counted in the cap.
- **Cores.** Four jobs at one core each. The C++ force kernel is single-threaded, so more cores would not help without a threaded kernel. Not changed here: threading would need re-validating the kernel.
- Code smoke-tested in the cloud on a small box (8.4, 3 iterations, T = 0.2); no physics read.
