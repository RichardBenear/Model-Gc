# EX-GC82 — does internal stress gravitate, and does binding cancel it? (plan)

2026-12-02 | EXPLORATORY | Claude | Written at the PI's request (2026-12-02 13:47 UTC: "plan the next test (two state, same total energy, different internal stress)"), following the Codex EX-GC81 review's item 2. PI go-ahead 2026-12-02 13:53 UTC ("go ahead with the test"). Requested cap: 3 core-h (cloud). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

75–81 calibrated how a bound knot gravitates at λ = 4 and closed that question for the co-moving force ratio. The mechanism question is different: **what in the substrate makes energy and stress gravitate, and in what proportion?** In GR the active (lapse) mass of a body is ∫(T⁰⁰ + Tⁱⁱ). Stress gravitates, but for a bound body in equilibrium ∫Tⁱⁱ = 0 (von Laue), so its active mass equals its energy. Light, whose stress is not cancelled, gravitates twice. A rule that sourced gravity by energy alone ("dust") would get bound bodies right and light wrong. A rule that counted stress but whose dynamics did not cancel it would get bound bodies wrong.

This study prepares two knots with the same total energy and opposite internal stress, releases them, and follows their gravitational source. It separates three things that earlier studies did not: what the source rule supplies, what propagation does, and what the matter dynamics decide on their own.

## What is supplied and what is derived (stated before any run)

Codex's condition was to say where the solver gets its source, so that agreement is not just a test of the code.

**Supplied by hand (assumptions of the model):**
- S1. *Universal counting.* Every matter update counts the same local ticks (rate N, 37B) and every spatial hop pays the same slowness (1/N per unit length, 49). This is the equivalence principle in counting form, and it fixes the effective metric ds² = −N²dt² + N⁻²dx².
- S2. *Variational source.* The lapse is sourced by q = ∂H/∂N, the response of the matter's own weighted update rate to the local tick rate (51's common action).

**Derived from S1 and S2 (not put in separately):**
- D1. Each term's N weight follows from how many time and space steps it contains. Per cell, √−g = N⁻², each time-derivative pair brings N⁻², and each space-derivative pair brings N², so quadratic kinetic N⁻⁴, quartic kinetic N⁻², quadratic gradient 1, quartic gradient N² (75's table, now read as a consequence of S1, not as GR input).
- D2. The source is q = 4k₂ + 2k₄ + 0·e₂ + 2e₄, which is T⁰⁰ + Tⁱⁱ term by term (75). **Stress enters the source with weight 1 because of S1 and S2; it is not supplied as a separate stress rule.**
- D3. *The cancellation is not in the source rule at all.* From local momentum conservation alone (no field), the dilation charge D = ∫x·P obeys dD/dt = ∫Tⁱⁱ, so Q(t) = E + dD/dt. For a bound body D stays bounded, so ⟨Q⟩ → E. For outgoing radiation D grows by E_rad per unit time, so radiation counts twice. Whether bound stress averages out is decided by the matter dynamics, which the source rule does not know about.

So a t = 0 test of D2 only checks implementation and propagation (as Codex warned), and the study labels it that way. The mechanism content is D3: the same counting that makes stress gravitate makes it cancel for a bound body and double for radiation. The test of D3 is dynamical and is not built into the solver.

## States (frozen rule)

- **Base knot.** 80's stage-2 rest knot at h = 0.15 (E₂ = 0.58701, E₄ = 0.62987, E = 1.21688; Q/E = 1.0352), and at h = 0.2 for the lattice trend. Matter box half-width 14.0 (rebuilt on the larger box from the 7.2 knot by zero-padding with φ = vacuum; C1 checks E to 1e-6).
- **Scaled states.** φ_s(x) = φ₀(x/s), interpolated (tricubic) and projected back to unit length. Continuum scaling gives E(s) = sE₂ + E₄/s, so s and its partner s′ ≈ 1/s have equal energy and opposite stress S = E₄/s − sE₂.
  - Compressed: s_c = 0.90 (more quartic energy, positive stress, Q > E).
  - Dilated: s_d chosen by bisection so that the lattice E(s_d) = E(s_c) to 1e-6 (the continuum-scaling estimate with the lattice energies gives s_d ≈ 1.19, because the lattice knot is not at Derrick balance).
  - Relaxed: s = 1, as the reference.
- All three start at rest (φ̇ = 0, so P = 0 and D(0) = 0).

## Measurement

- **Source (primary, weak-field limit).** Q(t) = Σ q over the box, from the kernel's ∂H/∂N at N = 1, β = 0 (flat evolution; in the weak field the lapse is linear in Q). Split into Q_in (r < 4) and Q_out (r ≥ 4), and the same for the energy E_in and E_out.
- **Dilation charge.** D(t) = Σ x·P, and dD/dt by centred differences. The identity residual is ρ(t) = Q − E − dD/dt (zero in the continuum; on the lattice it is the O(h²) excess, 0.035E for the relaxed knot at h = 0.15).
- **Exterior field (check of propagation).** At t = 0 and t = 6, a static lapse solve (51's operator, field box 16.2, G = 0.0025 so that the weak-field limit holds within 81's slope) and Q_ext from a fit of r(1 − N)·4π/κ over r = 5–10.
- **Run.** RK4 with the 75 stencil, T = 12, readouts every 0.05. With the wall at 14 and unit wave speed, the outgoing radiation does not return to r < 4 before t ≈ 24.

## Predictions (written before any run)

| | Quantity | Prediction | Basis | What it tests |
|---|---|---|---|---|
| P1 | Q(0) for each state | 2E₄ of that state to 1e-6 | D2 | implementation |
| P2 | Q_ext / Q at t = 0 and t = 6 | 1.000 ± 0.01 | 1/r far field, weak field | propagation |
| P3 | ΔQ(0) = Q_c − Q_d at equal E | 2(E₄c − E₄d) ± 1e-3 relative; nonzero (≈ +0.28E by continuum scaling) | D2 | **stress gravitates** (dust predicts 0) |
| P4 | identity residual ρ(t) over 0–12 | within ±0.01E of ρ(0) for each state | D3 + lattice momentum conservation | lattice keeps the virial identity |
| P5 | radiation weight Q_out / E_out, t = 6–12 (where E_out > 0.01E) | 2.0 ± 0.2 | D3, outgoing massless waves | **light-like matter counts twice** |
| P6 | ⟨ΔQ_in⟩ over t = 4–12 between the two stressed states | below 0.2 × |ΔQ(0)| | D3, bounded D for the bound part | **binding cancels stress** |
| P7 | ⟨Q_in⟩/⟨E_in⟩ over t = 4–12, each stressed state, minus the relaxed knot's Q/E | within ±0.02 | D3 | bound remnant gravitates like a relaxed knot |

Rival readings, stated in advance:
- *Energy-only source (dust):* P3 gives 0, P5 gives 1.
- *Stress counted but not cancelled:* ⟨ΔQ_in⟩ stays near ΔQ(0), so P6 fails.
- *Lattice spoils the identity:* P4 fails, and P6 and P7 cannot be read.

**Decision rule.** If P3, P5 and P6 pass (with P1, P2 and P4 as checks), the record states: in this model, stress gravitates through the same tick-and-hop counting that gives the metric, binding removes it on average, and radiation keeps it, as GR requires. The source rule (S1, S2) is supplied, and the cancellation is the matter's own dynamics. If P6 fails while P4 passes, the averaging window is too short for the breathing period; that is recorded and is not refitted. If P4 fails, the lattice does not conserve the dilation identity, which would be a finding about the substrate.

## Readings (no gate)

- Breathing period and decay of each stressed state; the radiated fraction E_out/E.
- ρ(t) against the state's scale: does the lattice excess grow as 1/s² (finer features relative to h)?
- h = 0.2 against h = 0.15 for P4 to P7.

## Checks

- C1. Padding the 7.2 knot to 14.0 reproduces E₂, E₄ and Q to 1e-6.
- C2. Energy conservation of the flat RK4 evolution over T = 12: |ΔE|/E ≤ 1e-6.
- C3. Momentum: |Σ P| ≤ 1e-8 throughout (symmetric states).
- C4. dD/dt by finite difference agrees with a direct Σ Tⁱⁱ from the kernel to 1e-4 E (continuum identity, lattice form).
- C5. Separate recomputation of P3 to P7 from the saved time series by an independent script.

## Budget

Flat evolution, 3 states × 2 spacings (h = 0.15 grid 187³; h = 0.2 grid 141³), plus 4 static field solves per state. Expected about 1.5 core-h in the cloud (a timing pilot of 0.2 time units runs first and stops the study if the projection exceeds 3 core-h). Requested cap: 3 core-h.

## Limits

One topological sector (B = 1), one kind of matter (Skyrme, reference model), spherical stress only (scaling), weak-field limit for the source (the field strength enters only in the P2 check). The study tests the counting mechanism for active mass. It does not derive S1 or S2, and it does not address the shift sector.

## Pre-run implementation notes (written after the go-ahead, before any run)

- **Matter box 14.4, not 14.0.** 2L/h must be an even integer at both spacings so that a site sits at the origin and the 7.2 knot (97 or 73 sites) embeds by whole cells. 14.4 gives 193³ (h = 0.15) and 145³ (h = 0.2); the field box 16.2 then aligns too. The larger box only delays the wall reflection.
- **Time step** dt = 0.05 h (75's), RK4 with 75's matter kernel at N = 1, β = 0.
- **Plan error found before running: C4 contradicts the plan's own text.** C4 asks dD/dt to match ΣTⁱⁱ to 1e-4 E, but the plan also says (correctly) that their difference ρ is the lattice excess, 0.035E for the relaxed knot at h = 0.15. C4 is therefore not a check; its quantity is P4's ρ. It is reported as ρ(0) per state and is not scored.
- **Scaling** by tricubic interpolation (scipy map_coordinates, order 3, vacuum outside), then unit-length projection and the fixed vacuum face. s_d by bisection on the lattice E (H at v = 0).
- **Readouts** every 0.05: totals of H, q, k2, k4, e2, e4, inside and outside r = 4; D = Σ x·P; ΣP. dD/dt by centred differences of D.
- **Scoring at two spacings.** The plan does not say which spacing is scored. Rule fixed now: each of P1–P7 is scored at h = 0.15 and h = 0.2 separately and passes only if it passes at both; both values are reported.
- **P7's reference** is the relaxed knot's total Q/E at t = 0 at the same h.
- **Pilot stop (2026-12-02).** The pilot of 0.2 time units at h = 0.15 did not finish in 15 minutes. Per-call timing: one acceleration takes 8.2 s at h = 0.15 on the 14.4 box (3.8 s at h = 0.2; 0.9 s at h = 0.2 on a 9.6 box). Projected: about 15 core-h per h = 0.15 run, and about 60 for the plan, against the 3 core-h cap. The plan's budget estimate was about 10 times too low. By the plan's stop rule nothing was evolved; the PI is asked how to proceed. Used so far: about 0.35 core-h (state building and timing).
- **PI choice after the pilot stop (2026-12-02 15:07 UTC, "Trim: h 0.2 dynamics, cap 5").** Deviation from the plan, recorded before the runs: the three states are evolved only at h = 0.2, on a 9.6 matter box (97³; with unit wave speed, radiation leaving the knot reflects off the wall and is back inside r = 4 only after t ≈ 13, beyond T = 12). The states are rebuilt on that box by the same rule. P1–P3 are scored at h = 0.2 (9.6 box, t = 0 of the runs) and at h = 0.15 (14.4 box, t = 0 statics only). P4–P7 are scored at h = 0.2 only; the h trend of P4–P7 is not measured. Cap raised to 5 core-h by the PI.
