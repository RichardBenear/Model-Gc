# EX-GC83 — does the lattice close the dilation balance? (plan)

2026-12-02 | EXPLORATORY | Claude | Written at the PI's request (2026-12-02 17:42 UTC: "plan that test for GC83 but don't run it yet"), following item 1 of the Codex EX-GC82 review. PI go-ahead 2026-12-02 17:57 UTC ("go ahead", after Revision 1). Cap: 3 core-h (cloud).

> **Revised before any run (2026-12-02, after `review/EX-GC83_plan_codex_review.md`; PI: "I agree with its suggestions/findings").** The sections "Decomposition", "Predictions", "Checks" and the decision rule below the line marked *Original (superseded)* are kept for the record. **Revision 1** at the end of this file replaces them. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

82's mechanism reading rests on the continuum identity Q = E + dD/dt (D = Σ x·P): stress sources gravity, and for a bound body D stays bounded, so stress averages out. On the lattice that identity drifted by 0.03E (82 P4 failed), and the review pointed out that the core aperture also needs a surface term. Before paying for many breathing cycles, this study finds out where the drift lives. There are three candidates, and they mean different things for the mechanism:

- **F, lattice momentum non-conservation.** The lattice has only discrete translations, so the canonical momentum P need not obey a local continuity law. If F is large and does not shrink with h, the substrate itself does not carry momentum the way the dilation argument needs. That would be a finding about the substrate.
- **ρ_src, source stress ≠ dynamical stress.** The lapse source counts stress as q − H (from ∂H/∂N). The matter's own momentum flux is the stencil's stress tensor T_ij. On the lattice these are two different discretisations of the same continuum quantity. If they differ by a state-dependent O(h²) amount, then what gravitates is not exactly what the dynamics virialise. The bound-body cancellation then holds only up to a lattice active-mass excess that depends on the body's shape.
- **B, surface flux.** For the core (r < R) the identity carries −∮ x_i T_ji n_j. This is bookkeeping, not physics, but 82 did not record it.

---

*Original (superseded by Revision 1):*

## Decomposition (frozen)

For any aperture V (whole box; r < 4; r < 6), with all quantities from the 75 stencil at N = 1, β = 0:

  Q_V − E_V = Ḋ_V − B_V − F_V + ρ_src,V

where
- **Ḋ_V = Σ_V x·Ṗ**, with Ṗ computed exactly at an instant by the chain rule, Ṗ = [P(p + εv, v + εa) − P(p − εv, v − εa)]/(2ε) with a = the stencil acceleration, ε = 1e-4 (projected states). There is no time differencing.
- **T_ij(x)**: the stencil's own per-site momentum flux, the eight-orientation continuum-form stress of `exgc26b2.fields` (its S_ij) at the same site, flat metric.
- **f_c(x) = Ṗ_c + Σ_j [T_jc(x + e_j) − T_jc(x − e_j)]/(2h)**, the lattice force density: zero if the stencil's momentum obeys local continuity with flux T. **F_V = Σ_V x·f.**
- **S_V = Σ_V T_ii**, and **B_V = −Σ_V x·(∇·T) − S_V**, the discrete surface term (summation by parts). For the whole box B ≈ 0 when the tail at the wall is negligible; this is recorded, not assumed.
- **ρ_src,V = Σ_V (q − H − T_ii)**, the difference between the source's stress and the dynamics' stress.

Every term is measured; none is defined as a remainder. **Closure check:** Q_V − E_V − (Ḋ_V − B_V − F_V + ρ_src,V) = 0 to rounding (1e-10 E). This is an algebraic identity of the definitions and catches coding errors only.

## Runs

- **States:** 82's rule (s_c = 0.90, s_d by bisection to equal lattice E, relaxed s = 1) from 80's stage-2 knots, on a 9.6 matter box, at h = 0.2 (97³; 82's states reused, SHA-checked) and **h = 0.15 (129³; new)**.
- **Evolution:** flat RK4, dt = 0.05h, T = 2 (the first quarter of the breathing cycle, where Q moves most: 82 had Q/E moving by 0.09–0.13 by t = 2). Full decomposition every 0.1 time units (21 snapshots per run); 82's quantities (H, q, D, ΣP, inner/outer splits) every 0.05.
- **Integrated balance:** D_V(2) − D_V(0) against ∫₀² (S_V + B_V + F_V) dt by the trapezoid rule on the 0.1 snapshots. This is the time-integrated check Codex asked for.
- 6 runs (3 states × 2 spacings).

## Predictions (written before any run)

My prior is that the stencil keeps momentum to O(h²) and that the 82 drift is mostly ρ_src. The predictions say so, with bands wide enough to be honest about not having computed any of these terms yet.

| | Quantity | Prediction | What it tests |
|---|---|---|---|
| P1 | exact Ḋ_box vs centred difference of 0.05-sampled D | agree to 2e-4 E | numerics of Ḋ (82 used differences) |
| P2 | max over t ≤ 2 of \|F_box\|, each state | ≤ 0.005E at h = 0.2 | lattice momentum continuity |
| P3 | max\|F_box\|(h 0.15) / max\|F_box\|(h 0.2), each stressed state | ≤ 0.75 (h² gives 0.56) | F is a discretisation error |
| P4 | ρ_src,box(t) − ρ_src,box(0) vs 82's ρ(t) − ρ(0) at h = 0.2 | equal to ±0.005E over t ≤ 2 | 82's drift is source-vs-dynamics stress |
| P5 | ρ_src,box(0): compressed minus stretched | ratio h 0.15 / h 0.2 ≤ 0.75 | the shape-dependent active-mass excess is O(h²) |
| P6 | core balances (r < 4, r < 6): max\|F_V\| | ≤ 0.005E, and \|B_V\| recorded | the core identity closes once the surface term is included |
| P7 | integrated balance, whole box and both cores | \|D_V(2) − D_V(0) − ∫(S + B + F)\| ≤ 1e-3 E | time-integrated consistency |

**Rival readings, stated in advance:**
- *Momentum balance fails on the lattice* (P2 or P3 fails): F carries the drift. The dilation argument for bound-body cancellation is then not available on this substrate without a different momentum definition. A long binding test would not be worth running until that is fixed.
- *Stress counted twice differently* (P2, P3 pass; P4 and P5 pass): the dynamics virialise the stencil stress T_ii, while gravity counts q − H. Their difference is a state-dependent lattice excess that shrinks as h². Bound bodies then gravitate as their energy plus that excess, and the multi-cycle test should read Q against E + ρ_src.
- *Neither* (P2, P3 pass but P4 fails): the drift is in time-sampling or the reference, and 82's P4 was a readout problem.

**Decision rule.** If P2, P3 and P4 pass, the record says: on this lattice the knot's momentum obeys local continuity to O(h²), and 82's identity drift is the gap between the stress the lapse source counts and the stress the dynamics carry. Then the next study is the multi-cycle binding test with that gap measured alongside. If P2 or P3 fails, the record says the lattice does not close the momentum balance for these states, and the next step is a momentum definition that does (for example the discrete-translation Noether charge of the stencil), not a longer run.

## Checks

- C1. The closure identity above to 1e-10 E at every snapshot.
- C2. Energy drift over T = 2: ≤ 1e-9 relative.
- C3. Total momentum: max Euclidean norm |ΣP| ≤ 1e-7 (82's 1e-8 bound failed at 2.6e-8 from interpolation asymmetry; the bound is loosened here before the run, not after).
- C4. ε-independence of Ṗ: ε = 1e-4 against 2e-4 at one snapshot per run, agreement 1e-6 E.
- C5. Separate recomputation of P2–P7 from saved per-snapshot sums by an independent script.
- C6. At t = 0, Ṗ from the chain rule equals ∂P/∂v·a (v = 0) to 1e-8 E.

## Budget

Measured on the cloud in 82: one acceleration 0.9 s at h = 0.2 on the 9.6 box; about 2.2 s expected at h = 0.15 (129³, scaled by site count). T = 2 needs 200 steps (h = 0.2) and 267 steps (h = 0.15), four accelerations each: about 0.2 and 0.65 core-h per state. The decomposition adds about 21 × (2 accelerations + 2 density calls + one NumPy stress pass) per run, under 0.1 core-h. Total about 2.6 core-h. A timing pilot (0.1 time units at h = 0.15) runs first; if its projection exceeds 3 core-h, the study stops and the PI is asked, as in 82.

## Limits

T = 2 only (about a quarter cycle), so this studies the balance, not the cancellation. Spherical stress only, B = 1, Skyrme reference matter, flat evolution (no gravitational feedback). The choice of T_ij as "the stencil's own flux" is one discretisation: a different flux definition changes F and ρ_src separately but not their sum. If P2 fails, that freedom is the first thing to check.

---

## Revision 1 (supersedes the decomposition, predictions, checks and decision rule above; written before any run)

### What the review changed

1. **ρ_src is identically zero.** With flat fields and the same one-sided differences and orientation weights, the trace of `exgc26b2.fields`' S_ij is 3k₂ + k₄ − e₂ + e₄ = q − H **at every site** (Codex: algebra plus 200 random local checks to 5e-16). My central hypothesis (the drift is source stress versus dynamical stress) is therefore impossible with this tensor. ρ_src becomes an implementation check (C1 below).
2. **Consequence, worked out here.** For the whole box, Q − E = S_box exactly, so 82's identity residual is ρ = S − Ḋ = −(B + F): it can only be the surface term or the lattice force. In particular, the static relaxed knot (Ṗ = 0, Ḋ = 0) has S_box = Q − E = 0.058E at h = 0.2 (82's r state) and 0.035E at h = 0.15 (80's Q/E). Its lattice force moment must then be F = −S − B ≈ −S. **So F is not small: for a static lattice knot it is the whole lattice active-mass excess of 75.** The lattice's discrete translations leave a residual force density f = ∇·T (a Peierls-type term) that balances the knot's nonzero stress trace. P2 of the original plan (|F| ≤ 0.005E) would have failed from numbers already in the record.
3. **How much of 82's drift falls in t ≤ 2** (computed from 82's saved series before revising, as the review asked): compressed 0.024E of its 0.028E maximum, stretched 0.026E of 0.033E, relaxed 0.0001E of 0.009E. The window covers most of the stressed-state drift; the relaxed knot's later drift (after t ≈ 3) is outside it. ρ/E moves from 0.079 to 0.056 (compressed) and from 0.041 to 0.067 (stretched) by t = 2, toward the relaxed 0.058: the residual follows the knot's size, as a lattice term would.

So the question becomes: **is 82's identity drift the change in the lattice force moment as the knot changes shape, and does that lattice force shrink with h?**

### Quantities (frozen)

Per site, flat metric, 75 stencil: H, q, P (canonical), and T_jc from `exgc26b2.fields`.
- **Ṗ** exactly at an instant by the centred directional difference along the flow, ε = 1e-4 (C3 checks 2e-4).
- **Face tractions** t_jc(x + ½e_j) = ½[T_jc(x) + T_jc(x + e_j)]. The centred divergence (∇·T)_c(x) = Σ_j [t_jc(x + ½e_j) − t_jc(x − ½e_j)]/h equals the centred site difference of T.
- **Lattice force density** f = Ṗ + ∇·T.
- **Apertures**: whole box; r < 4; r < 6 (sites with |x| < R).
- **Dilation moments**: Ḋ_V = Σ_V x·Ṗ h³; S_V = Σ_V T_ii h³; F_V = Σ_V x·f h³.
- **Surface term from faces (measured directly).** Summation by parts on the face lattice gives, exactly,
  Σ_V x_c (∇·T)_c h³ = Σ_{faces crossing ∂V} σ x_c(inside site) t_jc h² − Σ_{faces inside V} t_jj h³,
  with σ = +1 for a face on the outward side of the inside site and −1 on the inward side. So B_face,V = Σ_{∂V} σ x_c t_jc h² is the surface flux, and K_V = Σ_{faces inside V} t_jj h³ − S_V is the face-versus-site trace correction. The code evaluates B_face and K directly, and also the volume form −Σ_V x·∇·T h³; C2 checks that they agree. Then the balance reads **Ḋ_V = S_V + K_V − B_face,V + F_V**, every term measured.
- **Spatial residual norm**: ‖f‖_V / (‖Ṗ‖_V + ‖∇·T‖_V), volume-weighted L2, because opposite local errors can cancel in the signed moment F_V.
- **Enclosed energy fraction** E_V/E at t = 0 for each state and radius, so that "core" has a number.
- **Time stamps**: snapshots at the step nearest to each multiple of 0.1, with the actual t recorded; integrals by the trapezoid rule on actual t.

### Runs

Unchanged: 82's three states at h = 0.2 (reused, SHA-checked) and h = 0.15 (new, same rule) on the 9.6 box, flat RK4, dt = 0.05h, T = 2, 6 runs, timing pilot first. **Before the runs**, a snapshot-only stage on the t = 0 states (no evolution): the C1–C4 checks and a sign check of the surface formula on a test tensor field with known divergence.

### Predictions (frozen)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| R1 | F_box of the relaxed knot at t = 0, both h | −S_box (= −(Q − E)) to 0.002E, i.e. about −0.058E (h 0.2) and −0.035E (h 0.15) | worked out above; B_face ≈ 0 at the wall |
| R2 | 82's identity drift is the lattice force: [ΔD − ∫(S + K − B_face)dt] over 0–2 (predictive balance, F excluded), whole box, each state, h = 0.2 | equals ∫F dt to 0.002E, and is the size of 82's drift (0.02–0.03E for the stressed states, below 0.002E for the relaxed one) | ρ = −(B + F) |
| R3 | change of F_box over 0–2, stressed states: \|F(2) − F(0)\| at h = 0.15 vs h = 0.2 | decreases (ratio < 1), scored only if the h = 0.2 value exceeds the floor 1e-3E | F is a discretisation effect; two spacings show a decrease, not an order |
| R4 | the relaxed knot's static F_box ratio, h 0.15 / h 0.2 | 0.60 ± 0.10 | 0.035/0.058 from the record; labelled a check of R1, not new evidence |
| R5 | core balance r < 4 and r < 6: predictive residual ΔD_V − ∫(S_V + K_V − B_face,V)dt minus ∫F_V dt | zero to 1e-3E (consistency once the face flux is included) | identity with measured terms |
| R6 | spatial residual norm ‖f‖/(‖Ṗ‖ + ‖∇·T‖) for the relaxed knot, h 0.15 vs h 0.2 | decreases | f is a lattice error |

R5 is a consistency check of differentiation, faces and quadrature, as the review said of the old P7; it is kept for that purpose and is not mechanism evidence.

### Decision rule

- If R1, R2 and R3 pass: the record says 82's identity drift is the change, as the knot changes shape, of a lattice force that balances the knot's stress trace and shrinks with h. The bound-body cancellation in the continuum is then not tested by 82's drift; the lattice adds a shape-dependent active-mass excess (Q − E = −F − B for a static body) that falls with h. The multi-cycle binding test should then compare Q with E − F, or run at two spacings.
- If R2 fails: the drift is not the lattice force; the surface term, the time sampling or the momentum definition is next.
- If R3 fails (F does not decrease): the canonical momentum with this flux does not converge to local conservation; a different momentum definition (for example the stencil's discrete-translation charge) is needed before any longer run.

### Checks (frozen)

- C1. Σ_V(q − H − T_ii) = 0 to 1e-12 E (former ρ_src), every snapshot and aperture.
- C2. Surface and volume forms: Σ_V x·∇·T h³ = B_face − Σ_{faces inside} t_jj h³ to 1e-12 E; sign test on a test tensor field T_jc = a_c x_j + b with known divergence.
- C3. ε check of Ṗ: ε = 1e-4 vs 2e-4 at one snapshot per run, Ḋ agreement 1e-6E.
- C4. At t = 0 (v = 0), Ṗ = ∂P/∂v·a to 1e-8E.
- C5. Energy drift ≤ 1e-9 relative; total momentum Euclidean |ΣP| ≤ 1e-7 (loosened before the run, see 82's C3).
- C6. Separate recomputation of R1–R6 from saved per-snapshot sums.

### Budget

Unchanged: about 2.6 core-h for the runs, a few minutes for the snapshot stage, cap 3 core-h, timing pilot stop rule.

### Pre-run notes (after the snapshot stage at h = 0.2, before any evolution)

- Sign test (C2) on the asymmetric test tensor T_jc = a_c x_j² + b_jc x_c: divergence exact to 1e-13, summation by parts to 4e-16 relative, all three apertures. (A first, reflection-symmetric test tensor gave zeros on every side and was replaced before use.)
- Timing: acceleration 0.90 s (h 0.2), 2.09 s (h 0.15); stress pass 3.1 s (h 0.2). Projection about 2.9 core-h with the decomposition every 0.1, so the extra 0.05-spaced readouts of the original plan are dropped (the snapshots carry Q, E and D). The h = 0.15 snapshot stage is folded into the t = 0 snapshot of the runs.
- Seen at t = 0, h = 0.2 (before any evolution): F_box = −0.0960 (compressed), −0.0495 (stretched), −0.0702 (relaxed), equal to 82's ρ(0)·E (0.096, 0.049, 0.070) with B_box below 1e-5; the relaxed knot's Ḋ_box is 0.006 at t = 0 (its tail relaxes after padding from 7.2 to 9.6), so R1 as written (F = −S to 0.002E) is expected to miss by about 0.005E. R1 is not changed.
- **Cap raised to 3.6 core-h by the PI (2026-12-02 18:31 UTC)** after the h = 0.15 runs proved slower than projected (about 3,200 s each instead of 2,600 s); the h = 0.2 runs were held until then.
