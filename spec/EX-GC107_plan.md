# EX-GC107 plan — is the varying-metric improvement a vacuum-energy leak?

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request: "go ahead" at 21:29 UTC, on Claude's proposal to test Codex's varying-metric pilot (`results/EX-GC106/varying_metric_pilot_note.md`, `review/EX-GC106_codex_review.md`). **Not run; awaiting PI go-ahead to run. Cap requested 0.5 core-h.** Our construction; not LaViolette's Model G and not Chain Theory.

## Why

Codex's pilot lets the metric vary smoothly inside each Whitney cell instead of sampling it at the cube centre. In the 4D Euclidean sea at m = 0.5 this raises the [111] speed from 0.742 to 0.854. But the rise comes from both stiffnesses collapsing:
- off the axis, the time secant falls from 0.180 to 0.042 and the space secant from 0.099 to 0.031;
- on the axis, the stiffness falls from 0.32 to 0.10 for + and from 0.105 to 0.011 for ×.

Almost all of the change is in the contact term.

**Hypothesis.** The sea has a large uniform tensor response: Π(0) = −0.76 on [111], and −1.46 and −0.40 on the axis. This is its cutoff-scale vacuum energy, which for traceless tensors acts like a graviton mass. Smoothing multiplies the first-order metric vertex by a cell form factor of the kind 1 − αq², but does not change the second-order zero-transfer term. Part of the uniform response therefore reappears as an O(q²) term.
- In lattice units this leak, about a²Λ_vac, is the same size as the induced stiffness. So the O(q²) coefficients, and the speed ratio built from them, depend on how the metric is placed in the cell.
- If this is right, the induced tensor sector can only be read once the vacuum energy is cancelled at the regulator level. That is Sakharov's standard requirement, and GC37A found that a Pauli–Villars continuum gives c_g = 1.

**Test.** Cancel the uniform TT response in the matter itself, with Pauli–Villars-type flavour sums. Then ask whether the two placements agree.

## Method

- **Sea and placements.** The GC106 engine, unchanged: Euclidean 4D DK sea, rule W, normalised spatial TT tensors. The two placements are:
  - **centre**: GC106's centre sampling;
  - **smooth**: the pilot's `cell_builder(…, vary=True)`, with the metric's Fourier factor integrated exactly against Whitney basis products by 6-point Gauss rules.
- **Flavours.** Masses m₀ = 0.5 (physical) and regulators 1.0, 1.5, 2.0 and 2.5. Each flavour's response is computed separately.
- **Combinations.** W_c = W(m₀) + c₁W(M₁) + c₂W(M₂). c₁ and c₂ are solved from the two uniform TT invariants of the 4D hypercubic Hessian on traceless spatial tensors, (a − b) and c. This makes Π_c(0) = 0 for every spatial TT tensor at once. The invariants are computed with GC104's invariant shortcut at q = 0. Two regulator sets:
  - **R1** = {1.0, 2.0};
  - **R2** = {1.5, 2.5}.
- **Observables (pilot protocol).**
  - Secants [Π(q) − Π(0)]/q² at matched |q| = 0.02: time along (0, 0, 0, q), space along q n̂.
  - Channels [111] ×, [110] + and ×, [100] + and × (on the axis, space equals time by symmetry).
  - Internal grid 12⁴. [111] × is repeated at 16⁴ for R1.
  - Speed proxy c = √(spatial secant / temporal secant).
  - Combinations are formed linearly from the per-flavour secants.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) The single-flavour m₀ = 0.5 rows reproduce the pilot's archived [111] × values at 12⁴ (centre and smooth) to ≤ 1e-9 relative. (b) The combinations' uniform response vanishes for every channel, ≤ 1e-10 (absolute). (c) The 12⁴ → 16⁴ change in the R1 [111] × speed proxy is ≤ 1e-3 relative. | the machinery |
| P1 | **Main test: the vacuum-energy leak explains the placement dependence.** For both R1 and R2, the smooth and centre speed proxies agree within 2% along [111] and [110], both polarisations. A single flavour differs by 15%. | if it passes, the pilot's improvement was a leak, and the cancelled sea's O(q²) tensor response does not depend on placement |
| P2 | **Healthy combination.** For R1 and R2 under both placements, every temporal and spatial secant is positive. | without this, P3 is not read |
| P3 | **Isotropy after cancellation.** The centre-placement speed proxies along [111] and [110] are 1.00 ± 0.05 for both regulator sets. | GC37A's Pauli–Villars hint: is the anisotropy a vacuum-energy artefact? |

Priors:
- P1: moderate prior to pass, since it is the hypothesis.
- P2 and P3: none. The combination's stiffnesses are differences of flavour stiffnesses and may be small.

**Reported, not scored:**
- the R1/R2 spread;
- the axial stiffnesses under both placements;
- the contact/pair split;
- the single-flavour secants for every mass.

## Frozen interpretation

- **P1 passes.** The pilot's 0.74 → 0.85 is a vacuum-energy leak, not a better light cone. The Y1-style reconstruction should be judged only on a vacuum-cancelled sea, and the regulator-level cancellation becomes part of the model.
  - **P2 and P3 also pass.** The anisotropy was a vacuum-energy artefact. A cancelled counted vacuum gives an isotropic tensor sector at O(q²) in the tested directions. Next: the one-G ratio and the gauge identity in the cancelled sea.
  - **P3 fails.** The anisotropy is real physics of the cubic counted vacuum. Next: the gauge (Ward) identity, or a more symmetric complex.
- **P1 fails** (the placements still differ by more than 2% after cancellation). The placement dependence is not only a leak, so Codex's smooth-metric direction carries independent information. Next: the Y1-style reconstruction on the cancelled sea.
- **P2 fails.** The cancellation leaves a wrong-sign tensor term at these regulator masses. P3 is not read, and the regulator choice is reported.
- **S1 fails.** Fix before reading.

## Budget

- Development: one channel job (uniform + time + space, both placements, one mass) takes about 17 s at 12⁴.
- 25 channel jobs at 12⁴, 15 invariant jobs, and 3 channel jobs plus 9 invariant jobs at 16⁴ come to about 0.2 core-h.
- **Cap 0.5 core-h**, with an in-run stop at 0.45.

## Limits

- Euclidean only. There is no lapse, shift or gauge identity.
- One physical mass (0.5) and one external momentum (0.02). Codex showed q = 0.02 and 0.04 agree to 1e-4.
- Pauli–Villars weights c₁ and c₂ may be negative (ghost regulators). This is a diagnostic of the vacuum-energy role, not yet a physical substrate.
- Only the TT uniform response is cancelled, not the lapse or trace sectors.

## Implementation notes (before production, 2026-12-04)

- **Code:** `src/exgc107.py`. It reuses `src/exgc106.py` (`respE`, `Bgen`) and the pilot's `cell_builder` (`src/exgc106_varying_metric_pilot.py`) unchanged.
- **Development check:** the m₀ = 0.5, [111] × job reproduces the pilot's archived rows to about 1e-12:
  - centre: time 0.1802260, space 0.0993253, ratio 0.742371;
  - smooth: 0.0419915, 0.0306504, 0.854353.
- **Feasibility (development):** the uniform TT invariants vary slowly with mass. (a − b) runs from −1.458 to −1.158 and c from −0.404 to −0.288 between m = 0.5 and 2.5, so the solved weights will be of order one with strong cancellation. No secant of any regulator mass was looked at.
