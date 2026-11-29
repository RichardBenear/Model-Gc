# EX-GC70 — a reciprocal shift rule: both sources from one energy

2026-11-29 | EXPLORATORY | Claude | **Plan only; not run.** Written at the PI's request (2026-11-29 03:07 UTC, "go ahead with the writing the next plan"), after the PI chose "Both, 69 first" (2026-11-28 23:47 UTC). The run waits for the PI's go-ahead. Requested cap: 2 core-h (expected about 0.6). Our construction; not LaViolette's Model G and not Chain Theory.

## Why

69 traced the remaining λ offset (4.26 against GR's 4) to a mismatch between two source rules. The lapse source q = ∂H_m/∂N counts hopping twice through its coincidence weights, while the momentum source the shift sees (PN2: N_xN_{x+a} P) was put in by hand. The two are not derived from one energy, so nothing forces them to agree.

The mechanism question is whether one rule, written once as an energy term, gives both the field a body generates and the force it feels. In GR this reciprocity (action equals reaction, a conserved total energy) is automatic. On our lattice it has to be built, and this study builds it and tests it. If it works, λ stops being a calibration: the shift coupling comes out of the same counting that makes the lapse source. If it fails, we learn which part of the lattice rule breaks reciprocity.

## The rules (frozen)

All other settings are as in 66–69: n = 49, m = 0.6, σ = 5, separation 14, T = 8, dt = 0.1, nominal preparation, 67's `setup` and the F₁ estimator (linear coefficient of a quadratic fit to the pair-minus-single y-momentum, full window). Code: `src/exgc70.py`.

- **RL (reciprocal link rule).** One energy term H_β = −Σ_links N̄ β·P with N̄ = √(N_xN_{x+a}). The shift sees the source N̄ P, and the matter feels the coupling −N̄ β·P: the same term, so source and force are reciprocal by construction. The total N exponent is 2, as in PN2 (which made R depth-flat in 66).
- **RLq.** RL plus the lapse back-reaction of the same term: ∂H_β/∂N is added to the lapse source q. This is what a single energy implies; RL without it is reciprocal in β but not in N.
- **Comparisons, unchanged from earlier studies.** P (source P, coupling P: reciprocal, exponent 0), PN2 (source N_xN_{x+a} P, coupling P: not reciprocal), RPN2 (W on both: reciprocal, exponent 4).
- **Shift-field energy for weighted equations.** Eb_w = −(Σ gB² + Σ_links N̄_xN̄_y (ΔB)²)/(2λκ), with N̄ the link average, so that Em + Ei + Eb_w is conserved when N is frozen.

An exact energy identity with evolving N is not available, because the lapse equation is not variational. The energy test therefore freezes N in a non-uniform well (the pair's initial well), where weights matter, and the Ṅ-work from ∂H_β/∂N is reported as a reading.

## Parts

- **70A, energy in a frozen non-uniform well.** One packet at V = 0.2, κ₀/2, T = 8, in the pair's frozen initial well, for P, PN2, RL and RPN2 (RLq equals RL when N is frozen). Report max|ΔE|/|Ei0| over the run.
- **70B, pairs at V = 0.2.**
  - RLq at κ₀/2, κ₀ and 2κ₀ (λ = 4).
  - RLq at λ = 4.26, κ₀/2 (gives the slope and λ*).
  - RLq rest (V = 0), κ₀/2.
  - RL (no lapse back-reaction) at κ₀/2 and 2κ₀.
  - Rests at κ₀ and 2κ₀ come from 64's P rests, as in 66; C3 checks this reuse at κ₀/2.
- **Static predictor.** 69's 4/η_q (`statics_eta`) for RL's source, computed in the run before any pair run and logged with its timestamp.

## Predictions (written before any run)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | 70A energy drift, P and RL: max\|ΔE\|/\|Ei0\| | < 1e-4 | both reciprocal: one energy term |
| P2 | 70A drift, PN2 over RL | > 10× | PN2's source and coupling differ, so no conserved energy |
| P3 | RLq depth slope of R, κ₀/2 → 2κ₀ | \|slope\| < 0.002 per κ₀ | in 66 the slope was linear in the total N exponent (P 0: −0.0089; PN2 2: ~0; RPN2 4: +0.012); RL's exponent is 2 |
| P4 | RLq pair λ*(κ₀/2) = 4 + (R(4) − 1)/\|slope\| | 4/η_q(RL) ± 0.06 | 69's frozen static predictor, which met its reading to 0.02 for PN2 |

Readings (no gate):
- **Does reciprocity bring λ* to 4?** λ*(RLq) within 4.00 ± 0.06 means the offset was the non-reciprocal source; near 4.26 means reciprocity does not touch it.
- **The lapse back-reaction.** |R(RLq) − R(RL)| at κ₀/2 and 2κ₀: the size of the ∂H_β/∂N term in the force.
- **RPN2 in 70A.** Reciprocal with exponent 4: it should also conserve energy (to 1e-4); its 66 overshoot is then a weighting, not a reciprocity, effect.

## Checks

- **C1.** RL's coupling is Hermitian and ⟨H_β⟩ = −Σ B·s, both to 1e-12.
- **C2.** ∂H_β/∂N matches a finite difference at 5 random sites to 1e-6 (relative).
- **C3.** RLq rest at κ₀/2: F₁ equals 64's P_shal_0 to 1e-3 (justifies reusing P rests at other depths).

C1 and C2 run first (seconds); a failure stops the study.

## Recompute

F₁ by an explicit design matrix for every R, slope and λ*. Energy drifts by a second path: Eb_w from the stored B and gB through a direct link loop, not the vectorised sum. Shared: builders, evolve, coupling.

## Budget

- 7 pair jobs × about 240 s = 1700 s.
- 4 energy runs (one packet) × about 100 s = 400 s; checks and statics under 60 s.

Total about 2150 s (0.6 core-h). Cap 2 core-h.
