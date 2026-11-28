# EX-GC66 — is λ = 4 exact at linear order, and does the two-site coincidence rate fix the nonlinear boost error?

2026-11-28 | EXPLORATORY | Claude | Plan only; not run. PI asked for it ("yes, go ahead", 20:35 UTC, to "Shall I write the 66 plan?"). PI go-ahead 2026-11-28 20:39 UTC ("go ahead"). Requested cap: 2 core-h (expected about 0.9). Our construction; not LaViolette's Model G and not Chain Theory.

## Why: the two targets EX-GC65 left

EX-GC65 found that the momentum rule's co-moving pair ratio R(P) is linear in well depth κ: 1.0031, 0.9986 and 0.9897 at κ₀/2, κ₀ and 2κ₀ (n = 49), with nearly the same slope in n = 65. In GR, R = 1 at every depth. This splits the λ question in two.

1. **Linear order.** As κ → 0, R(P) → 1.0076 at λ = 4. Using 52/53's slope dR/dλ = −0.0294 (measured in another box and fit window), that points to λ* ≈ 4.26 at linear order, not 3.91. Measuring the λ-slope in this setup settles whether λ = 4 is GR's linear value in our lattice or not.
2. **Nonlinear order.** The κ-linear drift in R is a κ² term in the force that is not boost-invariant. Here a counting mechanism can be tested. In 37B, a two-site coincidence occurs at coordinate rate N_x N_y. That is the rule that gives light bending its factor 2. If the shift is sourced by directed two-site coincidences counted at the same coordinate rate, the momentum source carries the weight N_x N_{x+a}. The question is whether that weight, which is not tuned, removes the depth drift.

What "tally" means here, stated honestly. The directed two-site coincidence amplitude on link (x, x + a) is ψ_x†ψ_{x+a}. Its directed (odd) part is the link momentum P = Im ψ_x†ψ_{x+a}, the phase advance across the link. This is the operator that 55/56 found the shift couples to: −β·P is a real directed amplitude transfer. Counting it at the coincidence rate gives N_x N_{x+a} P. This is an operator weight derived from the counting rule, not a stochastic simulation of discrete events. A token-level tally is left for later if this works.

## Rules (all with 53E's field law; λ = 4 unless stated)

- **P**: source P, coupling −β·P (53).
- **PN2** (two-site coincidence rate): source W P with W = N_x N_{x+a}; coupling −β·P.
- **PNm2** (per local tick at both endpoints, the contrast case): source P / W; coupling −β·P.
- **RPN2** (reciprocal two-site rate): source W P; coupling −Σ W β P (Hermitian; one interaction).

The source is evaluated at every RK4 stage (55's evolve). Packets, box and fit are as in 64/65: n = 49, separation 14, σ = 5, T = 8, dt = 0.1, V = 0.2, full fit window (t ≥ 2 reported). R uses each depth's P rest control, which is shared because all sources vanish at V = 0 (checked in C1).

## Parts

- **66A (linear order).**
  - P at κ₀/4 (V = 0 and 0.2): is R(P) still on the line at small κ?
  - P with λ = 4.5 at κ₀/2 and 2κ₀ (V = 0.2): the λ-slope in this setup, and whether it depends on κ.
  - λ*(κ → 0) = 4 + (R₀ − 1)/|dR/dλ|, where R₀ is the κ → 0 intercept.
- **66B (nonlinear order).**
  - PN2 at κ₀/2, κ₀, 2κ₀; PNm2 at κ₀/2, 2κ₀; RPN2 at κ₀/2, 2κ₀ (V = 0.2).
  - Static in-place strengths at t = 0 for every rule and depth: s = 4 Σ (source)_x / Σ P_x. For RPN2, the coupling weight is included the same way.
- **Recompute.** F₁ by an explicit design matrix (full window and t ≥ 2); the λ* and depth-slope fits redone from the saved histories. Shared: packet builders, evolve, field law.

## Predictions (written before any run)

From 64/65 the linear rule ΔR = R(rule) − R(P) = −0.02943 (λ_eff − 4) held to about 0.001 at every setting. λ_eff = s for a source weight. For RPN2 it is 4 (s/4)², with the weight at both ends.

| | Prediction | Basis |
|---|---|---|
| P1 | R(P, κ₀/4) on the 65 line, 1.0054 ± 0.001 | linear in κ (65) |
| P2 | dR/dλ = −0.0294 ± 0.003, the same at κ₀/2 and 2κ₀ to 0.002 | 52/53 slope; leading-order shift effect is κ-independent in the ratio |
| P3 | PN2, PNm2, RPN2: ΔR = −0.02943 (λ_eff − 4) ± 0.0015 at each depth, with λ_eff from the t = 0 strengths | 64/65 transfer rule |
| P4 | PN2 depth slope dR/dκ smaller in magnitude than P's (−0.0089 per κ₀) | W < 1 in wells lowers the deep-well source; P's deep-well R is low, so a lower source raises it |

Readings registered now:
- **λ at linear order.** If λ*(κ → 0) is within 4.00 ± 0.05, λ = 4 is exactly GR's linear value here and 3.91 was the nonlinear error. If it is near 4.26, the lattice's linear shift coupling is about 6% weak, independently of depth.
- **Mechanism.** If PN2 (the 37B coincidence weight, nothing tuned) makes R depth-independent within ±0.002 across κ₀/2 to 2κ₀, then the same counting rule that fixes light's factor 2 also fixes the shift's nonlinear sector. That would be the first time one counting rule did both. If it overshoots or undershoots, the exponent k at which the slope vanishes is reported (interpolating P, PN2 and PNm2, i.e. k = 0, 2, −2), and compared with 2.

## Checks

- **C1.** At V = 0, PN2's F₁ equals P's to 10⁻³ at κ₀ (one run).
- **C2.** At N ≡ 1, PN2 = PNm2 = RPN2 = P exactly (operator level).
- **C3.** RPN2's interaction is Hermitian to 10⁻¹⁴ and ⟨H_β⟩ = −Σ β W P (55's C3 form).

## Budget

The P-type sources are cheap (55: P pair + single about 200–240 s per V at n = 49, T = 8).
- 66A: 4 runs.
- 66B: 7 runs.
- C1: 1 run.

That is 12 runs, about 2900 s, plus statics: about 0.9 core-h. Cap 2 core-h.

## After this

If PN2 removes the depth drift, the next step is a token-level tally of directed coincidences that reproduces W P from discrete events, followed by the spin term. If it does not, the nonlinear sector needs its own derivation before counting can be credited with it.
