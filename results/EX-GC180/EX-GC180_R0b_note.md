# EX-GC180 R0b: the uniform sector (scale and lapse) from real-time adiabatic response (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

Date 2026-12-24. Go-ahead: "go ahead with the cheap next step (uniform sector)" (Richard, 14:26 UTC). The LOG row
with frozen forecasts was committed before the run (378c3e72). CVM, our construction. Code `src/exgc180_r0b.py`,
`src/exgc180_r0b_recompute.py`; records `EX-GC180_R0b.json`, `EX-GC180_R0b_recompute.json`. Cost 0.13 + 0.03 cloud
core-h, against our own stop of 0.2.

## Conclusion first

If the lapse is the tick rate of the whole counted Hamiltonian (H = N h(a), the GC37B counting), then the space-only
counted sea's slow response gives **the GR minisuperspace, in real time, with no continuation**:

  L = −(3/8πG) a ȧ²/N − N (ρ_vac a³ + matter energy),

- **There is no lapse kinetic term.** It is exactly zero, because Ṅ multiplies h itself and creates no pairs.
- **The scale kinetic term is negative** and grows like a, both as GR requires.
- **The vacuum energy behaves like a cosmological constant** (∝ a³).

Varying N gives the Friedmann constraint H² = (8πG/3)(ρ + ρ_vac) with the right sign. Varying a gives the second
equation. All four frozen forecasts pass. F4 passes in a weaker form than it was written, as explained below.

| frozen forecast | result (L 64, μ 0.05, a 0.8–1.25) | verdict |
|---|---|---|
| F1: Ṅ creates no pairs (no lapse kinetic term) | largest pair element 5e-15 (round-off) | PASS |
| F2: M_PV(a)/(a·M_cont) in [1.00, 1.20] | 1.062, 1.054, 1.050, 1.049, 1.053 (L 48: 1.072–1.093) | PASS |
| F3: E0_PV(a)/a³ constant to 5 % | 3.573–3.650 × 10⁻⁵ per site, spread 2.2 % | PASS |
| F4: Friedmann sign; G from M within 15 % of the tensor G | sign right; G_M/G_Sakharov = 0.94–0.95 | PASS (weaker, see below) |

## What it adds to R0 and GC179

- R0 had the scale inertia at a = 1 only. R0b shows it scales as a, which is what makes the kinetic term
  −(3/8πG) a³ (ȧ/a)². It also shows the lapse enters only as a multiplier, so its equation is a constraint (Friedmann),
  not a dynamical equation.
- GC179 got the same homogeneous structure from the Euclidean 4D kernel (time counted like space) and **assumed** the
  real-time continuation. R0b derives it in real time from a Hamiltonian sea. The two agree.
- The vacuum energy is positive, ρ_vac = 3.60 × 10⁻⁵ per site at a = 1. That is 1.041 times the continuum PV value
  −STr m⁴ ln m²/(8π²) = 3.456 × 10⁻⁵. Its size is of order μ⁴, so it is the usual cosmological-constant problem. With
  number = volume (GC121, GC179) it becomes an integration constant.

## Checks

- **Separate recompute.** (1) Lattice M(a) by finite differences of the hole-space projector (a gauge-free eigenvector
  route that is not perturbative), L 24, a 0.8 and 1.25, m 0.1 and 0.4: agrees to ≤ 3e-10. (2) Continuum vacuum energy
  from the exact antiderivative in 60-digit arithmetic, PV-weighted: cutoff-independent (Λ 100 against 10⁴: 7e-6) and
  equal to the closed form to 7e-10. The shared dependency is the GC102 Hamiltonian and the design A weights.
- A first try at the continuum vacuum energy used double-precision quadrature, which fails because the PV sum cancels
  Λ⁴ terms. It is replaced, and only the corrected route is recorded.

## Deviations and limits

- **F4 is weaker than written.** The tensor G of this space-only sea was not measured. T1's tensor stiffness was the 4D
  Euclidean sea, which matches the continuum Sakharov value to 0.6–3.4 %. F4 was checked against the continuum Sakharov
  G for the same fields (2 Dirac fields per site), so it largely repeats F2.
- **The lapse-as-multiplier is an input.** That the counted tick rate multiplies the whole sea and matter Hamiltonian is
  the GC37B counting; R0b does not derive it.
- Homogeneous modes only, slow (adiabatic) limit, no shift. The matter term (dust ρ a³ times N) is assumed and was not
  computed. Lattice/continuum excess is 5 % at L 64 and 8 % at L 48, falling with box size.
- **The negative kinetic term again rests on the PV partners' negative weights (see R0).** This is still the open
  microscopic question.

## Reading

The uniform sector is now complete in real time, within the counted sea: constraint, sign, a-scaling, and Λ are all
GR's. What remains is not the homogeneous dynamics but (a) where the PV minus sign comes from microscopically, and
(b) inhomogeneous real-time modes (the lapse constraint at k ≠ 0, the shift, waves), which is where R1 or a space-only
k-dependent version would go.

## Addendum 1 (2026-12-24, after Codex review `review/EX-GC180_codex_review.md`)

- **F1 is a structural identity of the tick prescription, not a test.** With H = N h(a), ∂_N H = h is diagonal in h's
  own eigenbasis, so it creates no pairs by construction. Its PASS is kept as recorded, but it carries no evidence
  beyond the input.
- **There is no one-G claim.** R0b's G (about 250–253 lattice units, 2 Dirac fields per site) is close to its own
  two-field continuum value of 266. T1's G of 132 is for 4 tastes, so the raw numbers differ by that field count. No
  tensor G of this space-only sea was measured.
- **Keep the two Λ formulations separate.** With the lapse varied independently, the measured positive ρ_vac
  gravitates as a Λ. The integration-constant reading needs the extra number = volume prescription (N a³ fixed), and
  then the lapse is not varied independently. Neither prescription is derived here.
- No dust response, trajectory, non-uniform lapse or shift was computed. The result is a conditional benchmark for the
  same signed (PV) vacuum.
