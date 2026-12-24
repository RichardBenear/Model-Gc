# EX-GC179 — Must a counted box of matter expand? The uniform (Friedmann) sector of the CVM

2026-12-24 · EXPLORATORY desk study · Claude · Counted-Vacuum Model (CVM), our construction · **PI CLOSED 2026-12-24 13:27 UTC ("close gc179")**.
Roadmap open question 2 (why geometry must respond to matter). Richard chose this on a decision card (2026-12-24
04:07 UTC, "Test the uniform (Friedmann) sector"). Compute: seconds, on committed records only. Code
`src/exgc179.py` → [EX-GC179_results.json](EX-GC179_results.json); separate recompute `src/exgc179_recompute.py` →
[EX-GC179_recompute.json](EX-GC179_recompute.json). Cloud, Linux, Python 3.13, numpy 2.x.

## Result first

**The CVM's uniform sector is GR's, so the P17/P18 blocker is GR's own rule, not a CVM defect.** A uniform clock
change costs the counted vacuum nothing at quadratic order, and a uniform change of spatial scale over time costs what
Einstein–Hilbert (EH) says, with the same G as the tensor waves. In GR a flat periodic box holding positive matter has
no static solution: the uniform part of the matter must be balanced by expansion or contraction (Friedmann), which is
second order in the metric. That is exactly the "missing mean force" that Codex's P17 found and P18 showed real matter
cannot supply. So the CVM does not fail there; it says what GR says: **a counted box of matter cannot stay still.**

| Homogeneous (k = 0) kernel, Q² coefficient ÷ tensor stiffness | EH | CVM s = 1 | CVM s = 1/2 |
|---|---|---|---|
| clock–clock (lapse time stiffness) | 0 | 0.0013 | −0.00004 |
| clock–scale coupling | 0 | 0.0024 | 0.0005 |
| scale–scale (minisuperspace kinetic term, −6 ȧ²) | **−6** | −5.68 | **−5.94** |

The scale–scale entry is the coefficient of the Friedmann kinetic term. It has GR's (conformal-factor) sign and is 1%
from −6 at s = 1/2 (5.3% at s = 1; miss ∝ s^2.4, a lattice term). Normalising by the tensor stiffness means it carries
the same G as the gravitational waves, which GC132 tied to Newton's G (one-G ratio 0.249, radiation G ÷ Newton G 1.004).

**Nonlinear check (already in GC129).** GC129's "NI" family, (1, −⅓, −⅓, −⅓) along a 64-layer profile with fixed cell
volume, is this homogeneous metric rotated: time is counted like space, so a profile along z with three equal
transverse directions is a(t), N(t) in Euclidean time, in the gauge N = a⁻³ that number = volume imposes. Its cost is
−0.350 of the tensor's (EH −⅓; −0.341 at the finer Lt 14 grid) and its nonlinear growth from amplitude 0.05 to 0.6 is
**1.0452 vs EH's 1.0454**. So the CVM's homogeneous action has EH's nonlinear form, not just its quadratic part.

## Why this answers part of "why geometry must respond"

Put the two pieces together in the gauge the counting imposes (cell volume fixed, so N = a⁻³, as in unimodular
gravity). For a homogeneous counted universe with dust of conserved count (ρ = ρ₀ a⁻³, matter weight N a³ ρ by the
GC128 counting rule), the Lorentzian minisuperspace Lagrangian is

  L = −(3/8πG) a ȧ²/N − N a³ ρ = −(3/8πG) a⁴ ȧ² − ρ₀ a⁻³.

It has no explicit time dependence, so its energy is conserved. With proper time dτ = N dt (so a⁴ȧ² = H²) that energy is

  −(3/8πG) H² + ρ = constant ≡ ρ_Λ, i.e. H² = (8πG/3)(ρ − ρ_Λ).

That is Friedmann's equation with Newton's G and a cosmological constant that is an integration constant, as GC121
found for number = volume. The mechanism reading: **because counting fixes volume, the clock has no stiffness of its
own (the vacuum cost of a uniform clock change is zero), and the vacuum's scale-factor term has the opposite sign to
matter's energy. Conservation then forces H ≠ 0 whenever matter is present**, ~~unless ρ_Λ is tuned to ρ (the unstable
Einstein static universe)~~ [Correction after the Codex review: the same Lagrangian gives dH/dτ = −4πGρ < 0, so a choice
of ρ_Λ can only make H = 0 at one instant (a turnaround), never for a stretch of time. Einstein's static universe needs
positive spatial curvature and positive Λ, which the flat periodic box does not have. No integration constant keeps a
flat dust box static, which strengthens the conclusion. Whether it expands or contracts is set by the initial data; no
arrow of time follows.] Geometry has to move because the matter's energy has nothing else to balance against.

## What this does not show

- **Not a new measurement of dynamics.** Everything comes from GC132's kernel and GC129's records. The homogeneous
  coefficients are fixed by the same O(4)-rotated kernel those studies scored; the new content is the reading.
- **Euclidean to real time.** The sign flip from Euclidean (−6 ȧ² as a cost) to the Lorentzian Friedmann equation is
  assumed by continuation, as in GC135 (there checked for the tensor modes only). A nonlinear real-time homogeneous run
  is not possible with the present engines.
- **Labelled lattice, LNO.** Both inputs are construction A (labelled lattice, local normal ordering (LNO) by cell shape). The
  random substrate (GC137, GC141) is relabelling-invariant, which is what makes the uniform clock cost vanish exactly;
  its own homogeneous coefficient is not measured (boxes too small, GC147-158).
- **Why the substrate extremises its total cost at all** is still open (the deeper layer, option B of the card).
- **Inhomogeneous sourcing.** This covers the uniform part of P18's obstruction. A localised body in an expanding
  background (the McVittie / Jeans-swindle setting) is not computed.

## Prior-work check (as run) and a correction

The proposal also planned a Stage B, a new nonlinear GC129-engine run of the homogeneous action (~0.5 core-h). It is
dropped: while preparing it I found that GC129's NI family is that run (amplitude 0.05 and 0.6, nonlinear growth
scored as N4, passed). My first prior-work check missed this because GC129 calls it a static "normal vs rest" mode;
it is homogeneous cosmology only after rotating time into space. Stage B would have been a duplicate. I will add the
synonyms (Friedmann, homogeneous, minisuperspace, scale factor) to the catalog keywords of GC129 and GC132.

Closest earlier work: GC34T (continuum periodic-mean constraint and Friedmann benchmark, Y1 era); GC121 (number =
volume makes Λ an integration constant); GC127/129/134 (one G); GC132/135 (clock is a constraint; growing modes on the
labelled lattice); GC159-P17/P18 (Codex; the blocker this note re-reads).

## Deviations

- No numerical forecasts were frozen. The [proposal](../../spec/EX-GC179_plan.md) named the comparison (EH's homogeneous
  structure, G fixed in advance) but no tolerances, and Stage A was computed before the proposal was committed. Read the
  agreement with EH as a measurement, not a scored prediction.

## Codex review (2026-12-24) and addendum

[Review](../../review/EX-GC179_codex_review.md): numbers and reinterpretation accepted with qualifications;
independent extraction agrees to 5.8e-6, and an independent quadrature gives the EH growth target 1.045353. Applied
here: the turning-point correction above. Qualifications recorded (no numbers or scores changed):
- The result is a GR consistency check **within a restricted homogeneous ansatz, assuming the Lorentzian continuation**
  of the Euclidean effective action, dust conservation and stationarity. It is not a real-time demonstration.
- The clock's homogeneous stiffness is small and falling (0.0013 → −0.00004 of the tensor's), not exactly zero, and it
  depends on LNO and the signed PV balancing (raw, without LNO, GC129's CN ratio is 0.70).
- It explains the uniform clock part of P17/P18 only. P17's mean anisotropic (normal vs transverse) shape force and
  P18's nonuniform stresses are not addressed by isotropic expansion. Untested idea (Claude): in GR, planar matter with
  anisotropic stress drives anisotropic (Bianchi I) expansion, so that residual may be the shear analogue of the same
  missing motion.
- It applies to construction A (PV + LNO) only and does not carry over to the GC174X/Y microstructure, whose one-G
  check failed.

## Recompute

`src/exgc179_recompute.py` reads the raw records directly: PV weights by least squares, kernel assembled from the raw
response matrices with its own uniform subtraction, EH from its own closed-form quadratic action, GC129 costs summed
flavour by flavour. Agreement: scale–scale to 1e-6 relative, clock–clock to 1e-8, clock–scale 0.0005 vs 0.0005
(differs 1.5e-4 of itself), GC129 NI ratio and growth to 1e-4. Shared: the raw records and GC132's tensor-basis convention.
