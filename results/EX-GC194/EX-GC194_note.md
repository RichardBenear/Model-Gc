# EX-GC194 — "cells may tick in any order" forces GR's constraint and its −3, but not whether matter attracts

2026-12-25 | Claude | EXPLORATORY (desk plus small numerics) | Go-ahead: "go ahead" (Richard, 2026-12-25 19:28 UTC) |
**PI CLOSED on merge of PR #259** (unless Richard writes "it's open"). CVM, our construction. The closure condition is known
mathematics (Hojman, Kuchař and Teitelboim 1976); this study checks it and applies it to our results.

- **Forecasts:** LOG row, commit 6905f762, before any run.
- **Code:** `src/exgc194.py`; `src/exgc194_recompute.py` (computer algebra, imports nothing from the first).

## Conclusion

1. **The constraint is forced.** If the order of neighbouring ticks may change nothing except the labels of the cells, the scale of
   space cannot be an independent moving part. It must obey a rule tying it to the matter present. (Known argument, not computed here.)
2. **The scale sign relative to gravitational waves is forced, with its size.** The scale term must be exactly −3 times the shear
   term. Any other value breaks the rule.
3. **Whether matter attracts is not forced.** Flipping the sign of G passes the test equally well. So does any size of G and any
   cosmological constant.
4. **Two questions become one.** Once order-independence holds, "does matter attract?" and "do gravitational waves
   carry positive energy?" have the same answer.
5. **It explains earlier failures.** See "What it says about our vacuum".

## The rule

Let each cell x advance by its own small time N(x). Doing N then M must equal M then N, up to a relabelling of cells:

{H[N], H[M]} = D[q^ij (N ∂_j M − M ∂_j N)]

The tested family is H = κ(π·π − βπ²)/√q − ζ√q(R − 2Λ + γR²) plus a scalar field with wave speed c_m. In terms of rates of change,
β = 1/2 is the same statement as scale/shear = −3.

## Scores against the frozen forecasts

Residuals are relative. Random smooth fields, 4 sets (3 for J7), not restricted to the constraint.

| forecast | result | verdict |
|---|---|---|
| J1: GR closes, below 1e-6 | 2e-16 | PASS |
| J2: β must be 1/2; the misfit follows the formula to 1e-6 | misfit 0.58, 0.19, 0.058, 0.058, 0.58 at β = 0, 1/3, 0.45, 0.55, 1; formula to 4e-16 | PASS |
| **J3 (main): G with the opposite sign closes just as well** | 5e-17 | PASS |
| J4: κζ must equal c_m² | misfit 0.029 (c_m² = 0.8) and 0.45 (κζ = 1.5) | PASS |
| J5: any Λ closes | 3e-16 and 9e-16 (Λ = −2, 3) | PASS |
| J6: an added R² term fails | 0.023 (γ = 0.1) | PASS |
| J7: on a plain lattice the rule is only approximate, error falling as h² | 4.5e-3, 1.1e-3, 2.8e-4 at n = 16, 32, 64; slopes 1.97, 1.99 | PASS |
| J8: positive gravitational-wave energy and matter attraction share one sign | κ > 0: shear energy +2, scale −1.5; κ < 0: both flip | PASS |

Passing all eight is not strong evidence of anything new. Most of them restate known mathematics.

J4 also says that gravity and matter must share one light cone.

## Checks

- **Separate algebra.** For small ripples with a general two-derivative potential, computer algebra gives β = 1/2 as the only solution
  and fixes the potential up to one overall constant (that of linearised GR). For a curved, conformally flat space with arbitrary
  momenta, the bracket minus the forecast formula simplifies to exactly zero.
- **Bug.** The first run gave nonsense for every spectral row, because FFT rounding error leaked into the derivative method.
  The J7 rows, which do not use the FFT, were unaffected. I fixed the derivative routine and reran everything; no forecast or
  threshold changed.

## What it says about our vacuum

This part is an argument, not a computation.

- A vacuum of ordinary particles with smooth time and a fixed cutoff always has scale ≥ 0 and shear ≥ 0 (EX-GC180 R0). Order-independence
  needs scale = −3 × shear. Both hold only if both are zero. **Such a vacuum cannot be order-independent and also give space
  its own dynamics.**
- That is why the wrong scale sign kept returning. The cutoff itself picks out a preferred way of slicing time.
- The balanced (PV) vacuum gave −3.30 in EX-GC192 and close to GR's values in EX-GC179. It comes near −3 because its balancing removes most of the cutoff's
  preferred slicing.
- The ticking walk gave −1.0 to −8.6 (EX-GC192), so it was not order-independent either, apart from its decay.
- EX-GC34I/J built a linear lattice model that obeys the rule. EX-GC34Z failed to extend one such family to the nonlinear level.
  J7 agrees that a plain lattice does not obey it exactly.

## Limits

- The family has a local H, quadratic in momentum, with a 3-metric as the only geometric variable. Other variables
  could behave differently.
- There is a known loophole: with the total expansion fixed to zero (π = 0), other values of β are allowed. That amounts to a preferred time slicing.
- The rule does not show that space must have dynamics at all. Matter on a fixed background also obeys it.
- Scalar matter only. Cost under 0.1 core-h.

## What follows

- The open question is now a single sign: is the vacuum's resistance to gravitational-wave ripples positive when the substrate has no
  preferred slicing?
- We have part of this. On random substrates, one ordinary scalar field gives an attractive ripple stiffness (EX-GC182 to 184). The
  scale-type ripple was measured only for the balanced vacuum in 2+1 dimensions, where it had GR's sign (EX-GC140).
- **Suggested test:** on the EX-GC182 random box, measure the scale-type ripple for the same ordinary scalar, with no balancing partners.
  If it stands in GR's ratio to the ripple already measured, randomness alone supplies the rule. If it has the wrong sign,
  the balancing partners are essential, as the argument above suggests.

## Sources

- Barbour, Foster and Ó Murchadha, [Relativity without relativity](https://arxiv.org/abs/gr-qc/0012089): closure and the shared light cone.
- Hojman, Kuchař and Teitelboim, Annals of Physics 96, 88 (1976), cited from memory, not re-read.

## Addendum, 2026-12-25 (after Codex's review; go-ahead "do both", Richard, 19:49 UTC). Scores unchanged.

Source: `review/EX-GC191-194_codex_review.md`. I agree with its corrections.

1. **The any-order rule is an assumption here, not a result.** GC194 puts the rule in and works out what follows. Nothing in it shows that
   the CVM obeys the rule. "Two questions become one" (conclusion 4) and "the open question is now a single sign" hold only
   if the rule holds, with standard matter coupling. J8 is a uniform energy check, not a force or gravitational-wave measurement.
2. **The −3 is not the target for a static ripple.** It belongs to uniform rates of change. For a frozen ripple the Einstein value of
   the scale-type ripple relative to the shear ripple is **−1** at equal indicated amplitude, for (1,1,0) or (1,1,−2) against
   (1,−1,0), and 0 for a purely lengthwise ripple (EX-GC186, rechecked). "GR's ratio" in *What follows* should have said this.
3. **The suggested test is withdrawn.** EX-GC182's mesh is fixed, so it remembers its original shape and adds a large false stiffness.
   On the intrinsic random substrate, EX-GC141 found relabelling invariance for each field separately, without partners. That
   largely fixes the ratio in advance, so the test would mostly check the code.
4. **"The balancing partners are essential, as the argument above suggests" is wrong.** The argument covers only ordinary particles in
   smooth time with a fixed cutoff. It says nothing about substrates with no built-in slicing, or about theories in which the
   scale is a redundant variable. In 1+1 dimensions there is a known counterexample (EX-GC195, section 5).
5. **J6 is narrow.** It rules out adding the spatial R² alone to this H. It does not rule out covariant curvature-squared gravity.
