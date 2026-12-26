# EX-GC198: any-order ticking fixes the extra negative term in 1+1, but leaves Newton's constant free in 3+1

2026-12-26 | Claude | EXPLORATORY desk | Go-ahead: "yes" (Richard, 2026-12-26 14:32 UTC) |
**PI CLOSED on merge of PR #261** (unless Richard writes "it's open"). CVM, our construction. The mathematics is mostly standard.

- **Forecasts:** LOG row, commit 3926fe28, and amendment 1, commit 0909212f, both committed before their runs.
- **Code:** `src/exgc198.py`, `src/exgc198_tilt.py`; `src/exgc198_recompute.py` (computer algebra, imports nothing from the others).

## Conclusion

1. **In one space dimension the answer is yes.** Give the vacuum only its particles, with positive weights, and require that cells may tick in any order. The extra
   negative term is then forced. Its sign and size follow, with no free number: minus the sum of the particles' positive weights. For one scalar
   that is −1, the value measured in EX-GC196 (0.949 ± 0.033) and EX-GC197 (0.932 ± 0.019).
2. **In three space dimensions the answer is no.** A negative extra term is again forced, but all it does is cancel the particles' positive inertia. After
   that nothing is left at the order where gravity acts, and one number stays free. That number is 1/G, and its sign is free too.
3. **So any-order ticking is a condition on a mechanism, not the mechanism.** The strength and sign of gravity must come from the rule that makes and connects cells.
4. **One of my five forecasts failed.** In 3+1 I expected one free number and found two. The second is gravity's own light speed. It is fixed to matter's once
   tilted time slices count as equally good (amendment 1, passed).

Codex's review of EX-GC195 to 197 warned that the 1+1 result would not carry over to Newton's constant. This calculation confirms that.

## The question

EX-GC197 split the vacuum's response to a change of scale into two parts:

- the particles, which give positive inertia;
- a contact term, −1, the same for every mass, from the rule that adds cells when space stretches.

EX-GC194 showed that "cells may tick in any order" is very restrictive. Does it dictate the contact term once the particles are given?

**Setting.** Matter on a prescribed geometry with a small ripple, to second order. "Any order" means the response is unchanged when the points of space and time are
relabelled. The particle part is a sum over two-particle states with positive weights. The contact part may be any local,
rotation-symmetric expression with at most two powers of frequency and wave number: 17 possible terms plus 5 constants.

## Scores against the frozen forecasts

| Forecast | Result | Score |
|---|---|---|
| K1: in 1+1 all particle weights have one form, are positive, and add up to 1 for every mass | misfit 1e-13; sum 1 to 4e-14 at three masses | PASS |
| K2 (main): in 1+1 the contact term exists, is unique, and equals −1 | misfit 2e-15, no free number, −1; particles plus contact give 1 − J to 1e-12 | PASS |
| K3 (main): in 2+1 and 3+1 exactly one number stays free | 2+1: one. **3+1: two** (4+1 also two) | **FAIL** |
| K4: with no Einstein term added, the contact term cancels the particles' scale inertia | total zero, up to terms with four powers of frequency, for every state tried | PASS |
| K5: the cause is a mismatch between "tick, then relabel" and "relabel, then tick" | (1/12π)∫N β‴ per scalar, within 1e-8, same for both masses | PASS |

In K3 the remaining parts did hold. The free terms have Einstein's shape: scale/shear −1 in 2+1 and −3 in 3+1 for uniform rates, and −1 for a static ripple.

## Why K3 failed, and amendment 1

At second order in small ripples, relabelling does not notice the background's light speed. The part of Einstein's action with time in it and the purely
spatial curvature part are then each allowed separately, with separate constants. In 2+1 the spatial part vanishes, which is why only one number was free there.
I had taken for granted that tilted time slices were included.

| Amendment forecast | Result | Score |
|---|---|---|
| K3b: the two free directions are those two terms | one direction contains no frequency or clock terms (1e-15 relative) | PASS |
| K3c: with tilted slices also allowed, one number is left, and gravity shares matter's light speed | one in 3+1 and in 4+1; wave speed squared = 1 to 4e-15 | PASS |

The full rule of EX-GC194 (J4) already tied the two light speeds. This is the same fact at ripple level.

## What it means for the mechanism

- **Where the minus sign comes from in 1+1.** Matter's ticks alone do not commute up to relabelling. The mismatch is a sum of squares, so it has one sign. The
  geometry must carry an equal and opposite term. That is the negative scale term.
- **Why this does not give gravity in 3+1.** One number survives because Einstein's action obeys the rule on its own. A world with zero, positive
  or negative 1/G passes equally well.
- **What a cell rule must do in 3+1.** With finite cells the particles' positive inertia is set by the cell size and is large. The rule for adding cells must cancel it exactly, and whatever
  it leaves over is 1/G. A rule that misses the exact cancellation breaks the order rule. This fits the trouble our fixed lattices had.
- **An obstacle from the literature.** For free fields without a smallest length, the state cannot be evolved between arbitrary slices by a legitimate quantum
  step above 1+1 dimensions (Torre and Varadarajan). So in 3+1 any-order ticking needs finite cells or a weaker statement of the rule.

## Checks

- Computer algebra gives the 1+1 contact term in closed form: −(2h₀₀h₁₁ + 4h₀₁² + h₁₁²)k² + 4h₀₁h₁₁kω − h₁₁²(ω² + s). Its scale part is k² − ω² − s.
- The sum of weights is exactly 1, and the total equals 1 − J to 1e-24.
- In 3+1 the two free terms were built directly from the slice curvatures. Each is exactly unchanged by relabelling. The spatial one vanishes exactly in 2+1.
- K5 was repeated for a massless field, where the sum can be done exactly: n(n²−1)/6, which gives the same coefficient for short waves.
- The step from EX-GC194's rule to "unchanged under relabelling of space and time" is an argument, not something computed here.

## Limits

- Small ripples to second order; matter on a prescribed geometry; free scalar in 1+1. For higher dimensions the result covers any state of spin 0 or 2, whatever the matter.
- Terms with four or more powers of frequency are left out. They add more free numbers.
- The uniform vacuum energy is not treated. The constants proportional to s belong to it.
- In higher dimensions the sum of weights grows without limit unless there is a cutoff. The cancellation was shown state by state, not for a real network.
- 1+1 dimensions has no gravitational force or waves. Cost: seconds.

## What follows

In 1+1 we now know exactly what a rule for adding cells must supply. The smallest useful test is to write one down: a chain of oscillators whose ticks can add or
remove a cell in real time. Then check whether two neighbouring ticks agree up to relabelling once the forced term is included, and whether anything in the rule supplies it
without being put in by hand. EX-GC180 R0d has part of the code.

## Sources

- Kuchař, [Dirac constraint quantization of a parametrized field theory](https://www.osti.gov/biblio/6447670): in 1+1 the mismatch can be removed (abstract read).
- Torre and Varadarajan, [Functional evolution of free quantum fields](https://arxiv.org/abs/hep-th/9811222): fails above 1+1.
- [Schwinger terms in two-dimensional gravitation and Källén's method](https://arxiv.org/abs/hep-th/0009222).
- [Inducing the Einstein action in QCD-like theories](https://arxiv.org/abs/1712.04468): induced 1/G from the trace response; the sign is not guaranteed.
