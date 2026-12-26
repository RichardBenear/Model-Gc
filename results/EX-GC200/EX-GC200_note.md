# EX-GC200: if the extra phase only counts new cells, ordinary matter gives attractive gravity's sign pattern in 3+1

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-26 14:59 UTC) |
**PI CLOSED on merge of PR #261** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 0150ac6f, before any run.
- **Code:** `src/exgc200.py`; `src/exgc200_recompute.py` (imports nothing from it). Cloud, 4 workers, about 0.05 core-h.

## Conclusion

1. **The cross effect has the attractive sign for a fermion field.** Adding layers of cells along x and along y at the same time gives a negative cross term in all nine cases, as in
   Einstein's action. It is −0.44 of the single-direction term for a light field with cells blended over four widths (−1/2 in the continuum).
2. **There is one especially simple choice for the hand-made phase.** Let it depend only on **how many cells are made**, not on their direction. Then the leftover is Einstein's form for
   stretching along the three axes, including the −3 between scale and shear, and G is positive for any ordinary matter.
3. **The reason is general.** What is left is the vacuum's own resistance to stretching one direction while squeezing another. That is a sum of squares, so it cannot be negative.
4. **A phase that knows about direction does not work in general.** It gives attraction for the fermion and repulsion for a simple scalar.
5. **This is a candidate rule, not a mechanism yet.** The phase and its strength are still put in by hand. Off-diagonal shears and gravity's wave speed were not tested, and earlier studies warn that
   the wave speed is where this could fail.

## The paper step

Cells are added at rates K_x, K_y, K_z. To second order the matter vacuum gains a phase, per cell per tick, of

c1 (K_x² + K_y² + K_z²) + 2A (K_xK_y + K_yK_z + K_zK_x).

Einstein's action for the same rates is −(1/8πG)(K_xK_y + K_yK_z + K_zK_x). It has no squares. EX-GC198 showed that any-order ticking forces the squares to be cancelled and leaves the cross
term free. So the choice of phase decides G:

| Hand-made phase | What it depends on | Leaves 1/(16πG) = |
|---|---|---|
| −c1 (K_x² + K_y² + K_z²) | each direction separately | −A |
| **−c1 (K_x + K_y + K_z)²** | **only the number of new cells** | **c1 − A** |

c1 − A is half the response to stretching x while squeezing y.

The rule "number of cells = volume" has been a working principle of the CVM since EX-GC128. A phase that depends only on number fits it.

## Scores against the frozen forecasts

Units of 1/(6π) per cell. Two Dirac flavours. Repeated adding.

| Width | Mass | c1 | A | A/c1 | Number-only leftover c1 − A | Direction leftover −A |
|---|---|---|---|---|---|---|
| 2 | 0.1 | 0.275 | −0.124 | −0.45 | 0.400 | 0.124 |
| 2 | 0.3 | 0.269 | −0.113 | −0.42 | 0.382 | 0.113 |
| 2 | 1 | 0.210 | −0.062 | −0.30 | 0.272 | 0.062 |
| 4 | 0.1 | 0.325 | −0.143 | −0.44 | 0.468 | 0.143 |
| 4 | 0.3 | 0.319 | −0.131 | −0.41 | 0.450 | 0.131 |
| 4 | 1 | 0.256 | −0.075 | −0.29 | 0.330 | 0.075 |
| 8 | 0.1 | 0.339 | −0.148 | −0.44 | 0.487 | 0.148 |
| 8 | 0.3 | 0.333 | −0.136 | −0.41 | 0.468 | 0.136 |
| 8 | 1 | 0.269 | −0.078 | −0.29 | 0.347 | 0.078 |

| Scalar, mass | c1 | A | Number-only leftover | Direction leftover |
|---|---|---|---|---|
| 0.1 | 0.271 | +0.223 | +0.049 | **−0.223** |
| 0.3 | 0.272 | +0.226 | +0.045 | **−0.226** |
| 1 | 0.271 | +0.245 | +0.026 | **−0.245** |

| Forecast | Score |
|---|---|
| Q1: matches four 1+1 fields per transverse wave within 2%; c1 between 0.6 and 1.0 | **FAIL**: the match is exact, but c1 is 0.32 to 0.33 |
| Q2 (main): A negative in all nine cases | PASS |
| Q3: A/c1 between −0.5 and −0.25 at mass 0.1, closer to zero at mass 1 | PASS |
| Q4 (main): number-only leftover positive for fermion and scalar; direction leftover negative for the scalar | PASS |
| Q5: less than 10% change from mass 0.1 to 0.3 | PASS (largest change 9%) |
| Q6: uniform expansion of ordinary matter alone has positive inertia | PASS |

**Why Q1 failed.** Waves that move sideways act like heavy one-dimensional fields, up to mass 2.8 per cell. The 1/(24π) value of EX-GC199 holds only for light ones.

**How strong is this evidence?** Q2 and Q4 were nearly certain in advance, because the paper step gives the signs. The run shows that whole-cell layers behave as the formula says. The new part is the number-only idea.

## What size of G?

With the number-only phase and width 4, G = 0.80 in units of cell area for two light Dirac flavours. A Planck length is then about 0.9 cells. This depends on the blending width
(0.77 to 0.94) and falls as more species are added. It is an order of magnitude, not a prediction.

## Checks

- A separate code with ordinary Dirac matrices and a smooth stretch, no added cells, gives c1 = 0.346, A = −0.150 at mass 0.1. That is the wide-blend limit of the table.
- The same code confirms that c1 − A equals half the stretch-and-squeeze response, to 1e-8.
- A smooth stretch with a different short-wave profile gives c1 = 0.198 and A = −0.072. So sizes depend on the cell rule, and signs do not.
- The massless continuum ratios come out as −0.500 (fermion) and 0.750 (scalar).
- Computer algebra confirms both G formulas and the −3.

## Limits

- **Only stretches along the three axes.** Einstein's action also needs the slanted shears with the same strength. On a cubic lattice they usually differ (EX-GC104 to 106).
- **Only the part with rates.** The matching part, the cost of spatial curvature, sets gravity's wave speed. On regular cells with ordinary time, EX-GC105 and 106 found gravity waves moving at 2 to 5 times
  light speed. The number-only phase does not touch gravitational waves, so it does not repair that.
- **The strength c1 must match the matter exactly.** It depends on every species present. Any-order ticking demands the match but nothing here enforces it.
- The scalar was done with the smooth-stretch formula only, not with added cells.
- Uniform rates, second order, free fields.

## What follows

The next question is whether some cell structure gives gravity the same speed as light for one ordinary field, so that the number-only rule can be complete. Our existing records may already answer
much of this. EX-GC104 to 106 cover regular cells. EX-GC133 to 141 and 182 to 184 cover random ones. A random network that treats time like space has no preferred direction, so I expect equal speeds there.
In 1+1 the rebuilt random network, which keeps the number of cells per volume fixed, already produced the negative term without being told to (EX-GC196). That suggests the number-only phase and "number = volume" may be the same
rule. The cheap step is a desk check of those records before any new run.

## Sources

- Visser, [Sakharov's induced gravity: a modern perspective](https://arxiv.org/abs/gr-qc/0204062): gravity's strength from matter's vacuum depends on the cutoff (search result; general background).
- Search on expanding boxes with different rates (Bianchi I), for example [1710.02681](https://arxiv.org/abs/1710.02681). I found no number-only phase there, but I read only the search results.
