# EX-GC204: counting states with Gauss's law does not fix the photon's geometric weight, but one more rule nearly does

2026-12-26 | Claude | EXPLORATORY desk | Go-ahead: "go ahead" (Richard, 2026-12-26 20:52 UTC) |
**PI CLOSED on merge of PR #264** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit fa26bdd7, before any code ran. The paper step was done first and is disclosed there.
- **Code:** `src/exgc204.py`; `src/exgc204_recompute.py` (imports nothing from it). Cloud, about 0.2 core-h.
- **Comes from:** [the common-vacuum discussion](../../discussions/2026-12-26_common-vacuum-hypothesis.md), which asks for a geometric weight derived without fitting it to gravity.

## Conclusion

1. **The answer to the question is no.** Gauss's law by itself does not fix how much geometry counts for a photon-like field on the random network.
2. **The cell volume drops out completely when states are counted.** Gauss's law gives each cell a factor V^(−1/2) only if we also insert volume factors by hand elsewhere. Count the
   angles on the links, or the whole-number fluxes through the triangles, and no cell volume is left.
3. **What remains depends on the charge and on what is counted.** Curvature changes how many links the network has. So every constant factor per link is already a Newton term. With the measured electric charge, the constant is
   +2.4 in κ if angles are counted and −7.3 if fluxes are counted. The scalar's whole response in EX-GC203 was +0.006.
4. **One extra rule removes most of the freedom.** A link that has just appeared has zero size, so it should change nothing. That "no-jump" rule forbids any free factor per link or per simplex. It leaves the choice of
   the link law itself (and any smooth function of cell volume) open.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| W1 | bookkeeping identity (A) holds to 1e-8 on 3 random 4D networks | at most 1.0e-9 on logs of size 5,000 to 9,000 | pass |
| W2 | flux count = angle count × ∏w2^(1/2) × theta corrections, to 1e-8 | 4 to 6e-10, up to 13 million flux states | pass |
| W3 | powers of δ where a link appears: +1/2, −1, +3, each within .05 | .498 to .513; −.996 to −1.007; 2.96 to 3.03 | pass |
| W4 (main) | curvature response of the number of 4-simplices between −2 and −0.3 | **−2.311** | **FAIL**: sign right, larger than forecast |
| W5 (main) | constants shift κ in opposite directions, each by more than 10 × .0058 | +2.44 and −7.32 (about 420 and 1,260 times) | pass |

## The three countings

Triangle weight w2 = dual area / area. Link weight w1 = dual volume / length. V = cell volume.

| What is counted | Weight | Contains V? |
|---|---|---|
| (A) metric bookkeeping | Z_angle × ∏ w1^(1/2) × ∏ V^(−1/2) | yes: +1/2 power per link weight, −1/2 per cell from Gauss's law |
| (B) angles on links | Z_angle = det(K outside a tree)^(−1/2) | no |
| (C) whole-number fluxes | Z_angle × ∏ w2^(1/2) | no |

- In (A) the two "ghost" determinants cancel exactly on any network. That is where the clean V^(−1/2) comes from: one constraint per cell removes one scalar's factor.
- In (B) and (C) the charge e enters through the number of free links: (e/√2π)^(2N0 + N4/2) for angles and (√2π/e)^(3N4/2) for fluxes, up to a fixed topological number. N0 is the number of cells, N4 the number of 4-simplices.

## Why a constant per link is gravity

Calka, Chapron and Enriquez proved that the mean number of corners of a random cell falls with curvature ([arXiv 1807.09043](https://arxiv.org/abs/1807.09043)). For points on a 4-sphere the number can be computed exactly.
At one point per unit volume:

N4 = (286/9) N0 − 2.311 ∫R, so N1 = 18.9 N0 − 1.156 ∫R for links.

A weight ∏(constant) over links is therefore exp(κ∫R) with κ = −1.156 ln(constant). **If each link costs something, that alone is attraction.** Dynamical triangulations put Newton's constant in by hand in the same way,
as a weight on the number of simplices. So this is a known kind of term, here with its strength for the CVM's network.

In ordinary field theory the same freedom is known. Witten ([hep-th/9505186](https://arxiv.org/pdf/hep-th/9505186)) removes the charge from the photon's sum with one local factor per link and one per vertex, and
notes that this is a choice of how the field couples to gravity. On a fixed lattice that choice is harmless. On a network that rebuilds itself it is Newton's constant.

## The no-jump rule

When the network rebuilds, a link can appear with zero dual volume. The simple (Gaussian) weights then jump to zero or infinity (W3). The full sums do not:
- **Flux law:** a triangle of zero dual area can carry no flux, so its factor is exactly 1.
- **Angle law with a periodic energy:** a link that costs nothing averages to exactly 1.
- **Any extra constant per link** would switch on suddenly when the link appears. So it must be 1.

This is an argument, not a run. It means the charge can no longer be removed by convention: on such a network G depends on the charge e. For small e, κ changes by about −1.16 per unit of ln e with angles and by +3.47 with fluxes.

## What it means for the common vacuum

- **Shared constraint:** all charged fields share one Gauss constraint per cell. That is a true shared variable. It does not produce a cell-volume weight.
- **Shared network:** any local constant or local function of cell shape gives a Newton term. That is why the same-G test passes for cell volumes and would pass for link counts too. Passing it says nothing about which weight is right.
- **What must be derived** is therefore smaller than before: the link law, and the power of the cell volume. Both have to follow from a rule about adding cells, not from the ratio test.

## Limits

- κ values in point 3 are only the constant factors. The rest of the photon's response (from Z_angle and w2) was not measured and could be as large, with either sign. So this does not say whether a photon attracts.
- The constants assume a weak charge. At e = 0.303 many small triangles are already outside that regime, so the numbers are sizes, not predictions.
- Imaginary time; one definition of the triangle weights.

## Checks and deviations

- **Recompute:** cell volumes, link and triangle weights from Voronoi polytopes, and the angle determinant without choosing a tree, agree to 5e-7 or better on two networks. The flux identity holds in exact fractions. The curvature coefficient has a
  closed form, −2.3110.
- **Hulls:** random points on the 4-sphere give 350.3 ± 0.6 and 4,521 ± 5 simplices for 30 and 200 points; the formula gives 350.1 and 4,524.
- **Numerical fixes after the first look:** the flux sums were first cut too early (difference 1e-7, now 6e-10); the sphere integral first missed its narrow peak (it gave −1.54 and the wrong flat value 31.7746); the first two flip runs went closer to
  the switch than double precision allows. No forecast was changed.

## Next (not approved)

Fix the power of the cell volume by the same kind of rule: **adding a point where nothing happens should not change the vacuum's weight on average.** Remove points one at a time from random networks with the scalar field, record how the weight
changes with the size of the cell, and read off the power of V that makes the change vanish. Then see which sign of G that power gives. Under 1 core-hour. This is also a direct form of the question "when do we add a cell?".
