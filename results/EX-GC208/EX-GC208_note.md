# EX-GC208: the cutting rule does not pick one link law in four dimensions, because there are two ways to cut

2026-12-27 | Claude | EXPLORATORY desk | Go-ahead: "go ahead" (Richard, 2026-12-27 00:02 UTC) |
**PI CLOSED on merge of PR #264** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, committed before any number was computed. The paper step was done first and is disclosed there.
- **Code:** `src/exgc208.py`, `exgc208_recompute.py`. Cloud, about 0.17 core-hours.
- **Comes from:** [EX-GC207](../EX-GC207/EX-GC207_note.md), where the photon attracts with the angle law and repels with the flux law.

## Conclusion

1. **No, the rule does not decide.** In four dimensions every triangle has a partner, its dual polygon, and that is a flat surface too. Cutting the triangle selects the flux law. Cutting the partner selects the angle law. No law passes both.
   My suggestion in EX-GC207 looked at only one of the two cuts.
2. **The average form of the rule does not decide either.** I asked which constant per link makes an added point idle on average. The two laws stay far apart: κ = +1.10 ± .13 for the angle law and −4.27 ± .30 for the flux law. The electric
   charge drops out of these numbers, so the sign follows the law and not the charge.
3. **One rule does separate them.** When two points move together, the angle law's weight falls to zero, and the flux law's stays finite. But the same rule also rejects the usual weight of the scalar, so it cannot be used for the photon alone.
4. **A distinction between time and space would settle it (argument only).** Cutting a tick in two is the first cut for triangles that extend in time and the second cut for triangles that lie in space. So one rule, "cutting a tick in two
   changes nothing", gives the flux law to the first kind and the angle law to the second. Our network has no time direction, which is why the choice looked arbitrary.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| R1 | flux law passes the triangle cut to 1e-9 and fails the other by more than .01; angle law the reverse | as forecast, except 2.5e-8 of rounding in one case where the law is nearly zero; 2e-31 in 30-digit arithmetic | **FAIL** as written (tolerance), confirmed |
| R2 (main) | two points merging: powers k/2, 0, 1/2, 0 (angle, flux, scalar, fermion), each within .1 | angle and flux not yet settled in the two largest cases (8.40 against 8.5; .28 and .27 against 0) | **FAIL** as frozen; at smaller distances (post hoc) 8.500 and .001 |
| R3 (main) | κ with idle points below .5 in size (angle) and 1.5 (flux) | +1.10 ± .13, −4.27 ± .30 | **FAIL** |
| R4 | the two laws then agree within .5 | they differ by 5.4 | **FAIL** |

## The two cuts

x = dual area / (area × e²) for one triangle; t is the angle around it.

| | x of the parts | what is done with the parts | laws that survive |
|---|---|---|---|
| cut the triangle | 1/x adds | sum over the shared link's angle | sum over m of exp(−c(m)/x + i m t): **flux law** for c = m²/2 |
| cut the dual polygon | x adds | multiply | exp(−x E(t)): **angle law** for E = 1 − cos t |

- **Why no law does both:** at t = 0 the first kind gives 1 + 2 exp(−c/x) + ..., the second exp(−x E(0)). The logarithm of the second is a straight line in x; that of the first is not.
- **Known part:** in two dimensions the flux law is unchanged when plaquettes are glued or cut ([Gross and Taylor, hep-th/9212149](https://arxiv.org/pdf/hep-th/9212149), who credit Migdal).
- The exchange of the two cuts is the exchange of electric and magnetic fields.

## Two points merging

A new point is placed at distance δ from an old one. k is the number of triangles that share the short link.

| Points | k | angle law | flux law | scalar | fermion |
|---|---|---|---|---|---|
| 13 | 5 | 2.500 | .008 | .500 | −.001 |
| 25 | 8 | 3.997 | −.046 | .500 | −.002 |
| 49 | 13 | 6.445 (closer: 6.498) | .280 (closer: .011) | .499 | −.002 |
| 49 | 17 | 8.397 (closer: 8.500) | .274 (closer: .001) | .500 | −.001 |

The entry is the power of δ in the weight. "Closer" is post hoc, δ about 1e-5. A power of 6 to 8 is a strong push: with the angle law, networks with two points close together are almost ruled out.

## Idle points on average

One point added to networks of 96 and 192 points, 8 per network, 172 networks. The change of ln Z is fitted against the number of links the point adds, and a constant per link cancels the slope.

| Law | change per added link (96 / 192 points) | κ without constant | κ with idle points (192 points) |
|---|---|---|---|
| angle | 1.04(5) / 1.17(6) | −.25(12) | **+1.10(13)** |
| flux | −9.43(15) / −9.73(19) | +6.97(20) | **−4.27(30)** |

The constant removes only about 45% (angle) and 86% (flux) of the variance, so "idle" holds on average and not point by point.

## What it means

- **Rules tried so far on the photon's weight:** gauge invariance, no-jump, both cuts, idle points. None of them fixes the sign of G. All of them treat the four directions alike.
- **The missing ingredient is probably time.** In a standard quantum lattice the electric part of a tick follows the flux law and the magnetic part the angle law. That split comes from how ticks combine, not from taste.
- **The price** is that the network must say which triangles extend in time. EX-GC201 found one speed for one field only on networks without a preferred direction, so this has to be checked for a preferred frame.

## Limits

- Free field, imaginary time, small-charge formula for point 2.
- κ with idle points uses the slopes at 192 points; they still move by about 10% (angle) and 3% (flux) from 96 points, which would shift κ by about .15 and .35.
- Point 4 rests on the algebra of the two cuts. No network with a time direction was built.

## Checks

- Cuts repeated from the definitions in 30-digit arithmetic. Merging powers repeated with EX-GC207's separate link construction (agreement 1e-5). Three point removals repeated the same way (1e-5 or better).

## Next (not approved)

**A static-universe test with a time direction:** random points on a 3-sphere times a time circle. Triangles that extend in time get the flux law and triangles in space the angle law. Then measure the photon's κ from the 3-sphere's curvature, and check whether
the result depends on where the line between the two kinds is drawn. About 1 to 2 core-hours. If it depends strongly on that line, the choice has only been moved, and this route should stop.
