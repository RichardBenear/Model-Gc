# EX-GC207: a photon-type field repels when treated like the other fields; in its exact form the sign depends on how a link is counted

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-26 23:07 UTC) |
**PI CLOSED on merge of PR #264** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit a6472932, before the run. Amendment 1 was written after the first score and committed before its own run.
- **Code:** `src/exgc207.py`, `exgc207_score.py`, `exgc207_recompute.py`.
- **Cost:** about 1.25 of 2 core-hours, cloud, 4 workers.

κ is 1/(16πG) in network units. Positive means the field's vacuum attracts, negative means it repels.

> **Added after [EX-GC208](../EX-GC208/EX-GC208_note.md):** the cutting rule suggested under "What it means" does not decide. It selects the flux law if triangles are cut and the angle law if their dual polygons are cut.

## Conclusion

1. **Like for like, the photon repels: κ = −0.060 ± 0.002.** Here the field is an arrow at each point, built the same way as the scalar and the fermion. That is ten scalars' worth, with the opposite sign.
2. **The repulsion comes from one term.** The arrows feel the curvature directly (the Ricci term, −0.072). Without it, four arrow components act exactly like four scalars.
3. **For attraction, each photon-type field would have to give about +0.063.** It gives −0.060. In this form nature's rough mix of free fields repels: about −1.5 in total.
4. **In the exact photon form the answer is not decided.** There the field is an angle on each link. Two laws describe the same photon on a fixed network and both obey the no-jump rule. At the measured charge one attracts (+2.3 ± 0.1) and the other repels (about −1.5).
5. **Both of those numbers are about 25 to 40 times larger than the first.** They come from how many links and triangles the network has, and curvature changes that number.

By the reading fixed before the run, the photon's sign is therefore **not decided**.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| Q1 (main) | arrow form repels beyond 3 errors, −.10 to −.03 | −.0602 ± .0017 | pass |
| Q2 | without the Ricci term, equal to 4 scalars within .010 | difference +.0003 ± .0006 | pass |
| Q3 | Ricci term alone −.10 to −.05 | −.0718 ± .0003 | pass |
| Q4 (main) | at e = .303, angle law attracts and flux law repels, each beyond 3 errors | +2.28 ± .11; −1.4 ± .9 | **FAIL**: flux law not resolved |
| Q5 | angle +2 to +5, flux −8 to −2 | same | **FAIL** (flux) |
| Q6 | stand-in within 20% of the small-charge formula | 5% (angle), 140% (flux) | **FAIL** (flux) |
| B1 (main, amendment) | flux law at e = .303 repels beyond 3 errors, −3 to −.3 | −1.52 ± .13 with the stand-in | pass, but see Limits |
| B2 | flux law at e = 1 does not repel | +.20 ± .16 | pass |
| B3 | angle law attracts at e = .303 and 1 | +2.28 ± .11, +1.09 ± .11 | pass |

The B forecasts are weak evidence: I had already seen −1.4 ± .9 and the angle values.

## Numbers

**One field of each kind** on random 4-spheres with exact curved cells, mass 0.6 (EX-GC206 for the fermion).

| Field | κ | in scalars |
|---|---|---|
| scalar | +.0058(9) | 1 |
| fermion (Wilson r = 1) | −.0347(31) | −6 |
| photon type, arrow form | **−.0602(17)** | −10 |

At mass 0.2 the photon gives −.0647(19). The standard result with a smooth cutoff is −4 scalars for a photon ([arXiv 1502.03758](https://arxiv.org/pdf/1502.03758)), from the same curvature term. So the sign is the familiar one, and only the size belongs to the network.

**The two link laws** (e = charge).

| | what it says | κ at e = .303 | κ at e = 1 | as e goes to 0 |
|---|---|---|---|---|
| angle law | a triangle with no field counts 1 | +2.28(11) | +1.09(11) | grows to +∞ |
| flux law | a triangle carrying no flux quantum counts 1 | −1.52(13)* | +.20(16)* | falls to −∞ |

\* with the stand-in described under Limits.

On a fixed network the two laws differ by a constant per triangle, which nothing can measure. On a network that rebuilds itself that constant is Newton's constant. Earlier work on gauge fields on 4D triangulations
found the same kind of shift: constants per triangle move the gravitational couplings ([hep-lat/9907027](https://ar5iv.labs.arxiv.org/html/hep-lat/9907027)).

## What it means

- **The photon does not rescue attraction by itself.** In the like-for-like form fermions and photons both repel, and nature has only four scalars.
- **The open question is now narrow: which link law is right?** That choice outweighs all the other fields together. Twelve fields with the angle law would give about +27, and the net would attract.
- **A possible way to decide (argument only, not tested):** ask that cutting a triangle in two change nothing. In two dimensions the flux law passes this exactly: summing over the shared link's angle returns the same law for the
  joined triangle, with no leftover constant. The angle law does not. If the same holds here, the flux law is the right one, and at the measured charge the photon repels in both forms.

## Limits

- **The flux-law numbers use a stand-in.** The exact sum over whole-number fluxes cannot be done on these networks. The stand-in has each triangle's exact value and curvature at zero flux. On the smallest closed network, where the exact sum is
  possible, it goes only about half of the way from the small-charge formula to the exact answer when triangles carry a few quanta, and it is poor when most triangles are nearly closed. The missing part has the same direction, so it should make
  the flux law at e = .303 more repulsive. Its size is uncertain, and at e = 1 even the sign is.
- The small-charge formula alone gives −.36 ± .20 for the flux law at e = .303.
- The arrow form has the Ricci term put in by hand with its known strength on a sphere, and is gauge invariant only approximately. Its lowest levels are 3.93, 5.79, 9.11 against the exact 4, 6, 10 at 384 points.
- Imaginary time; free fields; no non-abelian photon-type fields; the count for nature (4, 22.5, 12) treats all fields of a kind alike.

## Checks

- **Arrow form:** transport is a rotation (1e-15). A separate construction with arrows kept in five dimensions gives the same weight (4e-13).
- **Link form:** number of pure-gauge modes exact (95 of 95); Euler number exact; result independent of the tree (4e-12). Triangle weights from Voronoi polygons and a determinant without a tree agree to 4e-4 (sum of logs) and 1e-5 (determinant).
- **Number of links** matches the exact formula of EX-GC204 within 1.6 errors at all ten size and run combinations.
- **Fits:** other combinations of sizes without noise controls give −.051 to −.058 for the arrow form and −3.69 to −3.90 for the flux law's geometry part (main fit −3.77 ± .08).

## Deviations

- Areas of the thinnest triangles were rounding noise in the first link run. I replaced the area formula, corrected the sums of logs for all 682 networks and redid 7 networks in full. This was done before any score was seen.
- The fit rule for quantities with only three sizes failed in the first scoring attempt, before it printed any κ. I replaced it by a fit of the difference from the small-charge formula.
- Three networks of the amendment run had the same rounding problem and were redone.
- I announced the no-jump rule as the way to fix the free constant beforehand. It does not: both laws obey it.

## Next (not approved)

**Desk check: does "cutting a link or a triangle in two changes nothing" select one link law in four dimensions?** It is exact in two dimensions. In four, a cut also changes the neighbouring cells, so it needs working out, with a small exact example. Under
0.2 core-hours. If it selects the flux law, ordinary free fields repel on this network and attraction must come from something else.
