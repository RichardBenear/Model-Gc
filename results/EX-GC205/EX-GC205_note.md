# EX-GC205: the idle-point rule does not fix the power of the cell volume, but with properly built cells that power hardly matters, and the scalar still attracts

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-26 21:12 UTC) |
**PI CLOSED on merge of PR #264** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 01ef2319, before the run. The paper step was done first and is disclosed there.
- **Code:** `src/exgc205.py` (+ `exgc205_star.cpp`), `exgc205_score.py`, `exgc205_cells.py` (post hoc), `exgc205_recompute.py`.
- **Cost:** 0.61 core-h for the registered run; about 1.45 in total. That is over the "under 1 core-hour" I announced and inside the 2 core-hour exploratory cap (see Deviations).

## Conclusion

1. **The rule does not fix the power.** Taking single points out of flat networks, no power of the cell volume makes an added point idle. The best one, 0.08 ± 0.01, reduces the scatter of the change by under 1%. My forecast was about 1/4.
2. **On paper, "idle everywhere" means no gravity.** In curved space one more point changes the log weight by κR/2 on top of a constant. Only κ = 0 removes that. So a network with cell-scale gravity can never treat added points as fully idle.
3. **The same-G question of EX-GC203 now has a clean answer for the scalar.** On random 4-spheres, with no ripple, κ = 0.0060 ± 0.0008. The shear ripple gave 0.0058. The ratio is 1.04 ± 0.15; Einstein needs 1.
4. **The "attraction from cell volumes alone" of EX-GC202 was an artefact of how we built the cells (post hoc).** We had used flat cells in each point's own flat coordinates. With true curved-space cells that term drops from +0.038 to
   −0.0015 ± 0.0012, zero within error.
5. **The scalar's attraction survives that change (post hoc): 0.0061 ± 0.0008.** With true cells it also barely depends on the power of the volume, so the free knob that worried us in EX-GC203 and EX-GC204 is gone at this level.

## Forecasts (mass 0.6)

| | Forecast | Result | |
|---|---|---|---|
| I1 (main) | idle power between .15 and .30 | .080 ± .013 | **FAIL** |
| I2 (main) | with that power the scalar repels, beyond 3 errors | −.0099 ± .0008 | pass, but see point 4: true cells reverse it |
| I3 | κ on spheres at the usual power 1/2 between .0044 and .0073 | .0060 ± .0008 | pass |
| I4 | κ of Σ ln V = .038 ± .003 | .0380 ± .0012 | pass |
| I5 | proper volume of the same cells lowers that by about .016 and turns the scalar negative | −.0160; −.0020 | pass as written, but **misleading**: it corrects the volumes and not the links |

I5 mixed two definitions. When volumes, link areas and cell boundaries are all made proper together, the scalar's sign does not change.

## The paper step

For random points at one per unit volume, the mean log weight is a·n + κ∫R + smaller terms. Adding points to a fixed space changes a by a constant per point and changes the second term too, because κ is measured in cell units.
One more point therefore changes the log weight by a + κR/2. A constant factor per point cancels a. Nothing local and scale-free cancels the rest.

Dittrich, Kaminski and Steinhaus asked for the same kind of invariance in linearised Regge gravity and found that no local weight has it in four dimensions ([arXiv 1404.5288](https://arxiv.org/pdf/1404.5288)).

## Numbers

**Flat boxes** (100 boxes of 256 points, 2,400 single removals). ln weight = −½ ln det K + α Σ ln V + constant.

| Mass | idle power α | scatter of the change at α = 0 / idle / ½ |
|---|---|---|
| 0.2 | .072 ± .014 | .127 / .126 / .150 |
| **0.6** | **.080 ± .013** | .123 / .122 / .146 |
| 1.2 | .108 ± .012 | .113 / .111 / .134 |

Asking instead that the change not drift with the size of the new cell gives α = −.38 ± .03 (post hoc). Two readings of the same rule disagree, which is another way of saying that the rule does not single out a power.

**Spheres** (n = 96 to 3,072 points; 6,764 networks; the known long-wave part of a scalar on a sphere taken out).

| Mass | κ at α = ½ | shear ripple, EX-GC203 | sphere / shear |
|---|---|---|---|
| 0.2 | .0066(8) | .00627(4) | 1.05(14) |
| **0.6** | **.0060(8)** | **.00582(4)** | **1.04(15)** |
| 1.2 | .0049(7) | .00481(3) | 1.03(16) |

The three masses share the same networks. EX-GC203's registered test keeps its FAIL; this is a different measurement of the same thing, and it says that result was noise.

**Cells built two ways** (post hoc, mass 0.6, paired on 300 spheres).

| | flat cells (EX-GC202 to 205) | true curved cells |
|---|---|---|
| Σ ln V | +.0380(12) | −.0015(12) |
| −½ ln det K alone | −.0129(8) | +.0065 to +.0069 |
| **scalar, α = ½** | **+.0060(8)** | **+.0061(8)** |

Why α = ½ is stable: a small rescaling of a cell multiplies its row of K and its volume alike, and the usual power cancels exactly that.

## What it means

- **Withdrawn:** the EX-GC202 lead that "roomy cells count more" could give gravity from geometry alone, and the statement in EX-GC203 that the scalar would repel without the volume scaling. Both hold only for flat-built cells.
- **For the common vacuum:** no weight from the geometry itself is needed to get attraction from a scalar, and none is found. What is left to explain is the fields, above all the fermion, which repelled in EX-GC202.
- **When do we add a cell?** With κ positive, an added cell raises the weight where space is positively curved and lowers it where it is negatively curved. That is Einstein's equation in counting form (its trace), not a new trigger.

## Limits

- Points 4 and 5 were not forecast. The true cells are exact only to first order in the curvature, which is the order that fixes κ.
- Imaginary time; one scalar; free field. The fermion has not been redone with true cells.
- The rule was tested with a power of V only, not with other functions of the cell.

## Checks

- **Cells:** same link weights and volumes as EX-GC204's separate construction on a flat box (1e-14); a removal done locally equals a full rebuild exactly; true cells agree seen from both ends (2e-13), and their volumes and areas match random sampling, with a 1% difference at 768 points
  that halves when the number of points doubles, as a second-order error should.
- **Recompute:** other cell code gives the same weights to 3e-8; other combinations of sphere sizes give .0060 to .0078 for the scalar and .0382 to .0385 for the volumes; the long-wave part agrees with a direct sum to 1e-5.
- Dropping the smallest spheres changes κ by .0003.

## Deviations

- The extra check on cells was first run with several threads per worker, which made it crawl. Two attempts were cut off by their time limit and a third was a diagnosis: about 0.7 core-h with no result. The good run took 0.08.
- That check was added after seeing I4 and I5.

## Next (not approved)

**Redo the fermion on spheres with true curved cells.** The sphere needs no ripples and gives the size-type answer directly, which EX-GC202 could not settle. It would show whether one fermion really repels, and with the same G in both tests. About 1 to 2 core-hours.
