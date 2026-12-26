# EX-GC206: one ordinary fermion really does repel, and more strongly with true curved cells

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-26 22:07 UTC) |
**PI CLOSED on merge of PR #264** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 14b5becf, before the run. Amendment 1 (exact curved cells) was written after the first score and committed before its own run.
- **Code:** `src/exgc206.py`, `exgc206_score.py`, `exgc206_exact.py` (+ `exgc206_exact.cpp`), `exgc206_recompute.py`.
- **Cost:** about 1.75 of 2 core-hours, cloud, 4 workers (fermion 0.70, noise controls 0.58, exact cells 0.24, tests and recompute about 0.2).

κ is 1/(16πG) in network units. Positive means matter attracts, negative means it repels.

## Conclusion

1. **The fermion's repulsion is not a cell artefact.** With exact curved cells κ = −0.0347 ± 0.0031, eleven errors below zero. The flat-built cells of EX-GC202 gave −0.0203 ± 0.0031 on the same spheres.
2. **The fermion has one G in the flat-built cells.** The sphere gives 1.07 ± 0.16 times the shear-ripple value of EX-GC202, and 1.06 ± 0.28 at the second Wilson strength. Einstein needs 1. EX-GC202 had left this open.
3. **The fermion's strength depends on how cells are built; the scalar's does not.** Curved cells shift the fermion by −0.014 and the scalar by 0.0000 ± 0.0001. The one-G comparison for the fermion has therefore not been made with curved cells: its shear ripple has only been run with flat-built ones.
4. **The registered main test, as frozen, failed.** It used the approximate curved cells of EX-GC205, which are too rough on the smallest spheres. Point 1 rests on amendment 1.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| J1 (main) | curved cells, r = 1: κ below 0 by more than 3 errors | −.028 ± .003 (scatter) ± .013 (systematic) | **FAIL**: negative, but not resolved |
| J2 (main) | flat-built cells, r = 1: sphere / shear between .7 and 1.3 | 1.07 ± .16 | pass |
| J3 | same at r = .5, between .65 and 1.35 | 1.06 ± .28 | pass |
| J4 | curved minus flat-built smaller than .003 at r = 1 | −.008 ± .013; exact cells −.0144 ± .0004 | **FAIL**: the shift is real and large |
| J5 | 2 to 5 real scalars balance one fermion (curved cells, r = 1) | 5.7; exact cells 6.0 ± 1.1 | **FAIL**: more are needed |
| A1 (main, amendment) | exact curved cells, r = 1: below 0 by more than 3 errors, between −.045 and −.025 | −.0347 ± .0031 | pass |
| A2 | same sign at r = .5 | −.0212 ± .0036 | pass |
| A3 | scalar shift within .002 of 0 | .0000 ± .0001 | pass |
| A4 | Σ ln V within .004 of 0 with exact cells | −.0012 ± .0021 | pass |

The A forecasts are weaker evidence than the J ones. I had already seen the approximate shifts, and they pointed to about −.015.

## Numbers (mass 0.6)

| κ | flat-built cells | exact curved cells | shear ripple, flat-built (EX-GC202, 203) |
|---|---|---|---|
| fermion, Wilson r = 1 | −.0203(31) | **−.0347(31)** | −.0189(1) |
| fermion, Wilson r = ½ | −.0134(35) | **−.0212(36)** | −.0127(1) |
| scalar | +.0057(9) | **+.0058(9)** | +.0058(0) |

These come from 1,067 random 4-spheres of 96 to 1,536 points, with no ripple, using exact determinants. The known long-wave part of a Dirac field on a sphere is taken out. The exact-cell shifts are paired on 684 of the same spheres.

## What it means

- **For the common vacuum:** a scalar pulls and a fermion pushes, whatever the cell construction. One fermion outweighs about six real scalars. Fields of the photon type have not been measured, so the sign for a realistic mix is still unknown.
- **The size of G is a cutoff number.** It changes with the Wilson strength (.021 against .035) and with the cell construction. The textbook sum with a smooth cutoff even gives the fermion the scalar's sign and twice its size. So the network's own rules at cell scale set the fermion's push, and nothing in CVM yet says which rules are right.

## Limits

- Imaginary time; free fields; one mass for the fermion; two Wilson strengths.
- One G for the fermion is tested to 16% and only with flat-built cells.
- The exact-cell value uses the flat-built value plus a paired shift. The two constructions agree in flat space, so no term proportional to the number of points was fitted in the shift.

## Checks

- **Fermion:** the reduced determinant equals the full one (6e-14). Carrying a spinor along a link rotates vectors correctly (5e-16). The lowest level on the sphere is 1.92 (exact: 2) with the right fourfold degeneracy.
- **Separate construction:** spinors in each point's own local frame, instead of one global frame, give the same weight to 5e-8, with the right sign on all 23,198 triangles tested.
- **Exact cells:** volumes add up to the sphere's volume to 9e-6 or better; both ends of a link agree to 4e-13. Link areas from 12 million random points match in pattern (correlation 0.9996). Their total is 0.4 ± 0.3% low once extrapolated to zero strip width.
- **Fits:** other combinations of sphere sizes give shifts of −.0142 to −.0143. The flat-built value ranges from −.0158 to −.0191, and is −.026 ± .009 without the noise controls.

## Deviations

- The fermion run hit its 0.70 core-hour stop at 1,067 of 1,192 planned spheres. The order was interleaved, so all sizes are represented.
- I carried EX-GC205's first-order cells into the frozen design without checking them at 96 points, where their volumes miss the total by 19% (8% at 192, 3% at 384). EX-GC205 had used them only from 384 points up. That is why J1 could not be settled as written.

## Next (not approved)

**Shear ripple for the fermion with true curved cells.** It is the missing half of the one-G test: does it also move from −.019 to about −.035? If it does, one G holds with the better cells. If it stays, the fermion with curved cells does not follow Einstein's form. The exact-cell code has to be extended to a rippled network first. About 2 core-hours.
