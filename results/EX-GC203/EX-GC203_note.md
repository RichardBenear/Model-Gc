# EX-GC203: one ordinary scalar field attracts on the 4D random network; the same-G test is not passed

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead with your suggested next step" (Richard, 2026-12-26 18:12 UTC) |
**PI CLOSED on merge of PR #263** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 7d67fbc1, before the run.
- **Code:** `src/exgc203.py`, `exgc203_score.py`, `exgc203_recompute.py`; cells and geodesics from `exgc202.py`.
- **Cost:** about 1.8 of 2 core-hours, cloud, 4 workers (tests about 0.5, main run 1.35).

> **Added after [EX-GC205](../EX-GC205/EX-GC205_note.md):** the scalar's attraction holds with true curved cells too, and random spheres give the same G as the shear ripple (ratio 1.04 ± 0.15). The registered FAIL below stands as scored. The cell-volume row and the remark that the scalar would repel without the volume scaling hold only for flat-built cells.

## Conclusion

1. **One ordinary scalar field attracts by itself on the random network**, with the cell volumes divided out. In the shear ripple κ = +0.00582 ± 0.00004
   at mass 0.6, and it is positive at masses 0.2 and 1.2 too (κ = 1/(16πG); positive is attraction). This time I checked what is inside the determinant first.
2. **The same-G test is not passed.** The size ripple also attracts, but its long-wave value is 1.95 ± 0.40 times the shear value; Einstein needs 1. By the
   frozen rule that is a **FAIL**, by a hair (offset 0.951, limit 0.948). The other two masses are unresolved with nearly the same ratio. I read this as "too noisy to settle", but the rule says fail.
3. **The geometry factor passes the test.** The cell volumes alone give one G in both ripples: ratio 1.03 ± 0.06. So the method can find one G when the noise is low.
4. **Fields disagree on the sign.** The fermion repels (−0.0189) and the scalar attracts (+0.0058). It takes at least four real scalars per Dirac fermion for a net attraction.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| S1 | scalar shear κ positive at mass 0.6, beyond 3 errors | +0.00582 ± 0.00004 | pass |
| S2 | same sign at 0.2 and 1.2 | +0.00627, +0.00481 | pass |
| S3 | size between 0.002 and 0.03 | 0.0058 | pass |
| S4 | same-G ratio at mass 0.6 not failed | 1.95 ± 0.40, interval ± 0.948 | **FAIL**, by 0.003 |
| S5 | fermion of EX-GC202: size κ negative beyond 2 errors, ratio not failed | −0.039 ± 0.009; ratio 2.07 ± 0.47, unresolved | pass |
| S6 | uniform shear and squeeze cost nothing (3 errors) | all within 2.1 errors | pass |

## Numbers (box 6 × 6 × 16 × 6, the 8 networks of EX-GC202)

Errors in brackets are in the last digits. n = 1, 2, 3 are waves of 0.39, 0.79 and 1.18 per spacing.

| Quantity | shear n = 1, 2 | shear, long wave | size n = 1, 2, 3 | size, long wave | ratio |
|---|---|---|---|---|---|
| scalar, mass 0.2 | 0.00623(4), 0.00613(4) | 0.00627(4) | 0.0031(60), 0.0106(16), 0.0081(6) | 0.0118(24) | 1.88(38), unresolved |
| **scalar, mass 0.6** | 0.00579(4), 0.00570(4) | **0.00582(4)** | 0.0038(58), 0.0100(15), 0.0073(5) | 0.0114(24) | **1.95(40), fail** |
| scalar, mass 1.2 | 0.00478(3), 0.00472(3) | 0.00481(3) | 0.0032(52), 0.0084(14), 0.0059(5) | 0.0098(22) | 2.04(45), unresolved |
| fermion, r = 1, mass 0.6 | −0.0189(1), −0.0187(1) | −0.0189(1) | −0.020(19), −0.032(6), −0.0218(15) | −0.039(9) | 2.07(47), unresolved |
| sum of ln(cell volume) | 0.0380(2), 0.0370(2) | 0.0383(2) | 0.043(7), 0.042(2), 0.046(1) | 0.039(3) | 1.03(6), pass |

- **Post hoc reading of the size ripple.** At the shortest and best measured wave (n = 3) the size value exceeds the shear value by about 16 to 32% for the scalar, the fermion and the cell volumes alike.
  For the cell volumes this excess disappears toward long waves, as a curvature-squared term would. The n = 2 values of the scalar and fermion came out high, and the straight
  line carries that into the long-wave value. All rows use the same 8 networks, so the four field rows are not four independent hints.
- **The cell volumes matter for the scalar too.** Scaling the field correctly puts half the sum of ln(volume) into the weight, +0.019. The rest of the determinant gives −0.013. Without the scaling the scalar would repel.
  So the sign for either field depends on scaling it correctly.

## New: a way to reduce the size-ripple noise

A very long size ripple at a fixed number of points looks, locally, like a uniform squeeze along the wave. On Poisson points that squeeze costs nothing on average, but each network
has its own random value. Measuring it on the same network and subtracting it halves the errors for the scalar and cuts the fermion's by a factor of 2 to 3.5.

## What it means

- The simplest hope, "any ordinary field attracts on this network", is dead: the fermion repels. The hope that some ordinary field does is alive: a scalar attracts.
- Nature has many more fermions than scalars. With only these two kinds counted, the known particles would give net repulsion. Photon-like fields are not measured.
- These strengths come from the cell scale, so they depend on how a field is put on the network. EX-GC201 taught us that the same is true of bookkeeping factors.

## Limits

Imaginary time; one way of putting the scalar on the network; 8 networks; the same-G test limited by noise at long waves.

## Checks

- **Gate:** on a 4 × 4 × 8 × 4 box the new code gives the same numbers as the original construction with its own geodesic code, to about 1 part in 10^7 at the same amplitude (0.005). Amplitude 0.0001, used in the run, is converged to 0.1% (`gate_amplitude.json`).
- **Recompute:** separate arithmetic gives the same long-wave values. Without the squeeze correction, using only differences between waves, the scalar's size value is 0.0078 ± 0.0007: positive, and
  above the shear value like n = 3. On a regular grid the determinant equals the Fourier result to 1 part in 10^15.

## Next (not approved)

Settle the same-G question for the scalar. Only the size ripple needs more networks: 16 new ones, at about 0.1 core-hour each, together with these 8 would cut the error on the ratio from 0.40 to about 0.23. That is enough to separate 1 from 2,
with a new frozen rule. If the ratio is still near 2, a single scalar on this network does not give Einstein's action.
