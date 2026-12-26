# EX-GC197: can the averaged random network describe real time? (gate B of EX-GC195)

2026-12-25 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-25 20:40 UTC), cap 2 core-h |
**PI CLOSED on merge of PR #260** (unless Richard writes "it's open"). CVM, our construction. This is gate B of EX-GC195.

- **Forecasts:** LOG row, commit 9547aee4, and amendment 1 (held-out check), both committed before their runs.
- **Code:** `src/exgc197.py`, `exgc197_score.py`, `exgc197_box.py`, `exgc197_held.py`, `exgc197_recompute.py`; network engine `src/exgc196.py`.

## Conclusion

1. **As registered, the gate is NOT passed.** Two of the five frozen forecasts failed (G3, G4). No kill condition was met. The scores stand.
2. **The two misses came from my formulas, not from the network.** I froze infinite-space formulas for a periodic box only 30 cells wide. The box
   versions, with nothing fitted, were then frozen and tested on a new box, new masses and new networks. All three held-out forecasts passed.
3. **Reading: for one free field, nothing beyond about two cells stops the averaged network from describing real time.** At one cell the condition
   fails, and it must fail for any network with a finite cell size and no preferred direction.
4. **The negative scale term of EX-GC196 is not carried by the particles.** They contribute ordinary positive inertia, as EX-GC180 found. The negative
   part is the same for every mass and comes from the rule that adds cells when space stretches. The two studies do not conflict.

This does not show that the negative term itself comes from a legitimate real-time rule. That is still open.

## What was tested

"Reflection positivity" is the standard condition for turning an imaginary-time average into a real-time quantum theory in which no state has negative
probability. For the two-point function C(t) at fixed momentum it means that ln C(t) never curves downward: kappa(t) >= 0.

**Paper step 1.** Positivity plus exact rotation symmetry makes C a positive sum of standard massive-particle terms, and each one diverges at zero distance.
A network with finite cells has a finite C there. So positivity must fail near one cell. The question is whether the failure stays there.

**Paper step 2.** For a field of mass m, the scale term at wave number k is c = 1 − J in units of −(1/24π)∫(∂φ)². Here
J = (24π/k²)[m²/4π − m⁴Π(k)] lies between 0 and 1 and is the particles' positive inertia. The 1 does not depend on the mass. It is a contact term from the cutoff
following the stretching.

## Registered results

| Forecast | Result | Score |
|---|---|---|
| G1: positivity fails at the cell scale | kappa(1) = −0.008 to −0.034, 26 to 44 standard errors below zero | PASS |
| G2 (main): positivity holds from 4 to 10 cells | lowest of 112 values is −2.8 SE (limit −3.5) | PASS |
| G3: decay rate = √(k²+m²) within 3% | 7 of 8 within 1.5%; mass 0.2 at zero momentum is 6.1% low | **FAIL** |
| G4: inertia J on the network not rebuilt, within 10% | 4 to 15% off; mass 0.2 at the longest wave is 15% high | **FAIL** |
| G5 (main): rebuilt network gives c = 1 − J | table below | PASS |

| m/k | c measured | forecast 1 − J |
|---|---|---|
| 0 (comparison) | 0.932 ± 0.019 | 1 |
| 0.5 | 0.405 ± 0.018 | 0.435 |
| 1 | 0.155 ± 0.018 | 0.165 |
| 2 | 0.034 ± 0.018 | 0.047 |
| 4 | −0.012 ± 0.022 | 0.012 |

The errors in the G5 table are shared between rows because the same networks were used.

## Why G3 and G4 failed, and the held-out check (Amendment 1)

In a periodic box the field also travels round the other way, so the decay is a cosh and Π(k) is a sum over the box's own waves (`src/exgc197_box.py`). With
that, the registered data agree within 1.1% (decay rate) and 1 to 7% (inertia). That comparison was made after seeing the data, so it was tested again on data not
yet generated: box 40, masses 0.15 and 0.3, 400 new networks.

| Held-out forecast | Result | Score |
|---|---|---|
| A1a: positivity from 2.5 to 10 cells, failure at 1 cell | lowest of 128 values −2.9 SE; at 1 cell −7.9 to −14.5 SE | PASS |
| A1b: decay rate = box value within 2% | within 0.6% in all 8 cases (infinite-space formula: 3.3% off in the worst case) | PASS |
| A1c: inertia = box value within 8% | 0.6 to 3.6% low | PASS |

The remaining deficits grow with the mass per cell, as expected from finite cell size.

## Checks

- Correlator and bubble recomputed for three networks with a separate loop over ordered pairs and an eigenvector inverse: agreement 1e-14. The
  network itself (points, triangles, weights) is shared.
- Target 1 − J recomputed without the bubble formula, from exact determinants on a rippled torus with three heavy regulator fields: 0.442, 0.170, 0.050, 0.012 at
  ripple 0.25 and 0.450, 0.188, 0.060, 0.015 at the run's ripple 0.5. So the small-ripple forecast is up to 0.023 low at the run's size. G5 still passes
  against the larger values.
- Scores redone from the raw records with wider spacing, bootstrap errors and half-sample noise reduction: worst positivity value −2.3 SE, halves of c agree within 0.017.
- The mass-dependent part needs no noise reduction: c(0) − c(m) = 0.528, 0.780, 0.911, 0.991 against J = 0.565, 0.835, 0.953, 0.988.

## Limits

- 1+1 dimensions, where there is no gravity. One free field. Only its two-point function was tested, not interacting fields or higher correlations.
- Networks were averaged with equal weight, not weighted by the field's own vacuum factor. The geometry's own positivity was not tested.
- The kappa(0.5) values quoted in the score file use the bin at zero separation, which leaves out each point with itself; only kappa(1) and later are used here.
- Passing G2 is a limit on violation, not proof. Rough estimate at zero momentum: a state with negative probability, one inverse cell higher in energy,
  would go unseen if it made up less than about half a percent of the signal at 4 cells.
- My EX-GC196 note said that if gate B failed, the good sign would exist only in imaginary time. That was too simple. A local term of this kind is compatible with
  positivity with either sign, so positivity cannot decide it.

## Cost and deviations

About 1.2 core-hours of the 2 approved. Sample numbers (6,000 flat, 4,000 rippled) were not in the LOG row; they were set from the benchmark before any result was seen and are recorded here.
The amendment was committed before its run.

## What follows

The negative term sits in the rule for adding cells. In real time that rule would have to supply a phase. EX-GC194 found that letting neighbouring cells tick in
any order is very restrictive. Next question, on paper: given only the particles' positive part, does any-order ticking fix this extra term, with its sign and
size? In 1+1 dimensions it should. In 3+1 I expect a freedom to remain, and its size would be Newton's constant.

## Sources used

arXiv hep-th/0103237 (sum rule in two dimensions), 2512.22072 (reflection positivity on dynamical lattices, preprint), 1510.06376 (simplicial gravity with special cut-offs).
