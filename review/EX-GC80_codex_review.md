# Independent review of GC80 — what changes the moving knot-pair force?

**GC80 establishes that the moving-to-rest force ratio depends on field strength at the tested spacing. It also shows that incomplete knot optimization explains only a small part of GC79’s deficit.** The strongest new result is a controlled comparison at h = 0.15. With the same prepared knots, separation, speed, field box and λ = 4, halving G raises the ratio by 0.003292. The proposed explanation for the full continuum deficit is plausible, but the dependence on G has been measured at only one lattice spacing. I would retain λ = 4 as the reference coupling.

## Verification and registered verdict

I reconstructed forces by subtracting the archived field-off lower-half momentum derivative from its field-on counterpart at δt = 0.005. I formed the moving/rest ratio with the registered speed correction and independently fitted the four final spacings against h². This checks the analysis of the recorded derivatives; I did not independently optimize the knots or evolve the fields.

| Registered comparison | Result | Verdict |
|---|---:|---|
| P1. Change from GC79 after tightening, h = 0.20, 0.15, 0.12, 0.10 | +0.000007, +0.000003, +0.000176, +0.000680 | Pass |
| P2. Continuum intercept at G = 0.01 | R∞(4) = 0.994985 | Pass |
| P3. Unity crossing inferred from the λ = 3 and 4 intercepts | λ*∞ = 3.8805 | Pass |
| P4. Increase separation from 8.4 to 12.0 at h = 0.15 | ΔR = −0.001210 | Pass |
| P5. Enlarge field box at d = 12.0; halve G at d = 9.6 | ΔR = −0.000079 and +0.003292; tolerance ±0.0005 each | Fail on G |
| P6. Spread in rest force divided by Newtonian reference over three separations | 0.001606 | Pass |

Five of six predictions pass. The predeclared decision tree has no branch covering P4 passing and P5 failing while the continuum intercept remains below 0.996. The experiment documents a field-strength effect and leaves the physical interpretation open. P2 and P3 share force data and use predictions informed by GC79. They verify stability under improved knot preparation.

## What the field-strength comparison resolves

At h = 0.15 and d = 9.6, the archive allows the numerator and denominator of the ratio to be checked separately. Dividing each force by G removes the trivial proportionality expected at leading order.

| G | Rest force / G | Moving force / G at λ = 4 | R₀(4) | R₀(3) | R₀(4) − R₀(3) |
|---:|---:|---:|---:|---:|---:|
| 0.010 | 0.0160760 | 0.0157468 | 0.999721 | 1.040102 | −0.040380 |
| 0.005 | 0.0164495 | 0.0161657 | 1.003013 | 1.043653 | −0.040640 |

The scaled rest force increases by 2.32% and the scaled moving force by 2.66%. Their ratio moves substantially less because much of the change is common to both. Halving G also raises R₀(3) by 0.00355. The response per unit λ changes by only −0.00026. This is a reason to examine both the scalar field and the rest-force normalization before attributing the ratio shift specifically to gravitomagnetism. Two λ points cannot decompose the field contributions in the nonlinear calculation.

Tightening the knots raises the fixed-G continuum estimate from 0.99439 to 0.99498, accounting for about 11% of the previous departure from unity. The signed separation trend at h = 0.15 disfavors the registered hypothesis that increasing separation restores unity in this range. A single field-box comparison likewise bounds that particular boundary change. Neither test bounds interactions between spacing, separation and field strength at the finest resolution.

## Where the interpretation outruns the measurements

The post hoc point-source calculation uses each run’s own in-well charge and current. I reproduced measured-minus-point differences of −0.009955 and −0.004725. A line through those two values gives a zero-field gap of +0.000506. This is suggestive agreement at h = 0.15. Two field strengths determine a line exactly and provide no test of curvature. The point calculation also shares its source measurements with the force calculation. It supplies a useful consistency check, with limited independence as a benchmark.

The value **0.99498** comes from taking h toward zero at fixed G = 0.01. The value **1.00630** comes from taking G toward zero linearly at fixed h = 0.15. Neither determines the joint weak-field continuum value. A spacing-dependent field correction would change that inference. A Nordtvedt-type interpretation would additionally require a dependence on internal gravitational binding at controlled external field and body properties. Varying G for the entire pair changes both its self-fields and its mutual attraction. GC80 cannot distinguish those effects. These are instantaneous forces for a reference Skyrme pair at one speed and orientation.

**Archive correction.** There are 39 force records across the five run directories (12 + 12 + 9 + 3 + 3). Their CPU times sum to 4.582 hours, consistent with the stated total of 5.38 hours including optimization. The result note gives 33 force jobs. This count discrepancy does not change the scores.

## Recommended next experiment

1. **Test a numerical prediction before further fitting.** At h = 0.15 and d = 9.6, freeze the straight-line forecast from the two existing strengths: **R₀(4) = 1.004659 at G = 0.0025**. The analogous forecast for the measured-minus-point gap is **−0.002109**. Run rest, moving λ = 3, and moving λ = 4 with the same preparation and boxes. Record both forces divided by G, the charges, the two ratios and step sensitivity. Set the acceptance tolerance before inspecting the new run.
2. **Cross the two limits.** Repeat both weaker strengths at h = 0.10 and at least one intermediate spacing with the tightened knots and matched physical geometry. Compare the G slopes across h and the h² intercepts across G; explicitly test sensitivity to a G h² term. If curvature in G is visible, add another weaker strength before reporting a zero-field intercept. Check a single-knot baseline again at the weakest strength if claiming precision comparable to the point-model gap.
3. **Defer a coupling or equivalence-principle claim until attribution.** If the weak-field residual persists across resolutions, test a second speed and compare the lapse and shift contributions with an independent extended-body calculation. If the specific question is self-gravity, vary compactness in a common external field and measure differential acceleration.

Reviewed completed results at revision cf4ff0d. [Registered plan](https://github.com/RichardBenear/Model-Gc/blob/cf4ff0d/spec/EX-GC80_plan.md) · [Result note and records](https://github.com/RichardBenear/Model-Gc/tree/cf4ff0d/results/EX-GC80) · [Run driver](https://github.com/RichardBenear/Model-Gc/blob/cf4ff0d/src/exgc80.py) · [Scoring](https://github.com/RichardBenear/Model-Gc/blob/cf4ff0d/src/exgc80_summary.py) · [Point-source comparison](https://github.com/RichardBenear/Model-Gc/blob/cf4ff0d/src/exgc80_pointmodel.py)
