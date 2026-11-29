# Independent review of GC71 — does packet stress explain the shift calibration?

GC71 establishes that changing the mass parameter changes the moving-pair response at fixed initial Gaussian width. The registered width-only prediction fails. The packet stress calculation anticipates the direction and much of the magnitude of the change. Identifying gravitational coupling to stress as its cause requires a prediction for the force on the second packet.

## Checks against the trajectories

I independently fitted the transverse momentum histories from all nine archived run records and reconstructed the moving-to-rest force ratios R. I used the registered normalization. This checks the archived evolution and analysis without rerunning the simulation. The inferred coupling λ* is where a straight line through the two moving runs crosses R = 1.

| Mass | R at λ = 4 | R at λ = 4.26 | Slope per unit λ | Inferred λ* | Frozen prediction (±0.06) |
|---:|---:|---:|---:|---:|---:|
| 0.45 | 1.014340 | 1.008566 | −0.02221 | 4.64574 | 4.573 |
| 0.80 | 1.001813 | 0.993191 | −0.03316 | 4.05468 | 4.073 |
| 1.00 | 0.998005 | 0.988501 | −0.03656 | 3.94544 | 3.970 |

Both measured columns show the mass ordering directly. At λ = 4, the light packet is 1.43% above unity and the heavy packet is 0.20% below. Only the middle mass brackets unity. For the light packet the inferred crossing lies 0.386 beyond the last simulated λ, farther than the entire 0.26 interval used to estimate its slope. The reported late-window fits preserve the ordering but cannot check curvature in λ.

**Registered verdict.** P2 and P3 pass. P1 misses its central prediction by 0.073, about 0.013 beyond tolerance. P4, the common-slope prediction, fails at every mass. The residual offset spans about 0.097 against the registered limit of 0.08. The alternate common-slope calculation gives 4.510 for P1, still below the lower bound of 4.513. The result note's statement that P1 “would then pass” is a wording error. Midpoint depth matching to 0.3% and continuum quadrature convergence support their respective calculations. Neither check bounds systematic error in the small heavy-packet force difference.

## Interpretation for emergent gravity

The continuum calculation evaluates a free Gaussian packet's energy E, longitudinal momentum J, and integrated energy plus spatial stress trace Q. With v = J/E, its proposed crossing simplifies to 4(Q/E)/(1+v²). This quantity can be computed before the lattice runs, so the agreement at two held-out masses carries weight. The step that identifies it with a two-packet force crossing comes from the empirical GC69 relation. A source integral alone supplies neither the metric across an extended probe nor the transverse momentum it accumulates during the fitted interval. The quoted force residual at λ = 4 also uses the lattice's fitted slope and equals its magnitude times the negative crossing offset. It supplies no independent check of the proposed GR force.

Fixing the Gaussian envelope width rules out the registered size-only explanation. Mass also changes velocity, dispersion and the force response per unit shift coupling. The lattice energy velocities are 0.171, 0.185 and 0.187, while the registered force normalization uses nominal speed 0.2. As a sensitivity check, multiplying each registered R by sqrt(1−0.2²)/sqrt(1−v_E²) moves the inferred crossings to 4.392, 3.961 and 3.875. The ordering survives, but the light-to-heavy span shrinks from 0.700 to 0.517. This substitution changes only the normalization. It illustrates the scale of the velocity convention's effect and leaves the registered scores intact.

GC71 supplies a quantitative target for an independent weak-field calculation. Inferring a universal shift coupling near 3.77, interpreting the residual as excess gravitational strength, or discarding unity as a target for consistently boosted preparations would be premature.

## Priorities

1. **Predict the pair force independently.** Use conserved continuum stress-energy for the specified free packets, solve the linearized Einstein equations with stated boundary and initial conditions, and compute the probe's transverse momentum over the lattice fit window. Match the moving and rest preparations, separation, subtraction and velocity convention. Freeze predictions for all three masses before comparing with the lattice at λ = 4. This comparison can proceed without importing a measured lattice slope.
2. **Measure the two unbracketed crossings.** Add a light-mass run near λ = 4.70 and a heavy-mass run near 3.90 with matching controls. Compare local slopes with the published two-point slopes and test whether curvature changes the P1 verdict. Recheck the small heavy-mass sign under time-step and volume variation.
3. **Separate stress from preparation.** Match the measured velocities across masses and record packet widths and stress traces throughout the force fit. Include a lower-stress, wider packet with separation and box size increased to control overlap and boundary effects. This tests whether stress still tracks the residual when kinematics and proximity are controlled.

Reviewed revision bac2a90. [Registered plan](../spec/EX-GC71_plan.md) · [Run driver](../src/exgc71.py) · [Scoring](../src/exgc71_summary.py) · [Recomputation](../src/exgc71_recompute.py) · [Results](../results/EX-GC71/EX-GC71_note.md)
