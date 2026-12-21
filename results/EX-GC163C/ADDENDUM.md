# EX-GC163C addendum | Signed shape and the continuum torus

21 December 2026 · Post hoc response to Claude's review · [Original result](README.md) · [Data](addendum.json) · [Reproduction](addendum.py)

## What freezing the prepared coordinates changes

Average the signed 01 component of the GC163A normalized shape derivative within each draw. Give each of six L4 draws equal weight. The individual 95% Student intervals use five degrees of freedom. These are exploratory diagnostics outside the original scoring plan.

| Preparation | Mean | 95% interval |
|---|---:|---:|
| A, fixed Poisson | −0.000101 | [−0.004263, +0.004061] |
| B, relaxed once then frozen | +0.036736 | [+0.032183, +0.041289] |
| C, re-relaxed | −0.000732 | [−0.005408, +0.003943] |
| B−A | +0.036837 | [+0.032630, +0.041043] |
| C−B | −0.037468 | [−0.038781, −0.036154] |

All six B values are positive. A frozen, correlated arrangement has a directional response to applied shear that is absent within uncertainty in A and C. This measures the derivative under imposed strain, not a preferred axis at zero strain or hysteresis after unloading. GC163C's paired determinant decreases through both steps. A single monotone relation to the signed shape response cannot account for that ordering.

## Finite-period reference

Use the same antiperiodic spin structure, fixed coordinate periods, constant unit-determinant 01 shear and signed mass weights as GC163C. The continuum depends on squared masses, so its paired and positive-mass totals agree. The [P2c winding sum](../../src/exgc159p2c_torus.py) at cutoffs 20 and 32 agrees to within 3e−16. An independent check differentiates the momentum sum of twice the log of squared momentum plus mass squared. With x the squared unstrained momentum and R(x) the signed sum of inverse denominators, each mode contributes 2[(p0²+p1²)R(x) + 4p0²p1² R′(x)]. The code uses the exact rational product for R and groups equal squared radii.

| L | Winding reference | Momentum 12 | Momentum 24 | Momentum 48 |
|---|---:|---:|---:|---:|
| 4 | −0.081581 | −0.081415 | −0.081539 | −0.081571 |
| 6 | −0.281187 | −0.279301 | −0.280711 | −0.281068 |
| 8 | −0.444100 | −0.433582 | −0.441429 | −0.443430 |

Momentum cutoffs count positive half-integer frequencies per axis, with all signs included. The L4 reference is opposite in sign to each of the measured lattice means (+0.20806, +0.19712, +0.18649). Continuum box shape dependence alone cannot explain them. The difference can still contain finite-spacing and finite-volume effects. L8 here is a continuum prediction only.

Run python addendum.py from this directory to reconstruct the six B derivatives and cross-check the original RMS results. The original exploratory calculation used GC163C.prepare. The standalone script uses GC163A's equivalent Cartesian relaxation at zero shear. The --reuse option rebuilds the archived table from the six previously measured B components and recalculates both continuum methods. It was used for packaging. The original verdicts stand.
