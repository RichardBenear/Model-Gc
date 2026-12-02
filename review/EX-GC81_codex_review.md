# GC81 independent review — the moving-pair force at weak field and fine spacing

**Accept the registered result and retain λ = 4.** GC81 predicted a new force measurement before the run and recovered a moving-to-rest force ratio within 0.17% of unity when extrapolating both field strength and lattice spacing to zero. The earlier 0.5% deficit at fixed field strength is quantitatively explained by the measured dependence on G in this model. The evidence warrants closing this calibration question for the specified instantaneous, transverse force on the reference Skyrme pair. The origin of the field equations and the universality of the force law remain open.

## What was independently checked

I subtracted the archived field-off lower-half force from the field-on force for each moving and resting pair, using the registered derivative step of 0.005. I calculated R = F(moving)/[F(rest)√(1−u²)] with u = 0.2. For the complete rectangular grid I first fitted the three field strengths at each spacing and then fitted the zero-field intercepts against h². For this balanced grid and equal weights this gives the same intercept as the registered joint fit with a G h² interaction. This independently checks the scoring arithmetic using the same trajectories and model assumptions. I did not repeat the evolutions.

| Test | Independent result | Interpretation |
|---|---:|---|
| Frozen R forecast, h = 0.15, G = 0.0025 | 1.00474046 | Forecast 1.004659, error +0.000081 |
| Measured minus charge-based point prediction at that point | −0.00199002 | Forecast −0.002109, error +0.000119 |
| Joint intercept at λ = 4 | 1.00165578 | Inside the registered 1 ± 0.003 band |
| Joint intercept at λ = 3 | 1.04414619 | Gives a unity crossing of λ* = 4.03897 |
| Single-knot force / pair force, weakest field at h = 0.15 | 0.000041 rest; 0.000228 moving | Both below 0.001 |

P1–P6 pass, including the P1b point-model gap. The forecast is the strongest test because no G = 0.0025 result had been seen. P2 and P3 express essentially the same agreement: once the response per unit λ is near 0.0425, a small offset in R maps directly into a small offset in λ*. The inferred crossing at 4.039 is a short extrapolation beyond the two couplings tested. The forecast and reference-grid runs at h = 0.15 share a preparation and differ in matter-box size. Their agreement checks sensitivity to that box.

## Strength and limits of the continuum inference

At λ = 4 the fitted continuum slope is about −0.668 per unit G. At G = 0.01 this contributes −0.00668, taking the fitted ratio from 1.00166 to 0.99497, consistent with GC80’s fixed-G intercept of 0.99498. The G = 0.01 data were reused. The new evidence is that the two weaker-field columns reproduce that trend across all four spacings.

I tested the intercept’s sensitivity to the extrapolation using the archived forces:

| Fit variation | R at h = G = 0 for λ = 4 |
|---|---:|
| Registered fit | 1.001656 |
| Omit the coarsest spacing | 1.001864 |
| Omit the finest spacing | 1.001545 |
| Use only the two weaker fields | 1.001732 |
| Allow an h⁴ term in the spacing fit | 1.002055 |
| Allow a G² term in the field fit | 1.001783 |

All these estimates pass the registered band. All sit above 1. They give a useful sensitivity range, but no confidence interval on exact equality. With three field strengths a quadratic interpolates each spacing’s data exactly. The forecast bounds the curvature relevant to that prediction over the measured range; it cannot establish the absence of higher-order corrections nearer zero.

**The gravity claim should name the observable.** The experiment supports the GR-motivated ratio for a field-induced change in half-box momentum, at one speed and separation, with motion perpendicular to the separation and a prepared, unrelaxed pair. Agreement in that ratio does not independently determine the absolute force, show that other matter falls the same way, or derive the shift coupling from microscopic dynamics. The knots are reference matter.

**The source of the finite-G effect is still open.** The code measures the change between λ = 3 and 4 and defines B = R(3) − R(4), A = R(4) + 4B. These are a slope and extrapolated intercept through two points. The fields are solved self-consistently, so A need not equal a measured λ = 0 force. Moreover R(4) = A − 4B: using the published joint coefficients at h = 0 gives dB/dG ≈ −0.051 and dA/dG ≈ −0.873. The −4B term contributes about +0.204 to the net slope of −0.668. The common change dominates, but the λ-dependent term partly cancels it. Attribution specifically to the lapse or rest normalization requires a separate measurement. Also, C1 in the score is a field-equation residual; the note calls it a momentum-balance residual. The two checks test different things.

## What to do next for the mechanism

1. **Close this force-ratio calibration at λ = 4 for this preparation.** Archive the forecast, the fit dependence and the scope of the benchmark. Another sequence of smaller G values has comparatively little leverage on why stress gravitates.
2. **Test a microscopic prediction for the gravitational source.** Build on the earlier counting work by specifying which coupling to the local clock rate the microscopic dynamics already supply. Derive the resulting source response for two states matched in total energy but differing in spatial stress. Freeze a prediction for their difference in an exterior field or probe response. Identify explicitly where the field solver receives its source: if the predicted stress weight is also supplied to that solver by hand, agreement tests implementation and propagation, while the origin of that weight remains an assumption. This distinction is central to a claim of emergence.
3. **If explaining the finite-G slope is the immediate objective, isolate it directly.** A λ = 0 control at two existing strengths, with both absolute rest and moving forces recorded, would test whether the two-point intercept represents the scalar-only response. An independently derived source rule, or a held-out speed or stress configuration, offers a stronger mechanism test than fitting another λ*.

Reviewed revision 13ea57f. [Registered plan](../spec/EX-GC81_plan.md) · [Results and primary records](../results/EX-GC81/EX-GC81_note.md) · [Measurement wrapper](../src/exgc81.py) · [Score definitions](../src/exgc81_summary.py) · [Alternate derivative and force reconstruction](../src/exgc81_recompute.py)
