# Independent review of GC72 — the low-stress pair-force calibration

**All four registered predictions pass.** The strongest evidence comes from the fine-grid packet of mass 1.2. Its rest stress fraction Π is 0.01792. At λ = 3.7 and 4, the measured-velocity force ratios are 1.00486 and 0.99225. The two measurements straddle unity and give a crossing at **λ* = 3.81565** by linear interpolation. GC72 therefore resolves a below-4 crossing at the lowest stress tested. The value at zero stress still depends on extrapolation.

## Independent scoring

I fitted the archived first packet's transverse momentum difference (pair minus single) to a quadratic in time and used its linear coefficient as F₁. Each ratio uses the matching rest run. I scored the full window as registered and repeated the fits for t ≥ 2. The checks reuse the simulated trajectories and do not constitute a second evolution. At the reviewed revision the repository contains the plan, driver, runner, static measurements and all nine new run records.

| Registered observable | Prediction | Full window | t ≥ 2 |
|---|---:|---:|---:|
| P1. Fine m = 1.2, measured-velocity crossing | 3.81 ± 0.06 | 3.81565 | 3.82717 |
| P2. Base m = 0.45, λ = 4.7, nominal ratio | 0.99880 ± 0.0010 | 0.998795 | 0.998880 |
| P3. Base m = 1.0, λ = 3.9, nominal ratio | 1.00166 ± 0.0010 | 1.001661 | 1.002443 |
| P4. Base m = 1.0, λ = 4, half time step, nominal ratio | 0.99800 ± 0.0010 | 0.998004 | 0.998793 |

P2 and P3 settle GC71's extrapolation concern for the **nominal** crossings. Interpolation against the λ = 4 records yields 4.64575 and 3.94544. The velocity convention matters here. For the heavy base packet even λ = 3.9 gives a measured-velocity ratio of 0.999086, so the corresponding primary-normalization crossing of 3.87493 remains outside the sampled interval. P4 preserves the below-unity sign on halving the time step. Moving the fit window changes the ratio more than halving the step does.

The fine midpoint depths differ from the fine anchor by 0.36% and 0.43%, inside the 2% tolerance. The reused base controls match κ to within 2.3 × 10⁻¹⁶. Independently averaging the free lattice group velocity with packet-energy weights gives 0.19283091 and 0.19486991 for the new fine packets. Across all seven preparations the largest discrepancy from the archived position-space velocity is below 0.00000074. The momentum-space check uses the Gaussian before the finite-box boundary sites are zeroed. The discrepancy is negligible for the registered bands.

## What the intercept means

The m = 1.2 crossing lands close to the pre-run low-stress prediction and well below the plan's competing estimate of about 3.95 or higher at this mass. It survives the alternate window and the nominal normalization (full-window λ* = 3.84070). This is credible evidence against a return close to 4 **by Π ≈ 0.018**. A limit of 4 by itself places no lower bound on the crossing at any particular positive stress. Curvature nearer zero remains possible.

The fine-grid linear fit gives a zero-stress intercept of **3.76948** with measured velocities, **3.77727** with nominal velocity, and **3.78155** with measured velocities in the late window. Three qualifications matter for interpreting those numbers.

- The fine m = 0.8 packet has only one moving λ. Its measured-velocity crossing of 3.90412 borrows a slope interpolated from the other two masses. The three-point fit therefore contains only two independently measured slopes. Window and normalization variations measure specific sensitivities, not a total uncertainty on the intercept.
- Mass changes the stress, the dispersion and the central lattice momentum required to reach the nominal speed. The measured velocity corrects the kinematic normalization, but does not make these different packets identical probes. The fine m = 1.2 slope of −0.04205 is itself appreciably steeper than the fine anchor's −0.02794.
- The operational target R = 1 compares a fitted coordinate-momentum response for extended, freely spreading preparations. Low rest stress makes a dust comparison more plausible. It does not establish the GR value of that observable at the actual separation, field strength and observation time. GC72 alone cannot turn the fitted intercept into a universal gravitational coupling or a measured departure from GR.

## Corrections to the result note

The late-window P3 value of 1.002443 is **inside** the stated band [1.00066, 1.00266]. The note also reports a time-step shift of about 0.000004. The archived full-window values round to 0.998005 at the original step and 0.998004 at half step, so the change is below 0.000001. Both corrections preserve the signs and registered verdicts. The fine and base intercepts differ by about 0.07. Two geometries with different packet sets cannot exclude lattice-spacing dependence or establish a 6% excess in physical shift strength. The reported budget was 6.12 summed job-wall-hours against 2.5 planned. Concurrent job wall times are a proxy for core-hours; a timed pilot on the actual machine would improve future estimates.

## Recommended next work, in order

1. **Compute the independent weak-field GR pair observable.** Match the moving and rest preparations, finite source and probe, separation, momentum definition, single-packet subtraction and time-window estimator. Predict the force ratio at λ = 4 for the existing lowest-stress run before introducing another fitted coupling. This addresses the physical meaning of the observed 0.78% deficit directly.
2. **Measure the fine m = 0.8 slope.** Add a moving run near λ = 3.8 with its existing rest control. It should bracket unity with λ = 4 if the interpolated slope is reliable. Refit the intercept using three independently measured crossings.
3. **Approach low stress by a second route.** At fixed mass, widen the packet while increasing separation and box size to control overlap and boundary effects. Match measured velocities, record width and stress throughout the fit, and bracket each crossing. Compare preparations at similar Π reached by different routes before extrapolating to dust. A weaker-field repeat of the lowest-stress pair would separately test the dependence on field strength.

Reviewed trajectories at f6b40cc and the [result note](../results/EX-GC72/EX-GC72_note.md), scorer and recomputation at 8e16cf9. [Registered plan](../spec/EX-GC72_plan.md) · [Driver](../src/exgc72.py) · [Shared pair evolution](../src/exgc67.py) · [GC72 records](../results/EX-GC72/) · [GC71 controls](../results/EX-GC71/) · [GC68 fine anchor](../results/EX-GC68/)
