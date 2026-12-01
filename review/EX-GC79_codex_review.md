# Independent review of GC79 — controlled refinement of the moving knot-pair force

**GC79 overturns the apparent landing at unity in GC78.** With the separation fixed at 9.6, the same midplane weighting and product-rule velocity at all four spacings, the instantaneous moving-to-rest field-force ratio at λ = 4 crosses unity and continues downward. The small single-body baseline, near balance of the two halves and separation scan give credible evidence for a companion-induced attractive field contribution in this reference Skyrme matter model. The study leaves open whether the continuum offset belongs to the shift coupling, the prepared bodies, or the benchmark used for their motion.

## What the records show

I reconstructed each force as the archived field-on derivative minus the field-off derivative on identical matter. I computed the primary ratio as the moving lower-half force divided by its rest counterpart, multiplied by the Lorentz factor at u = 0.2. As a sensitivity check I subtracted the matching single-body force from both numerator and denominator. These checks use the recorded derivatives. I did not rerun the optimizer, force kernel, or field solves.

| Spacing h | Primary R₀(4) | R₀(4) after single-body subtraction | Primary R₀(3) |
|---:|---:|---:|---:|
| 0.20 | 1.003640 | 1.003447 | 1.042691 |
| 0.15 | 0.999718 | 0.999493 | 1.040100 |
| 0.12 | 0.997899 | 0.997668 | 1.038923 |
| 0.10 | 0.996532 | 0.996275 | 1.038119 |
| Registered linear fit in h², evaluated at h = 0 | **0.994391** | **0.994124** | **1.036686** |

**Seven of nine predictions pass.** All measured R₀(4) values satisfy P1's ±0.004 band. The extrapolations miss the tighter registered targets for the unity crossing (P2, λ*∞ = 3.867 versus 4.00 ± 0.05) and force ratio (P3, 0.994391 versus 1.000 ± 0.002). Both outcomes come from the same two force series. P4–P9 pass. In particular, fitting the three rest-pair forces after single-body subtraction at separations 8.0, 9.6 and 11.2 gives a power of −1.9971. Including every pair job in the upper/lower momentum-balance check gives a largest relative mismatch of 0.000032. The separation exponent applies over this interval, at rest and at one spacing. An exponent near −2 establishes the shape of the measured law over that interval; its amplitude there is about 94% of the stated Newtonian reference.

## How much weight to give the extrapolation

The registered h² fit meets the predeclared fit-quality rule. Omitting the finest point gives an intercept of 0.994671; omitting the coarsest gives 0.994125. Explicit single-body subtraction moves the four-point intercept slightly farther below unity. The reported additional h⁴ term moves it by only about 0.0006. Together these make a single anomalous fine-grid point or a residual single-body force poor explanations for the observed trend. The intercept remains a fit to finite spacings, and these sensitivities supply no bound on a systematic error shared across resolutions.

The rising projected gradient of the rest-knot optimizer matters precisely because the knots supply the source stresses. A fixed 300 iterations gives progressively different optimization accuracy. The finest knot stopped at the iteration limit with a reported maximum projected gradient of 7.1 × 10⁻⁵, about 100 times the coarsest value. Comparing force ratios *before and after further optimization at the same h* can measure this bias directly. A raw gradient threshold alone needs a consistent normalization across grid sizes.

The registered decision rule flags the shift sector for investigation. A physical attribution requires an additional step. The run measures the initial force on half of an extended, unrelaxed pair with finite field strength and analytic boundary data. Its rest separation scan does not establish the moving-to-rest target at finite separation. C6 varies the matter box at rest; the field boundary stays at 16.2. A common shift in the moving lapse force, in the rest denominator, or in the velocity preparation relative to a true boost can move the inferred λ*. The fine-grid series is evidence against unity for the specified extrapolation, but cannot identify a unique correction to λ. Retain 4 as the reference for further comparisons.

## One reporting correction

The plan states C2 as relative agreement of the field-induced force to 10⁻⁴ and gives no single-body exemption. Across all 32 records, the two time steps agree within 3.1 × 10⁻⁶ for pairs, while the largest relative difference for a single body is 0.00932. Report C2 as passing for pairs and failing for some near-zero single-body forces under the literal wording. The largest absolute change of a single-body force is only 1.35 × 10⁻⁶ of its matching pair force, so this qualification leaves the baseline and refinement conclusions intact. The full-step cross-check also stays well inside its 10⁻⁴ tolerance for both types of job.

## Recommended next work

1. **Quantify the knot-preparation bias.** Continue the finest rest-knot optimizations from their saved states. At fixed geometry and h, record how the rest stress, rest force, moving force and R₀(4) change under successive tightenings. Once stable at a precision comfortably below the ±0.002 continuum target, repeat the four-point extrapolation. Keeping the old/new results paired at each h will show how much of the deficit the preparation actually explains.
2. **Test the moving-body benchmark.** At a fine spacing with converged knots, measure both moving and rest pair-minus-single forces at the same three separations. Vary the field-box size at the widest separation. If R₀(4) approaches unity with separation while the rest force keeps its inverse-square form, finite extent or preparation becomes a more persuasive explanation. A weaker-field repeat at fixed separation would test finite-field effects independently.
3. **Attribute any surviving residual before fitting a new coupling.** Compare lapse and shift contributions and their velocity dependence with an independent weak-field calculation for these extended moving sources. Repeat at a second speed. A revised λ should predict a held-out force with the same coupling, across preparations.

Reviewed results revision 39c1ba1. [Registered plan](https://github.com/RichardBenear/Model-Gc/blob/39c1ba1/spec/EX-GC79_plan.md) · [Results and run archive](https://github.com/RichardBenear/Model-Gc/tree/39c1ba1/results/EX-GC79) · [Force implementation](https://github.com/RichardBenear/Model-Gc/blob/39c1ba1/src/exgc79.py) · [Scoring](https://github.com/RichardBenear/Model-Gc/blob/39c1ba1/src/exgc79_summary.py)
