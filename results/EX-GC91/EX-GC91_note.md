# EX-GC91 note — two static sources in the Dirac–Kähler sea

2026-12-03 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC91_plan.md) (PI go-ahead 14:03 UTC) | Run: `python src/exgc91.py` (4 workers, cloud), post hoc reading `python src/exgc91_posthoc.py` | 0.63 core-h (cap 2). Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **The registered test mostly failed.**
  - S1 and S2 pass.
  - S3, S4, S5, S7 and S8 fail their frozen tolerances.
  - S6 fails on its "E_N < 0" clause. That clause was a design error. In a periodic box with the mean of N fixed, the N-mediated energy must change sign. It is negative at short range and positive at d ≳ 7.
- **The force is attractive at every separation, under both rules.** F(d) > 0 for d = 4–15, so the probe is always pulled toward the source.
- **What went wrong.** The source charges are strongly nonlinear in the defect strength. The registered prediction extrapolated them linearly to δm → 0, and the charges were still far from that limit even at δm = 0.05 (S4: 30% off).
- **Post hoc (not a re-score).** I rebuilt the prediction at each strength from that strength's actual Hellmann–Feynman charge and the same 90 kernel, still with no fit.
  - It matches the measured N-mediated interaction to within 1.0% (G) and 0.8% (A) at every d for δm = 0.05.
  - The residual shrinks roughly in proportion to δm (max 5.0% / 6.6% at δm = 0.4).
  - So the kernel does predict the interaction once the charges are measured where the sources actually sit. The weak-source extrapolation was the flaw.
- **What this does and does not show.** The vacuum stiffness from 90 correctly predicts an attractive N-mediated coupling between independently charged static sources, in a planar (1D Green function) geometry. That support comes from the post hoc reading, not from the registered criteria.

## Registered scores (frozen, not re-scored)

| | Quantity | Prediction | Rule G | Rule A | Verdict |
|---|---|---|---|---|---|
| S1 | projected gradient | ≤ 1e-10 | 9.7e-11 | 9.3e-11 | pass |
| S2 | mean rate | 1 to 1e-13 | 2.2e-16 | 2.2e-16 | pass |
| S3 | E_N(12) vs E_N(20) | 1e-9 relative | 7.2e-4 | 1.8e-4 | **fail** |
| S4 | q_s/δm at 0.05 vs linear limit | ≤ 2% | 30.4% | (same charges) | **fail** |
| S5 | extrapolated E_N vs E_pred, d = 4–16 | within 2% each d | 2.8–6.6% (20% at d = 6, near the zero crossing) | 1.8–8.9% | **fail** |
| S6 | E_N < 0 and F > 0, d = 4–15 | attractive | F > 0 all d; E_N > 0 for d ≥ 7 | same | **fail** (sign clause badly designed) |
| S7 | F vs kernel force | within 3% | 0.4–9.0% | 1.9–8.4% | **fail** |
| S8 | E_N,A / E_N,G vs kernel ratio | within 2% | 3.4–3.7% (8% at d = 4, 28% at d = 6) | | **fail** |

The kernel ratio Π_G/Π_A predicts an A/G interaction ratio of about 1.966. The measured ratio is 2.03–2.04 away from the zero crossing.

## Measured numbers

**Charges** (total Q = Σ_x q(x), identical under G and A at N = 1):
- Q/δm = −29.48, −13.73, −8.81, −7.00 at δm = 0.4, 0.2, 0.1, 0.05.
- The linear-limit intercept is −2.484. The probe charge is −0.3498.
- Q/δm still moves strongly at the smallest strength, so the first-order (linear) charge is small compared with the higher-order part over this range. The test was never in the weak-source regime the plan assumed.
- With no defect, the charge is zero to 4e-12 (LNO).
- The analytic gradient matches finite differences to 1e-5.

**Interaction per unit source strength, rule G** (registered linear-limit intercept vs E_pred):

| d | intercept | E_pred | rel |
|---|---|---|---|
| 4 | −1.175e-4 | −1.247e-4 | −5.8% |
| 6 | −6.2e-6 | −7.8e-6 | −20% (zero crossing) |
| 8 | 9.45e-5 | 9.00e-5 | +5.1% |
| 12 | 2.301e-4 | 2.206e-4 | +4.3% |
| 16 | 2.750e-4 | 2.642e-4 | +4.1% |

The long-wave (K only) prediction agrees with the full kernel to within 0.7% at every d (largest at d = 6). The stiffness alone is enough at these separations.

**Direct (fixed-N) part.** At δm = 0.05, rule G, per unit δm:

| d | E_dir | E_N |
|---|---|---|
| 4 | −1.97e-2 | −4.0e-4 |
| 8 | −6.2e-4 | +2.1e-4 |
| 12 | −2.2e-5 | +5.8e-4 |
| 16 | +1.4e-5 | +7.0e-4 |

The sea's direct exchange dominates the total interaction at d ≲ 8. The N-mediated part dominates beyond d ≈ 10.

**Force.** F is positive (attractive) at every d = 4–15 under both rules. The smallest is 2.8e-6 (G) and 5.7e-6 (A).

**S3.** E_N(12) and E_N(20) differ by 7e-4 relative, while the kernel prediction differs by only 3e-6. I did not isolate the cause. A likely one is that the defect is not mirror-symmetric: its τ_x = 1 cells reach from x₀ to x₀ + 1. That leaves d ↔ L − d an exact symmetry only at bilinear order, which the 1e-9 tolerance wrongly assumed.

## Post hoc reading (labelled; not a re-score)

`src/exgc91_posthoc.py` reads only the results file. For each δm it rebuilds E_pred from that strength's actual charge profile q_s(x)/δm (the same 90 kernel, the same formula, no fit). It then compares the result with the measured E_N/δm at that strength.

| δm | max |meas/pred − 1|, G | max, A |
|---|---|---|
| 0.4 | 5.0% | 6.6% |
| 0.2 | 2.0% | 2.3% |
| 0.1 | 1.3% | 1.1% |
| 0.05 | 0.97% | 0.76% |

- The residual falls roughly ∝ δm. That is what a cubic-order (source² × probe) correction looks like, so it vanishes in the weak limit for fixed charges.
- At large d the remainder at δm = 0.05 is −0.14% (G) and −0.28% (A).
- Since both rules agree with their own kernels to under 1% at δm = 0.05, the rule dependence of G seen in 90 does show up in a real interaction. A gives about twice G's interaction, as its kernel says.
- This reading was chosen after seeing the data and supports nothing on its own. A registered follow-up would freeze it in advance: predict from the measured charges at each strength, with a criterion on the limit as δm → 0.

## Shared dependencies

The post hoc path reuses the run's charges, the 90 kernel and the same predict() formula. It is a separate analysis of the same raw numbers, not an independent recomputation.

## Limits

Planar static sources (a 1D Green function, not 1/r); static N; DK sea only (no scalars); mass-defect sources, not particles or knots; one mass (0.2); one box (L = 32 × 32²); LNO at vertices assumed; G in lattice units.

Platform: Linux x86_64, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CPU 2284 s (0.63 core-h), wall 608 s.
