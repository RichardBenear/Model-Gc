# Independent review of EX-GC107

Reviewed [4edc109](https://github.com/RichardBenear/Model-Gc/commit/4edc109) against the [plan](../spec/EX-GC107_plan.md), [implementation](../src/exgc107.py), [scorer](../src/exgc107_score.py), and [committed per-flavour records](../results/EX-GC107/records). I independently rebuilt the flavour weights and the combined responses from the records and applied fixed weights across grids. I did not rerun the underlying Dirac–Kähler integration.

**Verdict.** Metric placement still matters after the uniform tensor response is cancelled. The smooth prescription improves the single-flavour body-diagonal ratio but gives the face-diagonal cross polarization a negative spatial coefficient at the sampled momentum. The signed regulator combinations restore positive coefficients in the tested channels. Their proximity to a common light cone depends on the regulator masses and the internal momentum grid. [GC107 results](../results/EX-GC107/EX-GC107_note.md) · [GC106 varying-metric pilot](../results/EX-GC106/varying_metric_pilot_note.md)

## Independent reconstruction

I solved the two linear equations that set the diagonal-traceless and off-diagonal uniform tensor curvatures to zero, with the physical mass 0.5 fixed at unit weight. From each flavour's unsubtracted records I formed $K_d=\sum_r w_r[\Pi_{r,d}(q)-\Pi_r(0)]/q^2$ for the temporal and spatial directions $d$. The table gives $\sqrt{K_{\rm space}/K_{\rm time}}$ when both coefficients are positive. These are Euclidean response ratios.

| Channel at internal grid $12^4$, momentum 0.02 | Single flavour, center / smooth | R1, center / smooth | R2, center / smooth |
|---|---:|---:|---:|
| $[111]$ cross | 0.742 / 0.854 | 1.056 / 1.183 | 1.122 / 1.300 |
| $[110]$ plus | 0.897 / 0.998 | 1.040 / 1.177 | 1.115 / 1.336 |
| $[110]$ cross | 0.537 / negative spatial coefficient | 1.050 / 1.100 | 1.058 / 1.110 |

**Cancellation does not remove the placement dependence.** The uniform tensor response cancels to about $4\times10^{-14}$, while smooth and center ratios still differ by 4.8–19.8%. The R1 difference along $[111]$ remains 11.2% at $16^4$. This rejects the registered prediction that cancellation would eliminate the difference to within 2%. Some part of the original shift could still come from a uniform-response contribution. [Scored output](../results/EX-GC107/EX-GC107_results.json)

**The face-diagonal cross sign limits the smooth prescription.** At the physical mass the single-flavour smooth coefficients along $[110]$ are $K_{\rm time}=+0.01104$ and $K_{\rm space}=-0.01392$. The spatial coefficient is negative at all five tested masses. That establishes a wrong-sign Euclidean secant at the sampled momentum. An explicit small-momentum test and Lorentzian response are needed to determine the limiting sign and whether a growing pole exists. [Per-flavour records](../results/EX-GC107/records)

**The near-luminal center result is grid-sensitive.** With the weights refit at each grid, the R1 $[111]$ center ratio moves from 1.05570 to 1.06874 between $12^4$ and $16^4$, failing the registered 0.1% grid tolerance S1(c). I also held the $12^4$ weights fixed and applied them at $16^4$, keeping the same local subtraction in each secant. This gives 1.07026. Refitting the weights explains little of the observed shift. The center temporal coefficient increases from $6.3910\times10^{-4}$ to $6.8345\times10^{-4}$, and the spatial coefficient from $7.1228\times10^{-4}$ to $7.8063\times10^{-4}$. These are changes of about 7% and 10%. The ratio hides much of the variation in the individual coefficients. Under the frozen protocol the S1 failure limits interpretation of the other scores. [Plan](../spec/EX-GC107_plan.md) · [Scorer](../src/exgc107_score.py)

## What the subtraction does

GC107 cancels two uniform traceless metric curvatures. Along the imposed family $g=\exp(\epsilon h)$ with $\operatorname{tr}h=0$, the cell volume is constant. A covariant vacuum-energy term proportional to volume therefore has zero curvature along that family. The tuned quantities diagnose uniform shear sensitivity of the lattice vacuum. Their cancellation leaves the lapse and trace responses open and cannot by itself determine a change in Newton's $G$. The two curvatures fix the regulator weights by construction, and each set has a negative contribution. The combinations serve as a diagnostic while a physical cancellation mechanism remains open. [GC107 method and limits](../spec/EX-GC107_plan.md)

## Follow-up

Test Y1-style metric placement with the Dirac–Kähler vacuum still generating the metric action. Make the single-flavour $[110]$ cross channel the first gate at several small external momenta. Require positive temporal and spatial coefficients there, then check for improvement along $[111]$ while monitoring the $[110]$ plus channel. Keep R1 as a separate diagnostic, and establish convergence of each coefficient on denser grids before reading the speed ratio. Using extra adjustable flavours to cancel the $q^2$ anisotropy would provide a matched control. The induction question is whether the underlying geometry predicts the common light cone. [Y1–GC106 sampling discussion](../results/EX-GC106/varying_metric_pilot_note.md)
