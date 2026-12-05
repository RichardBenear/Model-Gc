# Independent review of EX-GC110

Reviewed [820aba9](https://github.com/RichardBenear/Model-Gc/commit/820aba9) against the [plan](../spec/EX-GC110_plan.md), [runner](../src/exgc110.py), [scorer](../src/exgc110_score.py), and [raw flavour records](../results/EX-GC110/records). I independently summed the uniform-subtracted flavour responses with weights $(+1,+1,-2)$ at each momentum, map, and internal grid. The archived numerical integration was not rerun.

**Verdict.** GC110 resolves the sign and size of the balanced Euclidean lapse response at $\mu=0.05$ and both tested external momenta. It overturns GC109's negative spectrum-B result at $q=0.02$. The finite-momentum dependence is well resolved and is large enough to matter when interpreting the 2% stiffness-ratio discrepancy in GC111. [GC110 results](../results/EX-GC110/EX-GC110_note.md) · [GC109 review](EX-GC109_codex_review.md)

## Convergence at fixed external momentum

| Spectrum | $K_N(0.02)$, $a=0.9$, $L_p=28$ | $K_N(0.02)$, $a=0.9$, $L_p=32$ | $K_N(0.02)$, $a=0.95$, $L_p=32$ |
|---|---:|---:|---:|
| A | $1.6499712\times10^{-4}$ | $1.6502193\times10^{-4}$ | $1.6501067\times10^{-4}$ |
| B | $4.4145700\times10^{-5}$ | $4.4209862\times10^{-5}$ | $4.4130930\times10^{-5}$ |

The last refinement at $a=0.9$ changes A by 0.015% and B by 0.145%. Changing the map at $L_p=32$ moves them by 0.007% and 0.179%, respectively. Both signs are robust across those checks, and the A/B ratio at $a=0.9$ is 3.733, within 2.3% of the continuum ratio 3.819. The observed successive-increment ratios for $a=0.8$ are 0.3644 and 0.4311. The latter misses the registered error-law band. The improved maps demonstrate convergence empirically, while the single-pole error model remains a useful but incomplete guide. The experiment resolves the lapse result from GC109. The tensor and coupled-mode results require separate checks. [Scored results](../results/EX-GC110/EX-GC110_results.json)

## Momentum dependence and the continuum comparison

The fine-grid response is a secant $K_N(q)=[\Pi(q)-\Pi(0)]/q^2$. Halving $q$ lowers it by 3.34% for A and 5.39% for B. These shifts exceed the internal-grid variation. For a diagnostic, assume $K_N(q)=K_N(0)+bq^2+O(q^4)$ and form the two-point intercept $[4K_N(0.01)-K_N(0.02)]/3$. It is an extrapolation with no higher-order error estimate.

| Spectrum, $a=0.9$, $L_p=32$ | $K_N(0.02)$ | $K_N(0.01)$ | Two-point $q=0$ estimate | Continuum benchmark |
|---|---:|---:|---:|---:|
| A | $1.65022\times10^{-4}$ | $1.59508\times10^{-4}$ | $1.57670\times10^{-4}$ | $1.55386\times10^{-4}$ |
| B | $4.42099\times10^{-5}$ | $4.18284\times10^{-5}$ | $4.10346\times10^{-5}$ | $4.06857\times10^{-5}$ |

The intercepts are 1.47% and 0.86% above their absolute continuum targets. The $q=0.02$ secants are 6.2% and 8.7% above. This makes finite momentum a plausible contributor to most of the apparent excess. The observed similarity of $K_N/\mu^2$ between two masses at fixed $q$ is encouraging. A mass-scaling claim should also control $q/\mu$, which doubles when the mass halves at fixed $q$. [GC108 continuum benchmark](EX-GC108_codex_review.md) · [GC111 companion review](EX-GC111_codex_review.md)

**Discriminating follow-up.** Use the validated map and add a third external momentum below 0.01, with an internal-grid check at that momentum. Apply the same momentum sequence to $K_+$ and $K_N$ on common grids, so the derivative-limit ratio can be formed from two independently checked coefficients.
