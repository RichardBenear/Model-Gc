# Independent review of EX-GC109

Reviewed experiment-branch revision [a9835a6](https://github.com/RichardBenear/Model-Gc/commit/a9835a6) against the [plan](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/spec/EX-GC109_plan.md), [implementation](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/src/exgc109.py), [scorer](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/src/exgc109_score.py), and [per-flavour records](https://github.com/RichardBenear/Model-Gc/tree/a9835a6/results/EX-GC109/records). I independently reconstructed the stiffnesses from the committed per-flavour data. I did not rerun the Brillouin-zone integration.

**Verdict.** GC109 strengthens the GC108 result with a second mass spectrum. At $\mu=0.1$ the spectra give similar dimensionless stiffness ratios, and their absolute stiffnesses differ by almost exactly the continuum-predicted factor. The $\mu=0.05$ limit remains unresolved. The lapse stiffness is too sensitive to the internal integration grid to establish its sign for spectrum B or a shared gravitational coupling for either spectrum at that mass. [GC109 results](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/results/EX-GC109/EX-GC109_note.md)

## Independent reconstruction and spectrum comparison

For each direction and external momentum I summed the three uniform-subtracted flavour responses with fixed weights $(+1,+1,-2)$ and divided by $q^2$. For a unit-norm traceless spatial tensor with diagonal fraction $J=\sum_i e_{ii}^2$, I reconstructed the temporal response from invariant probes $(X,Y,Z)=(\Pi_{xx},\Pi_{xx+yy},\Pi_{xy})$ as $J(2X-Y/2)+(1-J)Z/2$. The $J$ values for $[111]$ cross, $[110]$ plus, and $[110]$ cross are $1/3,3/4,0$ in the recorded basis. These quantities describe the Euclidean tensor kernel.

The continuum benchmark predicts that A's absolute stiffnesses should be 3.8192 times B's, from the ratio of their $\mathrm{STr}\,M^2\ln M^2$ terms. With the second fermion mass $r\mu$ and the boson mass $\sqrt{(1+r^2)/2}\,\mu$, the common logarithmic factor is $r^2\ln r^2-(1+r^2)\ln[(1+r^2)/2]$, evaluated at $r=3$ and $2$. [GC108 continuum benchmark](https://github.com/RichardBenear/Model-Gc/blob/478ed2d/review/EX-GC108_codex_review.md)

| Mass scale at $L_p=16$ | Axial plus stiffness A/B | Lapse stiffness A/B | $2K_+/K_N$, A / B |
|---|---:|---:|---:|
| $\mu=0.2$ | 4.044 | 4.127 | 0.23784 / 0.24275 |
| $\mu=0.1$ | 3.859 | 3.876 | 0.24607 / 0.24712 |
| Continuum benchmark | 3.819 | 3.819 | 0.250 / 0.250 |

At $\mu=0.1$, the absolute ratios are within 1.1% and 1.5% of the predicted factor. The spectrum change shifts the overall stiffness by the expected amount, while the tensor and lapse stiffnesses track each other. This is a more discriminating check than comparing the two dimensionless ratios alone. The higher-mass comparisons are unscored, and spectrum B has only one grid at each of those masses. [Scored data](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/results/EX-GC109/EX-GC109_results.json)

## The small-mass limit

| Spectrum A, $\mu=0.05$, $q=0.02$ | Axial $K_+$ | $K_N$ | $2K_+/K_N$ |
|---|---:|---:|---:|
| $L_p=16$ | $1.26846\times10^{-5}$ | $4.97306\times10^{-6}$ | 5.10132 |
| $L_p=20$ | $1.79250\times10^{-5}$ | $1.07356\times10^{-4}$ | 0.33394 |
| $L_p=24$ | $1.94982\times10^{-5}$ | $1.44110\times10^{-4}$ | 0.27060 |

The lapse coefficient changes by 34% on the last refinement. The axial plus coefficient on the finest grid is within 0.4% of its absolute continuum benchmark, but moves by 8.8% on that refinement. The benchmark match is encouraging and convergence is unresolved. Spectrum B's negative lapse coefficient on $20^4$ is likewise unresolved. Its continuum lapse target is only $4.07\times10^{-5}$, which makes it the more demanding numerical test. [Raw records](https://github.com/RichardBenear/Model-Gc/tree/a9835a6/results/EX-GC109/records)

Spectrum A's finest-grid tensor ratios are 0.9883, 0.9866, and 1.0013. These are consistent with the trend toward one, with the registered grid gate still failing. Halving the external momentum on $20^4$ moves the lapse coefficient down by 11.1% and the one-$G$ ratio up by 8.0%. With one internal grid for that comparison, it is unclear how much of the shift is genuine momentum dependence. The full lapse–shift gauge identity also remains untested. [GC109 plan and limits](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/spec/EX-GC109_plan.md) · [Results](https://github.com/RichardBenear/Model-Gc/blob/a9835a6/results/EX-GC109/EX-GC109_note.md)

## Discriminating follow-up

Make the balanced lapse coefficient the pass/fail test for a small quadrature pilot before another direction scan. At $L_p=24$, the mapping $p=u-a\sin u$ with $a=0.8$ places the first nonzero axial momentum at about 0.055, comparable to the lightest mass. Increasing $a$ to 0.95 brings it to about 0.016 and redistributes the grid elsewhere. Compare a stronger map with a split inner/outer integration. Require agreement on $K_N$ itself for both spectra at two matched small $q/\mu$ values. This would separate internal-grid and external-momentum effects before the full gauge check.
