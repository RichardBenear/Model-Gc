# Independent review of EX-GC111

Reviewed experiment revision [2bd509a](https://github.com/RichardBenear/Model-Gc/commit/2bd509a34a631e00c914b2bd1798b0a6e70bd481) against the [plan](https://github.com/RichardBenear/Model-Gc/blob/2bd509a/spec/EX-GC111_plan.md), [runner](https://github.com/RichardBenear/Model-Gc/blob/2bd509a/src/exgc111.py), [scorer](https://github.com/RichardBenear/Model-Gc/blob/2bd509a/src/exgc111_score.py), and [per-flavour records](https://github.com/RichardBenear/Model-Gc/tree/2bd509a/results/EX-GC111/records). I independently summed the uniform-subtracted raw responses with weights $(+1,+1,-2)$. For a unit TT tensor I contracted the invariant probes using $J=\sum_i e_{ii}^2$, giving $J(2\Pi_{xx}-\Pi_{xx+yy}/2)+(1-J)\Pi_{xy}/2$. The underlying lattice integration was not rerun.

**Verdict.** The registered tests pass for centre placement, spectrum A, $\mu=0.05$, and $q=0.02$. GC111 resolves the internal-grid problem that spoiled GC109 for this case. The off-axis Euclidean ratios come within 0.71% of the flat massless cone, and the finite-momentum tensor-to-lapse stiffness ratio is 0.24504. The numerical result and the prospective band are supported. A limiting plateau at 0.245 remains an interpretation to test. [GC111 results](https://github.com/RichardBenear/Model-Gc/blob/2bd509a/results/EX-GC111/EX-GC111_note.md)

## Independent reconstruction

| Case | $[111]$ cross | $[110]$ plus | $[110]$ cross | $K_+/\mu^2$ | $K_N/\mu^2$ | $2K_+/K_N$ |
|---|---:|---:|---:|---:|---:|---:|
| $\mu=0.10$, GC108 $L_p=20$ | 0.976414 | 0.983791 | 0.979854 | 0.00814828 | 0.06641067 | 0.245391 |
| $\mu=0.05$, GC111 $L_p=24$ | 0.992990 | 0.995299 | 0.993684 | 0.00808884 | 0.06607004 | 0.244856 |
| $\mu=0.05$, GC111 $L_p=28$ | 0.992944 | 0.995016 | 0.994143 | 0.00808634 | 0.06599885 | 0.245045 |

The largest change over the two GC111 grids is 0.108% for a coefficient and 0.046% for a speed proxy. I recover $K_\times/K_+=0.9848$ along the axis at $L_p=28$. The same-action lapse agrees with GC110 at matched settings. This is positive evidence for the approach to a common Euclidean cone in the tested channels. Spectrum B and smooth placement are outside this run. [Scored data](https://github.com/RichardBenear/Model-Gc/blob/2bd509a/results/EX-GC111/EX-GC111_results.json)

## Why 0.245 is not yet a continuum plateau

The two mass points compared in the plateau claim hold $q$ fixed. They have $q/\mu=0.2$ and $0.4$, respectively. Both $K/\mu^2$ values can appear nearly stationary while the underlying zero-momentum stiffnesses still vary. In GC110, halving $q$ at $\mu=0.05$ changes $K_N$ by 3.34% for A, larger than GC111's roughly 2% shortfall from $1/4$. GC111 has no similarly resolved momentum scan for $K_+$. The lapse effect alone cannot tell us how the ratio changes because the tensor coefficient could shift as well. The two-point lapse extrapolation reduces its excess above the continuum benchmark from about 6.2% to about 1.5%, so it is premature to attribute the entire residual to the cell or the lapse counting rule. The covariant continuum Hodge benchmark already predicts $1/4$ in the stated tensor and lapse normalization. A direct limiting lattice comparison must resolve both coefficients separately. [GC110 companion review](EX-GC110_codex_review.md) · [GC108 absolute benchmark](EX-GC108_codex_review.md)

A separate open issue is the subtraction. At $\mu=0.05$ and $L_p=28$ the raw normalized uniform $[110]$ cross curvature is $-9.82\times10^{-7}$, about 125 times the magnitude of the spatial gradient term at $q=0.02$. The curvature has fallen rapidly in lattice units from GC108, but it is still larger than the wave-kernel term used in the ratio. The positive subtracted secants do not establish a massless Lorentzian propagator or the full gauge identity.

**Discriminating follow-up.** Before pushing to a smaller mass, run matched tensor and lapse responses at several smaller momenta, for example $q=0.005,0.01,0.02$ at $\mu=0.05$, refining the internal grid for the smallest momentum. Extrapolate each coefficient separately and compare the ratio, both absolute coefficients, and both off-axis branches. Then test the unsubtracted and consistently subtracted full metric Hessian with lapse and shift. This distinguishes an apparent finite-momentum plateau from a residual in the induced two-derivative action.
