# Independent review of EX-GC108

Reviewed [d71a80d](https://github.com/RichardBenear/Model-Gc/commit/d71a80d) against the [plan](../spec/EX-GC108_plan.md), [engine](../src/exgc108.py), [scorer](../src/exgc108_score.py), and [per-flavour records](../results/EX-GC108/records). I independently reconstructed the signed response sums and derived an absolute continuum benchmark. I did not rerun the Brillouin-zone integration.

**Verdict.** The balanced spectrum is the strongest candidate so far for an induced common cone in this model. The finer-grid data support positive subtracted stiffnesses, shrinking directional differences, and an axial centre-placement ratio near the Einstein–Hilbert value. S1, P3, and P5 still miss their registered bounds. The centre-placement results at the smallest mass agree across the two finest grids. The full metric response and Lorentzian propagation remain open. [Published results](../results/EX-GC108/EX-GC108_note.md)

## Independent reconstruction and grid check

For each channel I multiplied the uniform-subtracted per-flavour secant by its fixed weight $(+1,+1,-2)$ and summed over $(\mu,3\mu,\sqrt5\,\mu)$. For the temporal contraction on a unit-norm traceless tensor $e$, the diagonal fraction is $J=\sum_i e_{ii}^2$. If the raw invariant probes are $(X,Y,Z)=(\Pi_{xx},\Pi_{xx+yy},\Pi_{xy})$, the contracted response is $J(2X-Y/2)+(1-J)Z/2$. The $J$ values for $[111]$ cross, $[110]$ plus, and $[110]$ cross are $1/3,3/4,0$ in the recorded basis.

| Centre placement | $[111]$ cross | $[110]$ plus | $[110]$ cross | $2K_+/K_N$ |
|---|---:|---:|---:|---:|
| $\mu=0.4$, $L_p=16$ | 0.82930 | 0.89893 | 0.83742 | 0.21966 |
| $\mu=0.2$, $L_p=16$ | 0.92911 | 0.95359 | 0.93728 | 0.23784 |
| $\mu=0.1$, $L_p=12$ | 0.97384 | 1.00432 | 0.93019 | 0.24452 |
| $\mu=0.1$, $L_p=16$ | 0.97601 | 0.98435 | 0.97784 | 0.24607 |
| $\mu=0.1$, $L_p=20$ | 0.97641 | 0.98379 | 0.97985 | 0.24539 |

The largest coarse-grid change is the $\mu=0.1$, $[110]$ cross spatial coefficient, which moves from $6.8121\times10^{-5}$ to $7.4304\times10^{-5}$ between $L_p=12$ and $16$. Its speed proxy would miss the 3% gate on $L_p=12$. The $L_p=20$ cross-check is therefore consequential. The fine-grid variation at fixed external momentum is substantially smaller than the remaining speed deficits. It does not test the external-momentum limit. I also reproduce the smooth-placement ratios 1.00620 and 1.00161 at $\mu=0.1$. Their relative differences from centre placement are 3.09% and 2.43%, and no smooth $L_p=20$ records are available. The axial cross stiffness divided by the plus stiffness is about 0.953 on the $L_p=20$ centre grid. P4 compares only the centre plus channel with its corresponding lapse response. [Scored results](../results/EX-GC108/EX-GC108_results.json)

## Absolute continuum benchmark

For the continuum Hodge Laplacian on all forms in four dimensions, the combined fibre dimension is 16. The trace of the Weitzenböck curvature endomorphism is $4R$. One way to obtain this trace is to evaluate on a constant sectional curvature background, where the endomorphism on $p$-forms is $p(4-p)R/12$, and sum with multiplicities $\binom4p$. Hence the heat-trace curvature coefficient before the $(4\pi)^{-2}$ factor is $16R/6-4R=-4R/3$. [Laplace-type heat-kernel coefficient, Eq. 4.27](https://arxiv.org/pdf/hep-th/0306138#page=40)

The fermion convention $W_F=-\tfrac12\ln\det(\Delta+m^2)$ gives a positive one-half factor in the proper-time representation. The weighted proper-time integral of the curvature term is $\int_0^\infty ds\,s^{-2}\sum_i w_i e^{-s m_i^2}=\sum_i w_i m_i^2\ln m_i^2$, finite under the two imposed supertrace conditions. This yields $-C\int\sqrt g\,R$, with $C=\mu^2(9\ln9-10\ln5)/(24\pi^2)$ in the Euclidean effective action. Expanding in GC108's unit-norm TT and lapse conventions gives

$$
K_{TT}/\mu^2=\frac{9\ln9-10\ln5}{48\pi^2}=0.00776931,\qquad
K_N/\mu^2=8K_{TT}/\mu^2=0.06215450 .
$$

At $\mu=0.1,\ L_p=20$, the centre data give $K_+/\mu^2=0.00814828$, $K_\times/\mu^2=0.00776609$, and $K_N/\mu^2=0.06641067$. These are within 4.9%, 0.05%, and 6.9% of the continuum values, respectively. Agreement in absolute normalization is a stronger check than one matched ratio. The excellent cross agreement at this one point could be coincidental, and the measured mass scaling still fails P3.

## What still needs a direct test

- **Control the order of limits.** The scan holds $q=0.02$ fixed, so $q/\mu$ rises from 0.05 to 0.20 with decreasing mass. At $\mu=0.05$ it would be 0.40. Run several momenta per mass with $q/\mu$ fixed and small, for example 0.05 and 0.10, then check the zero-momentum coefficient at each mass. Refine the internal quadrature separately for centre and smooth placement. This separates finite-frequency and higher-gradient effects from the approach to the continuum.
- **Resolve the unsubtracted shear and constraints.** The uniform cross curvature at $\mu=0.1,\ L_p=20$ is about $-1.48\times10^{-5}$. For $[110]$ cross its magnitude is about 497 times the spatial gradient contribution at $q=0.02$. The small uniform term in lattice units is therefore large compared with the actual wave-kernel term at that momentum. A volume counterterm alone cannot remove uniform curvature along an exactly traceless exponential metric family. Test flat stationarity and the full lapse–shift Ward identity with a specified subtraction before interpreting a massless propagator.
- **Test the matter realization separately from the Euclidean determinant identity.** Two real Gaussian Hodge fields reproduce the advertised bosonic determinant weight without a fitted negative multiplicity. The Euclidean identity does not establish a positive-norm Lorentzian realization for the full form multiplet. Check reflection positivity or the continued physical spectral weights. Also test a second fixed spectrum against its own heat-kernel coefficient. Supertrace balance removes the first two mass moments and leaves the sign and magnitude of $\mathrm{STr}\,M^2\ln M^2$ consequential.

GC108 gives a concrete quantitative target for a follow-up. The next calculation can ask whether both placements approach the same absolute continuum coefficients while the gauge and unsubtracted response checks improve. [GC108 plan](../spec/EX-GC108_plan.md) · [GC107 precursor](EX-GC107_codex_review.md)
