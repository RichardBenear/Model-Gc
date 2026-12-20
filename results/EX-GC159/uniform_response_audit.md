# EX-GC159-P1 — What removes a uniform shape cost?

2026-12-19 · CVM · Exploratory analytical result · ChatGPT / Codex · 0 simulation core-hours

[Plan](../../spec/EX-GC159P_plan.md) · [Previous normalization check](entropy_curvature_normalization.md)

**Decision.** Counting alone fails the sufficiency test. A statistically invariant event distribution and an intrinsic spinor rule can remove the bulk mean shape cost under explicit conditions. They do not force cancellation in a given finite sample. Keep the raw control and retain LNO as an explicit prescription wherever it was used. There is no derivation here of the full GC127 response or of entropy equilibrium.

| Claim | Required ingredients | P1 verdict |
|---|---|---|
| Count fixes shape energy | Only fixed proper volume and count | False by counterexample |
| Vanishing mean bulk cost | Measure mapped to the flat law, intrinsic operator and shape-independent bulk limit | Conditional identity for each mass |
| Vanishing mean bulk Hessian | In addition, control of the order of strain and volume limits | Conditional, finite-box data insufficient |
| Tensor tests predict clock cost | Smooth isotropic bulk quadratic form with no distinguished direction | Yes at zero momentum only |
| One sample resolves curvature without subtraction | Fluctuations small compared with the signal on the actual scale | Unestablished. Archived raw scatter is substantial. |

## 1. Two shape changes at exactly fixed volume

Put $g(e)=\exp(eH)$ in a flat Euclidean reference frame. Compare the unit-norm clock strain $H_c=\mathrm{diag}(-3,1,1,1)/\sqrt{12}$ and shear $H_s=(E_{12}+E_{21})/\sqrt2$. Both give $\det g=1$ identically. In either case,

$$
\left.\frac{d^2 W}{de^2}\right|_0=D^2W[H,H]+DW[H^2].
$$

For $W=\lambda\int\sqrt{\det g}$ these terms are $-\lambda V/2$ and $+\lambda V/2$. A linear metric path alone would create a spurious cost.

Now give every cell a remembered reference metric $b=I$. The allowed counting-compatible energy $W_b=(\kappa/2)\sum_{i=1}^N \mathrm{tr}\big((\log(b^{-1}g))^2\big)$, where the trace is taken **after squaring the matrix**, gives $W_b''/V=\kappa N/V$ in both channels. Event count and volume are unchanged. The added reference shape explains why this example is excluded by a stronger intrinsic rule. Even a rotationally isotropic reference can resist shear. [GC128](../EX-GC128/EX-GC128_note.md) gives practical examples with a regular lattice and regular ticks.

## 2. Where cancellation can come from

Let $A=g^{1/2}$ and map $y=Ax$. A cube with periodic identification lattice $\Lambda=L\mathbb Z^4$ becomes a torus with periods $A\Lambda$. Since $\det A=1$, the joint point volume element is unchanged. Conditional on N, independent uniform points push forward to independent uniform points. Mixing over Poisson counts with mean equal to the volume preserves this statement.

For an intrinsic construction, geodesic lengths, orthonormal directions, Voronoi volumes and facet areas map to the flat construction on the new torus. Rebuild the stars, including any changes of neighbours. For constant g choose a constant vielbein A. Transport is flat, or related by consistent site spin rotations. Carry spin signs with the cycles. The massive Dirac matrices are identical up to basis change, so their absolute determinants agree. Any extra integration measure must obey the same change of variables. For $W_m=\log|\det D_m|$ this gives

$$
\mathbb E_\Lambda W_m(g,X)=\mathbb E_{A\Lambda} W_m(I,Y).
$$

The equality compares **different periods**. A physical squeeze of a fixed torus is distinct from a relabelling of the same torus. Winding paths can detect the periods. Even the sign of finite-size curvature in shape space is unrestricted by this argument.

If the expected density has a common thermodynamic limit for bounded aspect ratios, the limit is independent of e. Sufficient conditions would include integrable local log-determinant contributions with uniformly negligible long-range tails and no persistent boundary dependence. They require checks for near-zero modes, rare cells and regulator effects. At fixed nonzero strain the centered density difference then tends to zero. To take the Hessian first requires extra control, for example uniform convergence of the second derivatives near zero. A topology change of probability proportional to strain can matter after division by strain squared. A frozen graph differentiation misses such terms.

This is an average of log determinants. The log of the averaged determinant requires separate moment and bulk control. A single large sample also needs self-averaging. No Pauli–Villars cancellation is needed for the change of variables itself.

**Point laws.** A coordinate exclusion sphere becomes an ellipsoid, so the flat law is lost. For a proper-distance hard core at fixed N the normalized density is proportional to $\prod_{i<j}1[d_g(x_i,x_j)>r_c]/Z_g$. Both the integral and $Z_g$ transform to the new domain. Differentiating an expectation must include the moving exclusion surface and normalization. A sequential packing algorithm has its own conditional acceptance factors. A finite deterministic relaxation must commute with the transformation at every step to inherit the same proof.

**Clock versus shear.** Full bulk rotation invariance gives the quadratic form $\alpha(\mathrm{tr}H)^2+\beta\,\mathrm{tr}(H^2)$. Both normalized probes therefore measure the same $\beta$. The change of variables above can force $\beta=0$. Rotations alone cannot. A finite cubic box can distinguish diagonal and off-diagonal strains. A preferred time axis can split them even in the bulk. A wavevector permits additional tensor structures and a nonlocal rule may have a discontinuous small-momentum limit. No finite-wave clock result follows from this identity.

## 3. Audit of the actual spinor implementation

The [operator](../../src/exgc137b.py) uses cell volumes for mass, facet weights, frame directions, a Wilson term and spin transport. The [fast geometry](../../src/exgc147.py) uses equal antiperiodic signs on all four cycles and rebuilds stars flagged for possible connectivity changes. There is no explicit special clock axis in this constant-metric operator. The finite coordinate search, periodic images, star completeness, facet updates, spin-lift signs and numerical trace probes require independent checks. The [GC147 Stage 0 note](../EX-GC147/EX-GC147_stage0_note.md) reports a smooth-frame pass, rough-frame failure and failed estimator and continuum gates. A constant frame suffices for the paper identity. [GC141](../EX-GC141/EX-GC141_note.md) validates paired coordinate changes within reported precision, a different test.

### A specific problem in GC151 relaxed points

The [production driver](../../src/exgc151_run.py) calls [relax](../../src/exgc151.py) afresh at each metric. The [log map](../../src/exgc139.py) returns a coordinate tangent vector $v$. The routine forms $g v$ to differentiate distance, then adds the resulting force components directly to the position. The derivative is a covector. The update treats it as a vector using the coordinate identity. For a scalar pair energy E and $y=Ax$,

$$
\nabla_x E=A^T\nabla_y E,\qquad
\Delta y=-\eta AA^T\nabla_y E.
$$

The desired flat update is $-\eta\nabla_y E$. For two close points with $g=\mathrm{diag}(e^s,e^{-s},1,1)$ the same physical repulsion along the first or second axis is multiplied by $e^s$ or $e^{-s}$. At $s=\log 2$ this gives twice or half the intended step. This local example needs no boundaries, determinant or randomness. The discrepancy also occurs infinitesimally.

A candidate repair is $\Delta x=-\eta g^{-1}\nabla_x E$ for constant g, with a geodesic update for general coordinates. Proper neighbour coverage and closest periodic images must also agree. Exact convergence to a common stationary point might erase the step difference. The archived 150-step procedure has no such guarantee. This identifies a flaw in the symmetry argument for **R only**. It does not establish the cause of its score or affect the fixed Poisson and hard-core branches. No production code or prior verdict changed.

## 4. What a single sample sees

Even a completely intrinsic pair functional provides a counterexample to exact sample cancellation. Take $W=\sum_{i<j}\phi(d_g^2)$ with smooth compact support below half the shortest period throughout the strain interval. At fixed N the mean is $\binom N2 V^{-1}\int_{\mathbb R^4}\phi(|y|^2)d^4y$, exactly shape independent. For a separation $z$ the second derivative is

$$
u(z)=\phi''(|z|^2)(z^THz)^2+\phi'(|z|^2)z^TH^2z.
$$

This generally differs from zero for one pair. Its integral vanishes. Distinct pair terms have zero covariance even when they share one point, by conditioning on that point and using translation invariance. Hence

$$
\mathrm{Var}(W''/V)=\binom N2 V^{-3}\int u(z)^2\,d^4z.
$$

At fixed density the standard deviation scales as $L^{-2}$ in four dimensions. It decreases relative to a fixed nonzero physical wave signal, but a lowest-mode $k^2$ signal with $k=2\pi/L$ falls just as fast. This exact example demonstrates a possible obstacle. It does not predict the spinor variance or rule out extra cancellations in its physical observables.

## 5. Archive check on raw shear

I reconstructed the uniform channel from [GC147 Stage 0 records](../EX-GC147/stage0/records), [Stage 1 records](../EX-GC147/stage1/records) and [GC151 records](../EX-GC151/records). These are unit-density 4D periodic cubes of side L, antiperiodic spinors, uniform off-diagonal strain in axes 0 and 1. The generator has squared norm **2**. Divide by two before comparing to unit-norm strains. The diagonal block entries are $\sqrt{1+e^2}$, equal to the exponential path through second order. Step 0.001. Masses (0.3, 0.6, 0.9, 1.2) and weights (1, −2, 9/7, −2/7) differ from GC159-O. Values are total log-determinant responses in the archive sign convention, without a uniform subtraction.

| Source and L | Samples | Uniform mean ± SE | Sample SD | SD / volume | SD / $L^2$ |
|---|---:|---:|---:|---:|---:|
| GC147 4 | 9 | −0.096 ± 0.047 | 0.141 | 0.000551 | 0.00882 |
| GC147 5 | 7 | −0.294 ± 0.240 | 0.635 | 0.001016 | 0.02539 |
| GC147 6 | 6 | −0.723 ± 0.336 | 0.823 | 0.000635 | 0.02286 |
| GC147 8 | 8 | −1.030 ± 0.374 | 1.057 | 0.000258 | 0.01651 |
| GC151 8 Poisson | 4 | +0.513 ± 0.762 | 1.524 | 0.000372 | 0.02381 |

Reproduction from contiguous zero-based seeds follows [Stage 0](../../src/exgc147_run.py), [Stage 1](../../src/exgc147_s1_run.py) and [GC151](../../src/exgc151_run.py). Use out.exact.uni at 4 and 5, mean of out.reps[].uni at 6 and 8 for GC147 and out.Pi.uni for GC151. Use sample SD with denominator n−1 and SE = SD divided by the square root of n. All 34 reference incomplete counts were zero. This does not certify all strained stars. The [GC151 scores](../EX-GC151/scores.json) also give hard core 15.970 ± 0.383 (6) and relaxed −1.511 ± 1.343 (6) at L=8.

GC147 has three trace estimates per sample. Taking the square root of the mean within-sample variance divided by three gives estimated probe errors of 0.032, 0.052, 0.071 and 0.141 respectively. At L=8 removing that estimated variance in quadrature gives 1.047 versus 1.057 observed SD. Probe noise alone looks insufficient to explain the scatter. This diagnostic assumes independent unbiased repetitions and cannot remove systematic geometry errors. GC151 has one probe set per sample.

For the same eight [GC147 Stage 1](../EX-GC147/EX-GC147_stage1_note.md) realizations the raw first-mode cosine plus sine response has SD **1.009**. Subtracting each sample's uniform response reduces this to **0.0564**, a factor of about 18. The shared fluctuation is real in the archived readout. Subtraction removes it by construction. That is why a quiet subtracted result cannot demonstrate a quiet raw substrate. The different L=8 means and small cohorts preclude a reliable exponent or zero-intercept claim. At L=8 the lowest wavenumber is 0.785 versus the lightest mass 0.3, outside the desired long-wave regime.

## 6. Decision for the next step

Do not spend a large production budget yet. First propose a limited paired geometry test. Map identical points and torus periods together, compare the original and metric-raised relaxation steps against flat coordinates after one step and after 150, and check proper neighbour lists and spinor operators. This is a code covariance check, distinct from changing the physical torus. Retain untouched Poisson points as the primary baseline. If the check passes, a separate fixed-period pilot should compare raw unit clock and shear responses with repeated probes, two strain sizes and increasing volumes. Measure covariance with the raw ripple and test whether a physically justified observable suppresses common fluctuations without inserting a reference subtraction.

The archives do not provide the required matched clock matrix or a resolved long-wave window. P2 requires separate approval and a cap. No simulation, new model, entropy maximization, Einstein equation or fitted G was used. The result concerns four-volume and leaves the physical spatial-ball entropy problem open.
