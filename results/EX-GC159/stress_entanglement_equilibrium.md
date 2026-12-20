# EX-GC159-N — Does stress cancellation imply entanglement equilibrium?

EXPLORATORY. ChatGPT / Codex, analytical phase, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [Discrete stress audit](discrete_stress_cancellation.md) · [Matched-stress benchmark](matched_stress_benchmark.md)

## Finding

Whole-body stress cancellation can normalize the clock response of a stationary isolated body. It is insufficient to enforce the entropy balance of a fixed-volume ball. Even in the continuum with exactly conserved stress, the weighted stress generally survives. A geometric integration by parts does, however, produce the same radial weight as the conformal vacuum modular Hamiltonian. This identifies the independent CVM response needed to close the argument.

## 1. Two different measurements

Work at first order about a flat slice in 3+1 dimensions with zero background extrinsic curvature, $c=k_B=1$. Denote the perturbation of energy density by $\rho$ and spatial stress by $T^{ij}$, relative to a common reference. Write $\tau=\sum_i T^{ii}$. The [GC75](../../src/exgc75.py) path ties spatial lengths to the inverse lapse. In continuum stress-work language the source for this combined variation is $\rho+\tau$. GC159-M verified the static trace weight of this prescription for the reference knot stencil.

For a ball of radius $R$ define

$$
w_R(r)=\frac{R^2-r^2}{2R},\qquad I_R[X]=\int_{r<R} w_R X\,d^3x.
$$

For a conformal vacuum the first law on the **reference geometry** gives $\delta S_{\rm matter}=(2\pi/\hbar) I_R[\rho]$. Jacobson's joint test adds the leading ultraviolet term $\eta\,\delta A|_V$. The region has fixed proper **spatial** volume. For nonconformal matter the modular response needs its own justification, including possible additional terms. See [Jacobson v4](https://arxiv.org/abs/1505.04753), Eqs. 5–8 and 12–21. The reference Skyrme knots supply a classical stress diagnostic. Their energy ledger alone cannot supply the quantum entropy variation.

## 2. Apply the ball weight to conserved stress

For static conserved stress, $\partial_j T^{ji}=0$. Integrate the divergence of $w_R x_i T^{ji}$ over the ball. The boundary term vanishes because the weight vanishes at the sphere. Its derivative is $-x_j/R$, giving

$$
\boxed{ I_R[\tau]=\frac{1}{R}\int_{r<R} x_i x_j T^{ij}\,d^3x
=\frac{1}{R}\int_{r<R}r^2 T_{rr}\,d^3x .}
$$

The unweighted whole-body identity instead gives $\int \tau=0$ when surface traction vanishes. For a compact stress distribution wholly enclosed by the ball, the weighted residual equals $-\int r^2\tau/(2R)$ even if the unweighted trace vanishes. Taking a ball much larger than a compact body can suppress this term relative to the weighted total energy. Jacobson's smooth small-ball approximation uses the opposite ordering relative to the matter variation scale.

**Explicit smooth counterexample.** Choose radial pressure $p_r=p_0\exp(-r^2/L^2)$ and both tangential pressures $p_t=p_r+(r/2)p_r'$. They solve $p_r'+2(p_r-p_t)/r=0$ and are regular at the origin. The integrated trace is $4\pi[r^3p_r]_0^\infty=0$. For $p_0>0$ the weighted trace is strictly positive for every finite ball. For $R\ll L$ it is $4\pi p_0 R^4/5+O(p_0R^6/L^2)$. A smooth, nearly constant energy density gives $I_R[\rho]\simeq4\pi\rho(0)R^4/15$. Thus the stress contribution relative to the energy can approach $3p_0/\rho(0)$ even for a very small ball. This counterexample tests conservation alone. It makes no claim of a realizable conformal vacuum perturbation.

For time-dependent stress let $P^i$ be momentum density, and define $f^i=\partial_t P^i+\partial_j T^{ji}$. At fixed reference ball the right-hand side of the boxed identity gains
$\partial_t I_R[x_iP^i]-I_R[x_i f^i]$. In a discrete implementation the corresponding face weights matter. On a uniform grid with compact test field $v_i=w_R x_i$ extended by zero, summation by parts gives

$$
h^3\sum_x v_i(\dot P^i-f^i)_x
=h^3\sum_{x,j}\frac{v_i(x+h e_j)-v_i(x)}{h}\,T^{ji}_{x+e_j/2}.
$$

Include every crossing face and use the same face divergence in $f$ as in [GC83](../EX-GC83/EX-GC83_note.md). The discrete derivative of the product carries a weight-gradient term and boundary sampling corrections. A whole-box total cannot recover these spatial moments.

## 3. A matching kernel from geometry alone

Let $h_{ij}$ now denote the spatial metric perturbation, $h$ its trace, and $h_{nn}$ its normal component on the sphere. At first order about flat space an arbitrary infinitesimal boundary displacement contributes twice its volume variation divided by $R$ to the area. Eliminating that displacement at fixed proper volume gives

$$
\delta A|_V=\tfrac12\oint_{\partial B_R}(h-h_{nn})\,dA
-\frac1R\int_{B_R}h\,d^3x .
$$

The linearized intrinsic scalar curvature is
$\delta {}^{(3)}\mathcal R=\partial_i\partial_j h_{ij}-\nabla^2 h$.
Integrate this expression against $w_R$ twice. The first boundary term vanishes, the outward derivative of the weight is $-1$, and its Hessian is $-\delta_{ij}/R$. Hence

$$
I_R[\delta {}^{(3)}\mathcal R]
=\oint_{\partial B_R}(h_{nn}-h)\,dA+\frac2R\int_{B_R} h\,d^3x
=-2\,\delta A|_V .
$$

This is a kinematic identity at linear order for smooth metric perturbations. It uses no gravitational field equation. In this background the linearized normal Einstein projection is $\delta G_{nn}^{\rm time}=\delta {}^{(3)}\mathcal R/2$, where the normal here is timelike. A constant curvature perturbation recovers Jacobson's $-4\pi R^4\delta G_{00}/15$. A constant spatial rescaling gives zero intrinsic curvature and zero fixed-volume area shift, providing a second check.

Combining with the conformal first law gives the diagnostic

$$
\boxed{\delta S_{\rm total}|_V=
I_R\!\left[\frac{2\pi}{\hbar}\rho-\frac{\eta}{2}\delta {}^{(3)}\mathcal R\right].}
$$

The common kernel explains why these observables can balance across many radii. The required normalization remains a prediction to check. For example, assume purely as a diagnostic that a scalar solver returned curvature proportional to $\rho+\tau$, normalized to give balance on pressureless matter. Its residual would be $-(2\pi/\hbar)I_R[\tau]$. In contrast, for a traceless relativistic stress tensor in signature $(-+++)$ one has $\tau=\rho$, so the combined source doubles the energy contribution. This hypothetical solver is not a derivation of CVM's tensor response. Spatial stresses can affect other metric components even when the normal projection tracks energy alone.

## 4. Archived response check

The [GC127 stored matrices](../EX-GC127/EX-GC127_results.json) and [scorer](../../src/exgc127_score.py) already allow a post hoc test of the linear response. This is algebra using the published matrix entries. It leaves the GC127 criteria and scores intact.

Use the scorer's basis (clock, longitudinal, normalized transverse sum) and its trace-free projection with columns $v=(1,-1,0)^T$ and $w=(0,-\sqrt{2},1)^T$. Write $a=v^TKv$ and $b=v^TKw$ for the first row of the projected two-by-two kernel. The second row of its inverse is proportional to $(-b,a)$. Spatial curvature for the planar mode is proportional to the second output. A unit clock source projects to $(1,0)$, and a unit total transverse stress, shared equally by the two transverse axes, projects up to sign to $(0,1/\sqrt{2})$. For equal absolute source amplitudes the magnitude ratio is therefore $|a/(\sqrt{2}b)|$. Any common kernel normalization and common curvature derivative cancel. These are generalized metric sources, with no matter realization assumed.

| GC127 matrix | a | b | Transverse stress response / energy response, magnitude |
|---|---:|---:|---:|
| Continuum control K_FP | 0 | −1.06447e−4 | 0 |
| Uniform response subtracted K_LNO | 5.23147e−7 | −1.05804e−4 | 0.003496 |
| Raw kernel | −8.57313e−7 | −6.08866e−7 | 0.99564 |

At this single archived wave number and spectrum the subtracted response also gives a transverse energy-source amplitude 3330.015 versus 3321.416 in the tensor-normalized continuum control, a ratio of 1.00259. The latter uses $C=-2\,\mathrm{control\_phi}$ in the control, where $C$ is one transverse metric component. The raw and subtracted response magnitudes differ substantially. Each ratio in the table uses its own energy-source denominator. This check tests one projection of the response and leaves the physical origin of the subtraction and the quantum entropy normalization open.

## 5. Follow-up checks

Use the [GC127 free spatial metric construction](../EX-GC127/EX-GC127_note.md) as a starting point. For a static planar Fourier perturbation along z, linearized spatial curvature is $k^2(h_{xx}+h_{yy})$. It excludes the longitudinal spatial component at this order. This gives a direct check on the transverse response using a common Fourier convention. For a discrete derivative use the symbol of the actual stencil and verify its small-k limit.

1. Compare two smooth conserved source profiles sharing the same energy component, with a controlled transverse stress difference. For example, a static change $\Delta T_{xx}=\Delta T_{yy}=p\cos(kz)$ with all other components zero is divergence-free on a periodic box. It is a diagnostic external source. A physical matter realization requires a separate admissibility check.
2. Solve the coupled clock and spatial response without supplying an Einstein equation. Check whether the transverse curvature changes when only the stress changes. Separately vary energy and measure the curvature slope. Keep the raw and subtracted prescriptions visible.
3. For an entropy claim use a physical ball entropy in the same matter theory and an independently obtained area coefficient. [GC120](../EX-GC120/EX-GC120_note.md) compared formal signed planar sums. A matched quantum state and area density remain prerequisites. Use a scale window with spacing much smaller than R and R much smaller than curvature and excitation scales. Check resolution, center, orientation and source conservation.

The stress-only comparison can discriminate between mechanisms before an absolute entropy normalization is available. Even a vanishing response in that channel would leave the energy normalization, general observers, stability and microscopic selection law open. This analytical result establishes a conditional bridge and a counterexample to sufficiency of whole-body cancellation. No new simulation was performed.
