# EX-GC159-P12 — Does a massive excitation at rest deform the connections?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P7 operators](../P7/README.md) · [P11 feedback](../P11/README.md) · [Earlier counted gaps](../counted_gap_response.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** A massive scalar with zero spatial momentum has a nonzero response through its fourth-direction correlation length. With an occupied mode allowed to readjust, there is a finite-volume regime where flat geometry is unstable and a lower-energy nonuniform equilibrium must exist. Concentration on one site is energetically competitive. There is no demonstration of an extended gravitational field, a physical time direction or a universal coupling.

## 1. The field and the state are different tests

Use P7 strengths $(e^v,e^v,e^v,e^{-3v})$ on uniform links. Their product is one and all spatial axes are equivalent. For a held scalar profile the derivative of its Euclidean action at zero is the sum of the three spatial squared differences minus three times the fourth squared difference. Equal squared differences in all four directions cancel. A constant field with positive mass action has zero derivative. On a periodic graph the massive free equation itself permits only the zero constant solution. A nonzero held constant is a control, not a free particle at rest.

Choose the fourth axis for Euclidean transfer and take it infinite, with periodic finite space. A rest excitation is defined by the decay of a zero-spatial-momentum two-point function. This choice supplies a clock for comparison. The graph does not select a time direction. For a massive scalar the positive one-step Gaussian kernel has temporal factor proportional to $\exp[-e^{-6v}(\phi'-\phi)^2/2]$ with half of the spatial and mass action on each side. Equivalently, solving the discrete inverse-propagator recurrence away from the insertion gives a decaying factor $e^{-E|j_4|}$. The gap E is in inverse fourth steps. We do not insert an oscillating real field into a Euclidean action.

## 2. Rest response and independent checks

Let $p_*^2=4\sum_{i=1}^3\sin^2(p_i/2)$. The P7 scalar inverse propagator at fourth momentum $iE$ gives

$$
4\sinh^2(E/2)=e^{6v}(\mu^2+e^{2v}p_*^2),\qquad
\partial_v E=2\tanh(E/2)\left(3+\frac{e^{2v}p_*^2}{\mu^2+e^{2v}p_*^2}\right).
$$

At rest $E=2\,\mathrm{asinh}(\mu e^{3v}/2)$ and $\partial_v E=6\tanh(E/2)>0$. Increasing v raises the gap. Downhill feedback favours lower v where the excitation is concentrated. Energy measured per inferred proper fourth length is $E/e^{3v}$, approaching the unchanged mass in the small-gap limit. This distinction matters for what a local clock could detect.

For P7's Wilson spinor at spatial rest the decaying branch satisfies $m+e^{-3v}(1-e^E)=0$ from the fourth gamma eigenvalue +1. Hence $E_f=\log(1+m e^{3v})$ and $\partial_v E_f=3(1-e^{-E_f})$. This is a pole check only. Match the two gaps E at zero strain by choosing $\mu=2\sinh(E/2)$ and $m=e^E-1$. Using the same step convention, define $q=(\partial_v E)/(3E)$.

| Matched gap | Scalar q | Wilson q |
|---:|---:|---:|
| 0.1 | 0.99917 | 0.95163 |
| 0.5 | 0.97967 | 0.78694 |
| 1 | 0.92423 | 0.63212 |

Both approach one for small gaps. Exact universality at finite spacing fails. At the same scalar gap a massless moving mode has 4/3 of the massive rest derivative. Equal energy does not remove stress dependence. This differs from the earlier counted-gap study's spatial scaling. A small uniform strain is a diagnostic direction only, excluded from mean-conserving feedback.

## 3. Local coupling and what has to be assumed

Let v vary in space and be constant along the transfer direction. Use spatial edge amplitudes $\exp[(v_i+v_j)/2]$ and temporal amplitudes $e^{-3v_i}$. This symmetric interpolation is an extra choice. The sum of log amplitudes vanishes globally and the product using the geometric mean of the two incident links per axis has log $-(Lv)_i/4$, with L the positive spatial unit-link Laplacian. Thus count stays exact, but this local link-product diagnostic need not be one in a varying field. P7 scalar kinetic closure holds. For the unmodified spinor, opposite spatial link amplitudes generally differ and constant-spinor closure fails in general. A shared inhomogeneous connection remains open.

For the scalar set $H=\mu^2 I+L_{\rm weighted}$ with spatial conductances $e^{v_i+v_j}$ and $B_{ii}=e^{-6v_i}$. Then

$$
H f=\lambda B f,\qquad f^T B f=1,\qquad E(\lambda)=2\,\mathrm{asinh}(\sqrt\lambda/2).
$$

This follows by separating the fourth-step recurrence. For the lowest mode, differentiation gives

$$
\partial_i E=\frac{\sum_{j\sim i} e^{v_i+v_j}(f_i-f_j)^2+6\lambda e^{-6v_i}f_i^2}
{\sqrt{\lambda(4+\lambda)}} .
$$

All links including parallel wrapping edges count. The second term survives at rest. On a flat box the lowest mode is uniform, so its derivative is the same everywhere. **There is no initial exchange from a perfectly uniform state.** A localized response requires inhomogeneity or an instability.

Assume one occupied lowest scalar mode follows the geometry adiabatically. Use its excitation energy above the vacuum at each geometry, with the separate vacuum cost $K v^TLv/2$ from P11 Model B. The total is $\mathcal F=K v^TLv/2+E_{\min}(v)$ and the postulated exchange is $\dot v=-L\nabla\mathcal F$ at zero mean. The gap omits the full vacuum determinant. Choice of occupation, separation of time scales, vacuum stiffness K and dissipative dynamics are inputs. The occupation must persist. No external spatial profile is held fixed.

## 4. Flat-state stability

On an n by n by n periodic box of V sites take $v=\epsilon h$, with mean-zero $Lh=\ell h$, $\langle h^2\rangle=1$. At zero the scalar eigenvector is constant. The spatial kinetic energy kills constants at every v. Expanding B gives $1-6\epsilon h+18\epsilon^2 h^2$. The first-order mode correction relative to the constant is $-6\mu^2h/\ell$. Averaging the second-order eigen-equation gives

$$
\lambda_{\min}=\mu^2-\epsilon^2(18\mu^2+36\mu^4/\ell)+O(\epsilon^3).
$$

The first term in parentheses comes from the temporal weight and the second from rearrangement of the scalar. The uniform solution is unstable in that direction if

$$
K<K_c(\ell)=\frac{2(18\mu^2+36\mu^4/\ell)}{V\ell\sqrt{\mu^2(4+\mu^2)}} .
$$

The longest available wavelength goes unstable first. Above its threshold all mean-zero directions are linearly stable. Equality needs higher orders. For $\mu=1$ the largest thresholds at n = 2, 4, 8, 16, 32 are 0.37734, 0.12578, 0.11848, 0.18250, 0.33908. No measured CVM stiffness selects a side. With the occupied mode removed, the positive vacuum cost returns the system to flatness.

For each finite connected box and K positive the vacuum cost grows without bound on the mean-zero subspace and the gap is positive and continuous. A global minimum exists. Below threshold it must be nonuniform. This proves an energetic possibility without assuming the shape of the minimum, its uniqueness or a dynamical route from exact symmetry.

## 5. A check that exposes a false stable solution

Choose the illustrative values $n=2,\mu=1,K=1/4$, below threshold. Count both wrapping links per axis. Let four sites have v=a and the opposite plane v=−a. In this subspace the lowest mode is constant within each plane. The diagonal of H in the two-plane problem is 3 and the off-diagonal is −2. Thus

$$
b=3\cosh(6a),\quad \lambda=5/(b+\sqrt{b^2-5}),\quad
\mathcal F=4a^2+E(\lambda).
$$

Flat energy is 0.962424. The positive stationary point is $a=0.218820$, with energy 0.838853 and positive second derivative 10.84 along a. Reproduce by bisecting $8a-18\lambda\sinh(6a)/[\sqrt{b^2-5}\sqrt{\lambda(4+\lambda)}]$ on [0.0001,1] for 60 steps.

**Transverse check.** Split the negative plane into two rows with v equal to $-a\pm d$. Keep the old mode with relative amplitudes $1,r$ on the original planes, $r=(3-\lambda e^{-6a})/2$. Its Rayleigh quotient gives an upper bound on the new lowest eigenvalue,

$$
\lambda_{\rm trial}=\frac{1+r^2+2(1-r)^2\cosh d}{e^{-6a}+r^2e^{6a}\cosh(6d)} .
$$

The vacuum cost becomes $4a^2+3d^2$. At d=0.01 the total upper bound is 0.838611, already lower. The quadratic coefficient of the bound is about −2.42. The plane solution is a saddle even before allowing the mode to readjust.

**Concentration control.** Set one site to −0.6 and the other seven to $0.6/7$. A scalar trial vector on that site gives $\lambda_{\rm trial}=(1+6e^{-6(0.6)/7})e^{-6(0.6)}$. Adding $3K(8(0.6)/7)^2$ to its gap gives an upper bound of 0.704877. This does not prove the minimizing shape is a single site. It shows why microscopic concentration must be checked before interpreting a lower energy as a smooth gravitational field.

## 6. Decision

**Next test.** Compare extended and concentrated trial states on increasing three-dimensional boxes with a fixed physical scale convention. Track the fraction of the normalized mode on the most occupied site, the width in steps, the exterior profile and sensitivity to spatial edge interpolation. A robust extended state should resolve many events and remain small compared with the box. A one-site minimum or a box-sized mode would fail that test. Establish whether the local volume and spinor closure issues can be repaired independently of any fit.

No Einstein equation, entropy balance, G or fitted area term entered. This is a Euclidean transfer and variational screen. No lattice evolution or stochastic simulation ran. Earlier verdicts stand and closure remains with the PI.
