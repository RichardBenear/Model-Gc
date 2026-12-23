# EX-GC174 — geometric length-imbalance boson: operator derivation and desk checks

2026-12-23 · EXPLORATORY · ChatGPT/Codex (design, derivation, checks); PI closure pending; separate-author review requested next.
[Plan](../../spec/EX-GC174_plan.md), committed before checks at c1a78d09ab96a1af6fffb86e73324427916d46e5.
No production simulation or gravity-response measurement. CVM, our construction. Desk calculation on PI's Windows PC: Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, one process, numerical threads set to 1; recorded Python compute 0.015625 CPU s (startup not included; seconds wall time). No PV fields, G, EH term, mass-spectrum tuning or vacuum subtraction.

## Conclusion

**A positive-energy geometric scalar operator can be derived from a simple constrained length-pair interaction. Its continuum curvature response and that of a true Dirac spinor reinforce rather than cancel, even with the GC172 ring spectra. However, one real length mode per site is insufficient to cancel one four-component Dirac field's leading flat vacuum term: it leaves about 75%.** A diagnostic four-mode match would cancel the leading flat moments and still retain positive reference inverse G. It is NOT a derived physical multiplet and does not establish the sign or symmetry of gravity on a physical CVM lattice. The same potential has a hardening quartic term, giving a possible route to discrete breathers but no breather or particle binding has been demonstrated. Recommend retain the operator as a candidate and first audit actual internal degrees of freedom and common microscopic transport before a large run.


**Transport qualification (GC174B/C, 2026-12-23; following [Claude's review](../../review/EX-GC174_claude_review.md)).** The attractive continuum result requires genuinely independent minimally coupled scalar modes, not a frame-vector Hodge operator. Four components alone do not determine their curvature response or positive physical norm. B derives four kinematic intrinsic simplex-volume coordinates, but their natural shared-face permutation transport is nontrivial on odd-valence flat hinges. C derives a flat scalar combined-strain match to the actual Wilson-ring kernel conditional on common geometry and coefficients. Neither establishes a physical matched multiplet or lattice gravity. See [B](EX-GC174B_note.md), [C](EX-GC174C_note.md) and the [review disposition](../../review/EX-GC174_response.md).

## 1. Prior work and scope

Plan contains catalog searches and comparisons (GC128 proper event weighting; GC116–118 true spinor coupling; GC137 random symmetry with PV; GC170-T5 physical counts; GC171 twisted spinor; GC172 signed DK ring). GC06 was a different, reaction-diffusion breathing clock. GC173 was initially not visible on main. During checks its actual note was located in [open PR #231](https://github.com/RichardBenear/Model-Gc/pull/231), head f898115a35dcf23246c27ffc2b4d3fffba858bf3: it addresses wide transverse volume for construction B, not this candidate; PI closed that branch of investigation. It also shows 7–32% discrepancies at low transverse momenta on the coarse lattice despite continuum recovery of the Einstein sign. Do not re-open it here. Our benchmark is **not** a surrogate for the finite-cutoff lattice calculation.

## 2. Microscopic candidate and the Hamiltonian

At each supplied internal ring site j in a cell x, take a real signed length-imbalance coordinate q(x,j). It describes a relative degree of freedom of subelements, not the external cell metric, graviton or a new spatial dimension. Model a difference d=q(x,j+1)-q(x,j) by a complementary pair of internal proper lengths ell+d and ell-d (ell>0, |d|<ell). Their sum is held fixed. The pair labels are transported consistently; an exchange reverses d. These constraints and the existence/kinetic term of this coordinate are candidate assumptions, not known microscopic rules. The external site graph, internal n and reference length ell are supplied.

Use one positive local cost proportional to the square of the departure of each squared length from its rest value ell², with positive coefficient kappa:
 
$$
U(d)=\frac{\kappa}{16\ell^2}
\left[((\ell+d)^2-\ell^2)^2+((\ell-d)^2-\ell^2)^2\right].
$$

This form is a chosen geometric interaction (quadratic in the metric-length mismatch, invariant under relabelling the pair), not a law inferred from GR or from previous results. Expand exactly:

$$
U(d)=\frac{\kappa}{2}d^2+\frac{\kappa}{8\ell^2}d^4 .
$$

Both coefficients follow from the **same** interaction. Its quadratic term and hardening quartic have fixed ratio; no independently fitted nonlinear attraction. One supplies an inertia coefficient I>0 in proper time, not a derived elementary-particle mass. For an isolated ring the conservative Hamiltonian is

$$
H_{\rm int}=\sum_{j=0}^{n-1}\frac{p_j^2}{2I}+\sum_{j=0}^{n-1}U(q_{j+1}-q_j),\qquad q_n=q_0 .
$$

There is no extra onsite potential or fitted gap. It is nonnegative, conserved under Hamiltonian evolution and invariant under a common shift of all q. On an isolated ring the collective uniform coordinate is a free zero mode. Do not remove its external-field modes from the ultraviolet count. The finite q domain, implementation of constraints and meaning of the coordinate as actual evolving subelements require proof.

Linearize at d=0:

$$
I\ddot q_j=-\kappa(2q_j-q_{j+1}-q_{j-1}).
$$

Thus t_B²=kappa/I, and

$$
m_{B,j}^2=4t_B^2\sin^2(\pi j/n).
$$

The frequencies at zero external momentum are ring gaps in proper time; q is a scalar and has periodic, not spinorial, transport. t_B is not predicted equal to t_F. Equal t in section 4 is a diagnostic comparison to GC172, not a physical fit. The harmonic Hessian is positive semidefinite and the sign is that of an ordinary real oscillator, not a PV or ghost.

## 3. External geometry and the bosonic operator

For each external proper-space simplex use piecewise affine scalar interpolation q=Σ q_i lambda_i. Its proper gradient is a coordinate-independent vector. The GC128 rule (proper event measure times proper local quantity) supplies the quadratic gradient and inertia weights; it does not supply the internal Hamiltonian. One can use the same U on proper differences (e.g. d=a_x |grad q| on a spatial simplex with proper reference scale a_x) giving a positive quadratic external gradient proportional to kappa a_x². Spatial/temporal matching to the spinor speed is conditional, not derived. At higher order the spatial gradient interaction and canonical kinetic term do not establish Lorentz invariance; only the harmonic covariant benchmark below is used.

For a Euclidean external d=4 simplex sigma with proper volume V_sigma, let M_sigma be the consistent 0-form mass matrix and K_sigma the scalar stiffness matrix. Explicitly,

$$
(M_\sigma)_{ik}=\frac{V_\sigma}{(d+1)(d+2)}(1+\delta_{ik}),\quad
(K_\sigma)_{ik}=V_\sigma\,g^{\mu\nu}\partial_\mu\lambda_i\partial_\nu\lambda_k .
$$

Assemble M and K using proper geometry; no global axis labels. In the smooth, common-speed benchmark units, positive kinetic normalization phi=sqrt(I) q (along with common proper measure) gives the Euclidean quadratic form

$$
S_B^{(2)}=\frac12 q_c^T\left[K\otimes{\bf1}_n+t_B^2 M\otimes L_C\right]q_c,\qquad
L_C=D_C^TD_C ,
$$

where q_c is the inertia-normalized nodal scalar, D_C is the difference matrix on a periodic internal cycle. The self-adjoint operator in the canonical mass-orthonormal coordinates is therefore

$$
\boxed{P_B=(M^{-1/2}K M^{-1/2})\otimes{\bf1}_n+
{\bf1}\otimes t_B^2 L_C.}
$$

This is the requested discrete bosonic operator. M is positive and K,L_C are positive semidefinite. Its natural continuum form per Fourier mode is

$$
P_{B,j}=-\nabla_g^2+m_{B,j}^2.
$$

The benchmark follows only with scalar transport, common Lorentzian light cone after continuation, curvature-independent proper internal coefficients, the stated proper weights and the scalar invariant measure. There is no explicit xi R q² term in this local action. The ring-shift symmetry forbids a potential for an everywhere constant q, but alone does NOT rule out curvature-dependent stiffness for ring differences. A real geometric construction might yield additional couplings, and an alternate microscopic measure could change the high-frequency response. Fixed-background positive scalar norm does not prove a dynamical gravity sector is ghost-free.

## 4. Why this could change the sign without changing the GC172 masses

For a genuine four-component Dirac field use the Lichnerowicz identity for the positive square of its covariant Dirac operator, P_F=-nabla_spin²+R/4+m_F². The internal GC171 half-turn twist gives the squared gaps 4t_F² sin²(pi(j+1/2)/n). With b real scalar branches per ring site, the Gaussian effective action on a smooth metric is

$$
W=\frac12\mathrm{Tr}\log P_B-\frac12\mathrm{Tr}\log P_F
=-\frac12\int_{a^2}^{\infty}\frac{ds}{s}\left[\mathrm{Tr}e^{-sP_B}-\mathrm{Tr}e^{-sP_F}\right].
$$

The scalar trace includes b branches, the fermion trace four spin components per Dirac branch. The determinant signs follow physical bosonic/fermionic quantization (assumed for these modes), not arbitrary regulator weights. A common proper-time bandwidth a is used solely as a **continuum reference** for what a physical cutoff might do; it is not an added PV field, a numerical lattice result, or a proposal to take a to zero. The formulas use the smooth Euclidean heat expansion, positive curvature convention on a sphere. Write B(s)=Σ exp(-s m_B²), F(s)=Σ exp(-s m_F²). For Laplace-type P=-nabla²+X, local a1=R/6-X. Thus:

| Coefficient in signed heat trace, factoring (4 pi s)^(-2) | b bosons | 1 true Dirac, including minus sign | total |
|---|---:|---:|---:|
| a0 | b B(s) | -4 F(s) | b B(s)-4 F(s) |
| coefficient of s R | b B(s)/6 | +F(s)/3 | b B(s)/6+F(s)/3 |

This is the main distinction from GC172's W_B=-W_F at equal mass with a common DK operator. For an actual minimally coupled scalar and true spinor the curvature contributions add, regardless of the sign of the mass-moment log sum. See [Solodukhin, Living Reviews in Relativity 14, 8 (2011), eqs. 132–137, 141](https://arxiv.org/abs/1104.3712). In the convention W_R=-∫sqrt(g) R/(16 pi G_ref), the reference result is

$$
\frac1{G_{\rm ref}}=\frac{1}{2\pi}\int_{a^2}^{\infty}\frac{ds}{s^2}
\left[\frac b6 B(s)+\frac13 F(s)\right]>0.
$$

No EH term inserted into the microscopic model; the R term is a standard reference for its determinant. The coefficient is cutoff dependent and could be different (including wrong sign or non-EH tensor structure) in the actual lattice. GC117's failed one-G and Ward tests make this limitation decisive.

### Count and flat-vacuum failure

The leading flat term is proportional to n(b-4). **The actual proposed coordinate has b=1, not 4**. It cannot cancel the Dirac sea's leading flat contribution. The zero mode and other physical modes cannot be discarded to manufacture a balance. In the artificial diagnostic b=4 with t_B=t_F, the power sums Σ m_B^(2p)=Σ m_F^(2p) for p=0,...,n-1 follow from finite Fourier orthogonality. Then a0 and high-order analytic mass moments cancel while the curvature contributions add. The finite log moments do not cancel; neither a vanishing leading a0 nor the small reference flat action density proves a zero tadpole or zero uniform shear in the intrinsic lattice. For p=1 the two towers have exactly equal mean m²=2t²; it is their different spectral distribution, not a different mean squared mass, that makes GC172's F-minus-B m² log m² negative. Also, the boson zero mode remains physical and any extra long-range forces require testing.

Proper-time reference for t=.5 and a=1 (same units as m; NOT a measured CVM K_N or G):

| n | F-minus-B Σ m² ln m² | actual b=1: residual flat fraction vs bare fermion | diagnostic b=4: residual flat fraction | b=4 reference 1/G |
|---:|---:|---:|---:|---:|
| 4 | -0.139844 | 74.62% | 1.521% | 0.279376 |
| 6 | -0.0600276 | 74.957% | 0.1716% | 0.413511 |
| 8 | -0.0333670 | 74.990% | 0.03815% | 0.549594 |
| 12 | -0.0147059 | 74.999% | 0.004802% | 0.823058 |

Flat fraction is |signed scalar-minus-spinor W_flat|/|bare fermionic W_flat|. No constant is subtracted. For n=8 with b=4 the reference residual density is -1.0094e-5 at a=1; the reference curvature coefficient is about three times the bare spinor value. Changing a from .5 to 2 yields 1/G=3.63892, 0.549594, 0.0641443 at .5,1,2, respectively; this is strongly cutoff dependent. The actual b=1 at a=1 gives 1/G_ref=0.273912 but fails flat balance. Four identical positive modes might occur in a physically constrained internal structure, but choosing that number merely to cancel is another imposed balance; GC170-T5 warned against misuse of component counts.

These numbers use integrals I1(x,a)=exp(-a²x)/a²-x E1(a²x) and I0(x,a)=(exp(-a²x)/a^4-x I1)/2 with x=m², including the exact x=0 limits. W_flat/volume=-(b Σ I0_B-4Σ I0_F)/(32 pi²). This is a smooth calculation; without a covariant properly matched UV density, even correct continuum sign cannot determine the finite-grain coefficient. The massless mode also makes higher-order infrared derivative expansions nonlocal; the displayed a0 and a1 integrals are IR finite in 4D.

## 5. The nonlinear continuation

The same U has U''(d)=kappa[1+3d²/(2ell²)], so differential stiffness increases with amplitude. Its quadratic ring spectrum has an upper edge 2t_B. In an isolated pair the length difference obeys a hardening Duffing equation, d''+2t_B² d+t_B² d³/ell²=0. This is an analytical reason to consider out-of-band oscillations. It does **not** establish a nonresonant localized periodic orbit on the ring and especially not in the external 3D network. The admissible |d|<ell constraint limits amplitudes, and the surrounding modes can accept energy. Check the complete external-plus-internal band and harmonics before proposing a breather; later check localization, Floquet stability, radiation, mobility and coupled spin transport. A one-component length coordinate cannot by itself trace a two-dimensional winding cycle. Quantized breather excitations and quantum vacuum fluctuations are different, and classical breather energy does not automatically cancel vacuum determinants. See [Flach and Willis, Discrete Breathers (1998)](https://arxiv.org/abs/patt-sol/9704004).

## 6. Reproducibility and controls

Run with one numerical thread:
python src/exgc174.py results/EX-GC174/EX-GC174_desk.json

Finite-difference Hessian compared to direct polynomial Hessian; spectra via independent diagonalization of incidence matrices vs sines; proper-time integrals compared to quadrature. Same author, shared assumptions, not independent replication.

| Diagnostic | Absolute error or result |
|---|---:|
| Exact length-pair expansion | 2.78e-17 |
| Internal finite-difference Hessian | 5.00e-9 |
| External simplex gradient Hessian | 3.60e-9 |
| Simplex rigid rotation/translation | 2.78e-17 |
| Simplex relabelling | 2.78e-17 |
| Constant mode residual | 1.86e-17 |
| Smallest simplex mass-matrix eigenvalue | 0.00167531 positive |
| Smallest generalized stiffness eigenvalue | -2.86e-14 (roundoff zero) |
| Ring spectrum vs analytic sines | 8.88e-16 |
| Moments p<n, t=.5 | 1.78e-15 |
| Proper-time closed forms vs quadrature | 8.88e-16 |

Checks pass exploratory tolerances. All reference curvature coefficients positive across the checked grid. Actual candidate fails automatic physical mode matching. These checks establish equations and algebra only and are unscored with respect to a physical-grain gravitational claim.

## 7. Decision and questions for Claude

No further physics run yet. Review the geometric assumptions, signed labels, constraints, positive kinetic measure, spinor rank and the proper-time benchmark. In particular:

1. Can the actual microscale geometry (not the background metric/graviton) give a physically motivated multiplicity of independent length modes, without adding replicas for balance? Count the constraint-reduced canonical DOFs and any gauge/exchange identifications; do not use off-shell component counts. Can the same structure fix t_B/t_F and the external light cone? If not, count cancellation has not been derived.
2. Check assumed proper-volume measure and curvature independence of internal lengths; identify extra curvature response induced by embedding/constraints. Compare with the direct GC128 scalar and GC137+ spinor constructions and GC173 scale warning.
3. Only after a viable physical count/transport rule, design a cheap common-background comparison: matching flat bulk spectral density (also at cutoff), fixed-volume uniform lapse/shear, curved k² response in lapse and tensor channels with one G and gauge identity, positivity and no ghost. A physical grain requires symmetry protection, not a tuned subtraction. Freeze success criteria before a production study.
4. If a candidate survives, derive a real conservative external-plus-internal nonlinear dynamics and test for a stable discrete breather with no artificial binding; only then test a two-coordinate shape cycle/GC171 coupling. Neither a breather nor a microscopic rotation law has been shown.

**Status:** analytical operator derived and desk checks complete; physical scalar count insufficient; conditional curvature sign promising; no PI closure or production authorization.
