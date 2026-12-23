# EX-GC174C — Shared internal–external strain: exact flat GC171 match, geometry still conditional

2026-12-23 · EXPLORATORY · ChatGPT/Codex · CVM, our construction. PI closure pending.
[Plan](../../spec/EX-GC174BC_plan.md) committed before checks at 0aab0d04ca0a03b9e794c1debca57dd62d7ed686;
[GC174B](EX-GC174B_note.md), [prior review](../../review/EX-GC174_claude_review.md). Single process, combined B/C 0.0625 process CPU s on PI Windows PC; Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1. No curved production simulation or full vacuum integration.

## Conclusion

**The actual GC171 Wilson-ring operator contains a momentum-dependent ring stiffness, with a mixed term proportional to external lattice momentum and internal deformation. A bosonic sum-of-squares of a combined geometrical strain reproduces this entire flat squared spectrum exactly at equal twists, not just its small-momentum limit.** The mixed coefficient arises as the cross term of one squared strain; no independent mass-spectrum tuning is needed for the algebra. At opposite twists the power-moment identities survive at each external momentum, but the actual finite determinants differ. This is an operator identity conditional on adopting the shared Wilson strain and same t, not a derivation of that strain from intrinsic point geometry. B's natural adjacent-cell transport fails global triviality. No physical rank match, curved finite-grain G, gauge identity or uniform-shear cancellation follows. Retain the shared-strain construction as a concrete target; no new physics run until transport and the microscopic origin of the coupling are addressed.

## 1. Read the actual fermion operator, not a mass-only proxy

Use GC171 A2 (consistent spin frame rotation) at winding 2. In its untwisted external flat-frame representation the spinor is antiperiodic around the internal ring. The GC171 source defines mu=t(1−exp(ik)) with k=(2 pi j+pi)/n. With unit lattice external momentum p and Wilson strength r,

$$
S(p)=\sum_\mu \sin^2p_\mu,\qquad W(p)=r\sum_\mu(1-\cos p_\mu).
$$

The squared spinor singular value (fourfold for each ring mode) is

$$
P_F(p,k)=S+(W+\mathrm{Re}\,\mu)^2+(\mathrm{Im}\,\mu)^2
=S+W^2+t(t+W)\lambda(k),\quad\lambda(k)=2(1-\cos k).
$$

Indeed |mu|²=t² lambda, Re(mu)=t lambda/2, so 2W Re(mu)=t W lambda. The ratio of this mixed term to the pure ring mass-squared term is W/t for any nonzero ring mode, independent of n or j. With t=.5, r=1 (GC171 reference), it is 2 at p=(pi/2,0,0,0), 8 when all p_mu=pi/2, and 16 at the Brillouin-zone corner. This is an exact flat mismatch at cutoff momentum. At small p, W tends to zero. Reversing circulation k→−k conjugates mu but leaves its real part invariant; it does not cancel the mixed term. Reversing the whole ring term t→−t changes the cross term, but no physical partner of this kind has been derived. The ±t reading is only a diagnostic; the squared-value difference is 4W Re(mu).

GC152/153 found an odd-in-real-mass spinor lattice response to curvature; the cross term here establishes the analogous flat Wilson–ring mixing for the actual GC171 operator. It is not a substitute for measuring its odd part in a curved lattice. Also, ordinary scalar nearest-neighbor momentum sum A=Σ 2(1−cos p) and spinor S+W² differ at large multi-direction p even when t=0.

## 2. A shared-strain operator

Take real internal scalar coordinates q (one physical branch for the derivation), external unit shifts T_mu on a periodic regular grid, internal shift T_j on the ring, periodic for the proposed scalar. Define

$$
C_\mu=(T_\mu-T_\mu^\dagger)/2,\qquad
W=r\sum_\mu[1-(T_\mu+T_\mu^\dagger)/2],
$$
$$
R_j=1-(T_j+T_j^\dagger)/2,\qquad K_j=(T_j-T_j^\dagger)/2 .
$$

C_mu and K_j are real skew operators, W and R_j are real symmetric. They commute on this tensor-product regular reference. In unit lattice/proper inertia units, introduce the same GC174 symmetric length-imbalance penalty U(d)=kappa d²/2+kappa d⁴/(8ell²) for three kinds of real strains, after dividing by the common kinetic factor and scaling d consistently with q:

- external central differences C_mu q;
- the **combined** symmetric difference (W+t R_j)q;
- the internal skew difference t K_j q.

The symmetric strain responds to changes in both neighboring cells and their internal ring state. Squaring their sum, rather than counting them as independent penalties, produces the required mixed term. With the common normalized coefficient, the quadratic scalar operator is

$$
\boxed{P_B=\sum_\mu C_\mu^\dagger C_\mu+
(W+tR_j)^\dagger(W+tR_j)+t^2K_j^\dagger K_j.}
$$

On real fields it is manifestly nonnegative in Euclidean signature. R_j²+K_j†K_j=2R_j=L_j (identity for orthogonal shift), so

$$
P_B=\sum C_\mu^\dagger C_\mu+W^2+t^2L_j+tW L_j .
$$

Thus for any equal phase k its eigenvalue is identical to P_F, even at the lattice cutoff. **The entire mixed coefficient is fixed once the combined strain W+tR_j is chosen**; it is not an independently tuned parameter. However, the choice of this shared symmetric strain, the Wilson coefficient r and common t were motivated by the spinor spectrum, not derived from the existing event-counting law. It is an explicit candidate interaction, not yet a common microscopic derivation. In particular, GC174's simple sum of independent edge costs would not on its own generate the cross term, and the internal volume variables of B have no established common global transport.

For r=1 define A_mu=2(1−cos p_mu), A=Σ A_mu. Then S+W²=A+(1/2)Σ_{mu<nu} A_mu A_nu, W=A/2. Writing a real-space forward difference D_mu=T_mu−1 and D_j=T_j−1, we equivalently have the positive quadratic edge/mixed-difference expression

$$
P_B = \sum_\mu D_\mu^\dagger D_\mu
+\frac12\sum_{\mu<\nu}(D_\mu D_\nu)^\dagger(D_\mu D_\nu)
+t^2D_j^\dagger D_j
+\frac{t}{2}\sum_\mu(D_\mu D_j)^\dagger(D_\mu D_j).
$$

The last term is literally the change of internal ring deformation across a neighboring external cell, i.e., a rectangular difference. Its cost is undetectable by either purely uniform sector alone. The second term is also necessary to reproduce the Wilson external spectrum. This factorization depends on r=1 and the flat commuting shifts. Replacing rectangular differences by geometry-aware transports on random simplices is not specified. It may produce commutators/holonomy and new curvature terms. Merely covariantizing the external scalar with no explicit R term does not secure the leading lattice EH coefficient at a physical cutoff.

We can keep the nonlinear GC174 U on the combined strains without independently fitted quartics. This supplies a possible nonlinear Euclidean continuation, not a conservative Lorentzian Hamiltonian for arbitrary time-varying cells. In particular, the nonlinear symmetric external strain may involve second time differences; positive Euclidean cost alone does not demonstrate healthy real-time nonlinear propagation or breathers.

## 3. Conditional time positivity and actual twist mismatch

On r=1 flat regular grid at fixed spatial p and k, P_B is affine in A_time=2(1−cos p_time):

$$
P_B=E_s+Z A_\mathrm{time},\qquad
Z=1+\frac12\sum_{\mathrm{spatial}\ \mu} A_\mu+\frac{t}{2}\lambda>0,
$$

where E_s is the nonnegative value at A_time=0. Thus the Gaussian time stencil is nearest neighbor with a positive coefficient. Its analytic continuation to p_time=iE has a single positive-energy pole (E_s>0) at cosh E=1+E_s/(2Z), with positive spectral residue in this standard Gaussian transfer form; E_s=0 is the zero-frequency limit. This is only the flat harmonic scalar check; no conclusion about the full gravity constraint sector, fermion reflection positivity, or nonlinear equations follows.

In the physical GC172 comparison the B ring is periodic and F is antiperiodic. At each fixed p, their eigenvalues are the same function a−2c cos k, with a=S+W²+2c, c=t(t+W)>0; only the sampled phases differ. For any power h<n, this trigonometric polynomial has harmonics |l|<n, whose sum on either grid is identical. Thus all analytic moments below n cancel **if** four scalar branches really exist and share this external kernel and no extra holonomies. At first unmatched power h=n, the B-minus-F difference is 4n(−c)^n. No exact finite determinant cancellation is implied. For a>2c set rho=2c/[a+sqrt(a²−4c²)] in (0,1); the logdet difference per single scalar component at each p is 

$$
\log\det P_{B,\mathrm{per}}-\log\det P_{F,\mathrm{anti}}=
2\log\frac{1-\rho^n}{1+\rho^n}.
$$

This follows by factoring a−2c cos k=(c/rho)(1−2rho cos k+rho²) and the product over roots of unity. At p=0 the periodic zero mode means an exact pointwise log determinant cannot be taken; it is retained in the mode count. No uniform subtraction or mass shift used. A full infinite-volume integral and physical finite-box zero-mode treatment are separate (D). No conclusion about the continuum a1 term under this higher-difference microscopic kernel is implied at finite cutoff.

### Selected flat checks (n=8, t=.5, r=1)

Numbers below are sums of natural logs over the eight ring modes **at one fixed external momentum**, per determinant component, not gravity, vacuum density or an integrated result. Column "separable" retains the same spinor external part S+W² but omits the mixed term, isolating its effect. Original GC174 also uses the ordinary external scalar Laplacian, further differing at multi-direction p.

| p | W/t | separable B-minus-F log difference | shared-strain B-minus-F log difference |
|---|---:|---:|---:|
| (0.1,0,0,0) | 0.00999 | -0.895946 | -0.828330 |
| (pi/2,0,0,0) | 2 | -2.37743 | -2.64124e-5 |
| (pi/2,pi/2,pi/2,pi/2) | 8 | -1.35883 | -2.16707e-8 |
| (pi,pi,pi,pi) | 16 | -0.907857 | -5.73415e-10 |

These checks give a constructive reason to explore coupling external cell dynamics to internal ring deformations instead of adding a -m partner. The tiny high-momentum residuals are twist effects in the matched flat symbol, not evidence of a suppressed integrated gravitational tadpole or lattice artifacts. At small momentum the physical spectra intentionally differ. B's additional permutation transport would change the flat scalar kernel already; these rows assume no such link holonomy. No simulation of both constructions jointly took place.

## 4. Reproduction and controls

Run: python src/exgc174bc.py results/EX-GC174/EX-GC174BC_desk.json

Actual GC171 matrix: use committed exgc171.py D4_blocks and ring_term with the inverse frame rotation (consistent A2), not only a shared scalar eigenvalue formula. Check 4 ring lengths (4,6,8,12) × 13 deterministic external momentum probes. Compare singular values squared to the periodic/antiperiodic real scalar matrices and independent edge polynomial. Power moment comparisons scale both squared spectra by the same maximum to avoid huge units at zone edge. Identity checks (absolute, roundoff level):

| Observable | Error/result |
|---|---:|
| Actual GC171 squared spectrum vs antiperiodic formula | 8.53e-14 |
| Real scalar sum-of-squares eigenvalues vs formula | 8.53e-14 |
| Positive edge/mixed-difference form | 1.42e-14 |
| Normalized moments h<n | 4.00e-15 |
| First unmatched normalized moment | 4.51e-15 |
| Minimum scalar squared eigenvalue | -2.15e-16 (roundoff zero) |
| Minimum time coefficient | 1 |
| Time-affine relation / sign reversal check | 1.42e-14 / 2.13e-14 |

All exploratory identity checks pass. No production/full integral, curved G or propagating matter measurement; same-author numerical cross-check.

## Decision and next analytical gate

Retain the algebraic combined-strain target: the cross term follows from the square of a sum of symmetric changes, which gives a plausible geometric coupling to investigate. Do not promote it to a mechanism until the equal scalar/fermion microscopic coefficients, physical four-mode count and transport are derived or rejected. In particular B found a natural external simplex connection with frequent permutation holonomy even on flat points. One cannot combine the B local rank and C flat equality as if a single physical vacuum had passed.

Before GC174D/E: (1) decide whether an internal label-free persistent ancestry or a genuine internal connection can support the actual scalar mode spectrum; (2) derive the shared strain from properly counted intrinsic geometry (including its kinetic measure, time evolution and holonomy), or explicitly label it an input; (3) only if viable, freeze full flat bulk and curved finite-spacing uniform/gauge/one-G tests including the odd ring term, scalar zero-mode coupling and cutoff-scale transport. With exact global shift symmetry a linear scalar charge is not automatic, but extra-force and equivalence tests are required. Do not tune n,t, multiplicity or an explicit curvature coefficient, do not insert negative partner fields. Breather work remains separate until a viable conservative real-time geometry is supplied.