# EX-GC159-P26 — Can axial torsion supply the attraction that generates mass?

21 December 2026 · EXPLORATORY · ChatGPT / Codex · Analytical A–E · 0 simulation core-hours · PI closure open

**Attractive, but too weak in the matched local comparison.** At leading exchange order the scalar feedback is 1/8 of threshold for the four-taste continuum convention of GC130. It stays 1/8 when the stiffness follows the trial mass in the same approximation. A single four-component Dirac species gives 1/2 in a corresponding continuum control. Neither number is a measurement of the intrinsic Wilson operator. That operator has no independent torsion variable in its current implementation.

[Claude's proposal §4](../../../review/CVM_status_v0.2_and_P25_claude_review.md) · [P25](../P25/README.md) · [GC130 plan](../../../spec/EX-GC130_plan.md) · [GC130 results](../../EX-GC130/EX-GC130_note.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## A. Identify the microscopic input

In the [GC130 implementation](../../../src/exgc130.py) the real axial field $b_\mu$ enters the Euclidean fermion operator as

$$\delta D=\sum_{c,\mu}P_c^\dagger b_\mu(c)\Gamma_\mu P_c,\qquad
\Gamma_\mu=L_\mu L_5,\quad L_5=L_1L_2L_3L_4.$$

The $L_\mu$ are Hermitian Euclidean Clifford matrices. The four $\Gamma_\mu$ are traceless, anti-Hermitian and square to $-I$. All other contorsion components drop out of this coupling. The interpolation $P_c$ evaluates forms at cell centers. It tends to identity at long wavelengths. For constant b the archived cost per volume is $K_T b^2/2$. GC130 found 0.0248 and 0.0247 along two axes, versus 0.02872 in its continuum forecast. It sampled zero and one small nonzero transfer. Those values use design A, not P25's spectrum.

**Additional assumption.** Give b an independent real Gaussian integration measure with positive quadratic kernel K. GC130 established a response to an imposed b. The measured curvature alone does not prescribe fluctuations. At the stationary vacuum $b=0$. With a source, eliminating b at quadratic order or completing its Gaussian square yields

$$S_{\rm int}=-\tfrac12 J K^{-1}J,\qquad J_\mu(c)=\bar\psi P_c^\dagger\Gamma_\mu P_c\psi.$$

This is a short-range exchange model if K remains sufficiently stiff. For the local comparison take $K_{\mu\nu}=K_T\delta_{\mu\nu}$ and $P_c\to I$. Extrapolating the small-transfer result over the full loop is an approximation. No Einstein–Cartan coupling is inserted. Interpret K as a dressed vacuum polarization used once in the exchange kernel. Adding the same polarization as a bare term and integrating the same sea a second time would double count it. A microscopic split into dynamical and integrated variables remains open.

## B. Scalar channel and sign

Let $\nu$ be the number of spin and taste components traced in a common scalar mass, with one copy initially. The direct axial current vanishes in a symmetric scalar state. The first nonzero scalar effect is exchange. For the identity in the exchanged index pairing the matrix coefficient is

$$\frac{1}{\nu^2}\sum_\mu \mathrm{tr}(\Gamma_\mu^2)=-\frac4\nu.$$

Interchanging Grassmann fields supplies another minus sign. Thus the scalar singlet part of the interaction in P25 conventions is

$$S_{\rm int}\big|_{\rm scalar}=-\frac{g_s}{2}(\bar\psi\psi)^2,\qquad g_s=\frac{4}{\nu K_T}>0.$$

The remaining spin and taste channels have not been set to zero by the identity. This projection is a scalar test. As a separate sign and multiplicity check, the scalar part of the single-exchange inverse-propagator correction is $-\sum_\mu\Gamma_\mu(mI)\Gamma_\mu/K_T=+4mI/K_T$ before the loop integral. Use this expression or the projected scalar interaction once, never both. The four axial directions multiply the exchange term. The number of tastes multiplies the vacuum loop, not the self-energy of each external fermion.

## C. Put the two calculations on the same spectrum

Use P25's **new** fixed-offset family $y=m^2$, $a=(0,0.27,0.72,1.35)$, $w=(1,-2,9/7,-2/7)$. Set

$$R(x)=\sum_i\frac{w_i}{x+a_i},\qquad
I(y)=\int\frac{d^4p}{(2\pi)^4}R(p^2+y)=\frac{S(y)}{16\pi^2},\qquad
S(y)=\sum_i w_i(a_i+y)\ln(a_i+y).$$

Use the zero limit for $0\ln0$. The moment cancellations remove the reference scale in the log. P25 shows that I is positive and decreases. The homogeneous continuum scalar gap equation uses $\chi(y)=\nu I(y)$ and $g_{\rm required}(y)=1/\chi(y)$. This uses a shared scalar numerator m and the P25 regulated squared operator. It does not replace that numerator by each regulator's mass.

**Re-derive the stiffness.** For a uniform axial field the two equally weighted eigenvalue branches in GC130 have squared kinetic eigenvalues $p^2+b^2\pm2|b||p_\perp|$. Expand the signed negative log determinant to second order in b. The angular average of $p_\perp^2$ is $3p^2/4$. With a prime denoting differentiation of R,

$$K_T(y)=-\nu\int\frac{d^4p}{(2\pi)^4}
\left[R(p^2+y)+\tfrac32p^2 R'(p^2+y)\right]=2\nu I(y).$$

The radial integration by parts gives $\int d^4p\,p^2 R'=-2\int d^4p\,R$. The boundary term $x^2 R(x+y)$ vanishes at 0 and infinity. For $\nu=16$ this reproduces GC130's $K_T=2S/\pi^2$. Its original $S\approx0.1417$ gives 0.0287. The P25 zero-field sum is instead 0.28718446.

| Trial mass | S | Matched continuum K_T | Scalar strength supplied | Scalar strength required | Supplied / required |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.287184 | 0.058196 | 4.296 | 34.367 | 0.125 |
| 0.30 | 0.149398 | 0.030274 | 8.258 | 66.062 | 0.125 |
| 0.50 | 0.080664 | 0.016346 | 15.294 | 122.354 | 0.125 |

These are direct evaluations of the formulas for four tastes, in common lattice units. The continuum onset 34.367 differs from Claude's approximate 36.5 for the discrete Whitney integral. Neither should be combined with GC130's measured 0.0248. A numerical resemblance between $1/0.0248$ and 36.5 would mix spectra and omit the scalar projection.

**Connection to gravity.** Using the four-taste continuum normalization $1/(4G_{\rm ind})=S/(12\pi)$ from [GC120](../../EX-GC120/EX-GC120_note.md), the same hypothetical family gives

$$K_T=\frac{6}{\pi G_{\rm ind}},\qquad g_s=\frac{\pi G_{\rm ind}}{24},\qquad g_{\rm required}=\frac{\pi G_{\rm ind}}3.$$

This is a consequence of a common loop sum under these conventions. It does not determine the absolute scale or establish a measured G for this family. The sum here is the second mass moment with a logarithm. GC119's label M4ln denotes a separate **fourth** moment cancellation.

## D. Can a trial gap reinforce itself?

The leading scalar exchange equation is $m=m\,4I(m^2)/K_T$. A nonzero solution needs the multiplier to equal one.

- **Frozen stiffness.** With $K_T=K_T(0)$ the multiplier starts at $2/\nu$ and decreases. The P25 fixed-coupling potential has its minimum at zero.
- **Updated stiffness.** Evaluate the polarization on the same trial mass as the scalar propagator. The multiplier is exactly $2/\nu$ at every finite mass. The increasing attraction is offset by a falling susceptibility. For $\nu=16$ the only solution is zero. For N identical contributing copies a single external copy receives no extra flavor sum and the multiplier becomes $2/(N\nu)$. This exchange mechanism is suppressed at large N.
- **Scope.** The updated equation is a self-consistent single-exchange truncation. It is not the derivative of a potential obtained by inserting a field-dependent g into P25. Such a substitution would require extra derivatives and a derivation of the fluctuation action. The calculation excludes no other channel, first-order transition of a more complete theory or localized bound state.

**What could overturn this result?** Keep a positive momentum-dependent axial covariance. In the projected linear scalar equation with the P25 positive weight R, if every eigenvalue of K is at least $K_{\min}>0$ and the interpolation has operator norm at most one, the feedback in the supremum norm is bounded by $4\langle R\rangle/K_{\min}$. Diagonalize the four-dimensional covariance at each transfer. Each real unit axial combination has norm one, and each projected trace of a vertex times its adjoint divided by $\nu$ is at most one. Sum the four bounds. This assumes a real symmetric axial kernel, a scalar projection, and no additional vertices. A finite lattice calculation must use the matching lattice integral and K.

In the four-taste continuum comparison a necessary condition for continuous onset through this route is therefore a stiffness somewhere no larger than one-eighth of the matched zero-transfer value. A narrow dip need not be sufficient. GC130's small-transfer data do not bound the whole momentum range. Nor is a negative eigenvalue permission to use its absolute value.

## E. Transfer to intrinsic spinors

The [GC139 geometry](../../../src/exgc139.py) and [GC147 builder](../../../src/exgc147.py) derive spin transport from the same metric geodesics as the cells. The [Wilson hopping operator](../../../src/exgc137b.py) uses that link rotation for both its spinor hop and its Wilson term. There is **no separately integrated axial connection** in these rules. Ordinary transport curvature does not supply an independent torsion propagator.

1. **Continuum control.** If a single four-component Dirac species had the same minimal axial vertex and generated its own entire stiffness, $\nu=4$ would give feedback 1/2. This is still below one. It is neither a prediction nor a bound for the finite intrinsic Wilson operator.
2. **Minimal extension to test.** Keep the metric geometry fixed and add a metric-compatible, totally antisymmetric connection perturbation in the spin transport. A totally antisymmetric contorsion contracts to zero with two identical tangent vectors, so the metric geodesic path need not change. Define forward and reverse spin transports as inverses. Use the symmetrized Dirac hop if the transported endpoint normals cease to match, keep the Wilson contribution Hermitian, and check local frame rotations. Differentiate both hopping and Wilson pieces, including second derivatives of the link exponential. Require the low-momentum vertex to reduce to GC130's normalization. This adds a variable to B and needs its own measure.
3. **Decisive observable.** With the same cell volumes and signed mass pairs in both calculations, derive the axial Hessian and contracted fermion response together. For $W=-\sum_j c_j\log|\det D_j|$, the Hessian entries are $\sum_j c_j\,\mathrm{Re\,Tr}(D_j^{-1}D_{j,a}D_j^{-1}D_{j,b}-D_j^{-1}D_{j,ab})$. Include the half weights for opposite masses. Test positivity on physical directions before inversion. At finite spacing use the Wilson scalar response from P25, not the anti-Hermitian R bound. The Wilson term may permit an additive mass. A nonzero gap by itself would not demonstrate spontaneous symmetry breaking.
4. **Decision.** No direct transfer in the archived construction. The comparison does not justify a production simulation. First establish whether an independent axial connection is part of the intended microscopic theory and whether the vacuum polarization can consistently serve as the exchange kernel without re-counting the same fermions.

## Reproduction and limits

The table follows from the three displayed scalar functions with $y=0,0.09,0.25$. Independent checks are the exchange sign versus the Clifford contraction, the radial integral versus GC130's analytic benchmark and the exact cancellation of S in the feedback ratio. No archived score, model code, regulator choice or physical coupling was changed. The earlier P25 trial offsets remain supplied. The result concerns an axial mechanism in a specified Euclidean comparison, not an exclusion of gravity-induced mass in general.
