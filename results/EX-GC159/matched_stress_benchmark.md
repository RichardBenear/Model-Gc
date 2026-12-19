# EX-GC159-J — Matched-stress small-ball benchmark

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-I](spatial_curvature_response.md)

## Result

Two distinct weak preparations of smooth conformal matter have the same full
stress tensor at every point. The ball entropies agree at first order. At a
fixed finite regulator they differ at second order if the packet changes the
reduced state. A companion check in the GC159-I moving-cut model gives the
same distinction with an exactly matched, nonzero geometry response. This is
a benchmark at matched stress or force. It supplies no derivation of the
entanglement-equilibrium selection principle.

## Smooth continuum preparations

Use two identical, decoupled massless Dirac fields in \(3+1\) dimensions, with
no gauge fields and with their common flat vacuum as reference. Use \(c=k_B=1\).
Choose a normalized positive-energy one-particle packet \(f\) with smooth
momentum support in a ball of width \(\sigma\) around a nonzero
wave vector \(\mathbf k_0\). Use \(\sigma<|\mathbf k_0|/4\) and choose a
smooth spin polarization on that support. A ball of radius \(R\) with
\[
a_{\rm UV}\ll R,\qquad R(|\mathbf k_0|+\sigma)\ll1
\]
is large compared with a regulator spacing and small compared with the packet's
wavelength and envelope width. The continuum reference is flat, so the
curvature scale there is infinite. No backreacted metric is computed.

Let \(0\) denote the vacuum of one copy. Fix the Hamiltonian and prepare the
following mixtures with \(0<\epsilon\ll1\):
\[
\begin{split}
\rho_A&=(1-\epsilon)|0,0\rangle\langle0,0|
             +\epsilon|f,0\rangle\langle f,0|,\\
\rho_B&=(1-\epsilon)|0,0\rangle\langle0,0|
      +\frac{\epsilon}{2}(|f,0\rangle\langle f,0|
                         +|0,f\rangle\langle0,f|).
\end{split}
\]
Preparation A always uses the first field when it excites a packet.
Preparation B chooses the field at random. The two states are different,
including their species-resolved observables and global mixing probabilities.
For the **total** stress tensor \(T_{\mu\nu}^{(1)}+T_{\mu\nu}^{(2)}\),
both preparations give exactly \(\epsilon\,\mathcal T_{\mu\nu}(x)\)
above the vacuum, where \(\mathcal T_{\mu\nu}\) is the same one-packet
stress profile in either copy. This matches all stress components and
their time dependence in the free model, before comparing entropy.
It implies equality of stress-based source inputs. It does not enforce
equal geometry in a microscopic theory that couples to other operators.

## First-order ball entropy

For the conformal vacuum of a flat ball, the modular Hamiltonian is a weighted
integral of energy density. The entanglement first law gives
\[
\left.\frac{d S_{\rm ball}}{d\epsilon}\right|_0 =
\frac{2\pi}{\hbar}
\int_{|\mathbf x|<R}\frac{R^2-|\mathbf x|^2}{2R}
                   \mathcal T_{00}(0,\mathbf x)\,d^3 x .
\]
See [Jacobson, Entanglement Equilibrium and the Einstein Equation](https://arxiv.org/abs/1505.04753),
sections III–IV. The right-hand side is the same for A and B. Equality holds
for the whole weighted profile. In the nearly constant profile approximation
it gives \(8\pi^2 R^4\mathcal T_{00}(0,0)/(15\hbar)\). Ball entropy here means
the von Neumann entropy of the restricted quantum state. Since the
preparations are globally mixed, it is not a pure-state entanglement
measure. The first-law comparison concerns precisely that restricted entropy.

The same first-order equality follows directly at a common fixed,
copy-symmetric finite regulator, without using the conformal modular
kernel. Denote the one-copy reduced vacuum by \(\sigma\), the reduced packet
state by \(\tau\), and their difference by \(D=\tau-\sigma\). On the ball the
reference is \(\Sigma=\sigma\otimes\sigma\). The perturbations are
\(\epsilon D\otimes\sigma\) for A and
\(\epsilon(D\otimes\sigma+\sigma\otimes D)/2\) for B. The reference
\(-\ln\Sigma\) is the sum of the one-copy modular operators. Its linear
expectation is identical for the two perturbations.

## Entropy distinguishes the preparations at second order

Assume a full-rank reduced vacuum at a fixed finite regulator.
Preparation B is the average of A and its copy swap. Strict concavity
gives \(S_B>S_A\) if \(\tau\ne\sigma\) and \(\epsilon\ne0\). To calculate
the leading difference, use the entropy Hessian at \(\sigma\),
\[
g_\sigma(D,D)=\operatorname{Tr}
 \!\left[D\int_0^\infty(\sigma+tI)^{-1}D(\sigma+tI)^{-1}\,dt\right]>0.
\]
The two single-copy tangents \(D\otimes\sigma\) and
\(\sigma\otimes D\) have equal Hessian norms at \(\Sigma\), each equal
to \(g_\sigma(D,D)\) by entropy additivity along product paths. Their
Hessian cross term is zero. For instance, the mixed derivative of the
entropy along \((\sigma+sD)\otimes(\sigma+tD)\) is zero by additivity,
and the first derivative evaluated on the mixed state tangent
\(D\otimes D\) is also zero by \(\operatorname{Tr}D=0\) and modular
additivity. Hence
\[
S_B-S_A=\frac{\epsilon^2}{4}g_\sigma(D,D)+O(\epsilon^3).
\]
This separates the first-order equality from the finite-preparation
entropy difference. The expansion and its remainder are statements
at fixed finite regulator. Their uniform behavior under removal of
the cutoff has not been evaluated.

## Moving-cut companion check in GC159-I

Duplicate the full GC159-I matter system on the same two-mode geometry.
The copies have identical orbitals, samples and couplings. Tag one
corresponding dimer per copy in a stratum that stays split by the
moving geodesic cut. Use the same preparations as above with \(f\)
replaced by the state obtained by rotating the instantaneous dimer
vacuum through a fixed pulse angle \(\alpha=\pi/12\). Here
\(\epsilon\) is the probability of applying the pulse, distinct from
its fixed angle. Use GC159-I's maintained quasi-static state
prescription for the force.

The preparation with a random choice of copy and the preparation
always using the first copy have exactly equal summed forces at
every geometry. This follows from copy symmetry and the linear
expectation of the common load operator. For \(N_2\) dimers per
copy in the outer mode, the flat reference stiffness in that mode
is \(4aN_2 E_*\). The leading source load is
\(\epsilon E_*\sin(2\alpha)\), so their common selected
outer-mode shift is
\[
u_2^*=-\frac{\epsilon}{8a N_2}+O(\epsilon^2),\qquad u_1^*=0 .
\]
Both sources therefore excite the same nonzero curvature response
in this static model. The force equality also gives identical
moving-cut geometry contributions.

The tagged vacuum inner occupation is \(p(u)=
[1+\cos(\pi/3-u)]/2\). Its rotated value is
\(p(u)+d(u)=[1+\cos(\pi/3-u+2\alpha)]/2\).
At zero deformation \(p=3/4\) and \(d=-1/4\). The two-copy
restricted state in B is a mixture and includes correlations
between the copy labels. For its entropy use the joint reduced
state and the Hessian formula, with the one-copy binary Hessian
\(g=d^2/[p(1-p)]\). At the common selected geometry,
\[
S_B(u_2^*)-S_A(u_2^*)=\epsilon^2/12+O(\epsilon^3)
\quad\text{in nats}.
\]
The common \(O(\epsilon)\) motion does not change the leading
quadratic difference. Untagged vacuum dimers contribute equally
to both preparations. This is an exact first-order match in the
moving-cut model and a calculable finite-amplitude difference.
The localized dimer pulse has no field wavelength or Lorentzian
stress tensor. The separate continuum benchmark supplies the
smooth long-wavelength check.

## Disposition

For these preparations the equal-stress or equal-force screen
passes at the order relevant to Jacobson's first variation.
Their second-order entropy difference is outside that criterion.
The first-order lattice match follows from copy symmetry, so it is
a control. It gives no evidence that CVM matches the conformal
modular response for independent profiles in a single field, or
that it dynamically enforces entropy balance. Matching the full
stress is stronger than matching total energy, and a future test
should compare first-order slopes before using finite-amplitude
entropy differences as evidence.
