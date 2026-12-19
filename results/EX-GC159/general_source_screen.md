# EX-GC159-G — General zero-force source screen

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-F](curvature_coupling_screen.md)

## Result

For a finite gapped quantum system with a fixed subsystem, a stationary
vacuum entropy and a first-order entropy-sensitive reduced state imply
an explicit source that changes entropy while exerting zero linear
force in every allowed geometry direction, provided the source belongs
to the permitted preparation space. The result follows from the same
positive inverse gap operator that governs the response of the vacuum.
In GC159-F it selects the equal-amplitude perturbation already found
by direct calculation.

## Assumptions and response operators

Let \(H(u)\) be a smooth finite-dimensional Hamiltonian. The real
coordinates \(u_i\) already parameterize the fixed-volume geometries.
Work at a reference \(u=0\) with a normalized, unique gapped ground state
\(|0\rangle\) and energy \(E_0\). Suppose the tensor factor
\(\mathcal H_A\) used to define the inside stays fixed through this family.
Assume the vacuum reduced state \(\rho_A\) is positive definite on that
factor, so its entropy derivative with respect to small state changes
is well defined.

Define the orthogonal projector \(Q=I-|0\rangle\langle0|\), and let
\(R=Q(H-E_0)^{-1}Q\), with the inverse taken on the excited subspace.
It is Hermitian and strictly positive on that subspace. Use a real
inner product \((x,y)=\operatorname{Re}\langle x|y\rangle\) for source
directions. Define
\[
v_i=Q(\partial_i H)|0\rangle,\qquad
w=Q(K_A\otimes I_{\bar A})|0\rangle,\qquad K_A=-\ln\rho_A.
\]
For a normalized preparation with first-order state variation
\(|x\rangle\perp|0\rangle\), the source load (minus the force) and direct
entropy slope are respectively
\[
F_i(x)=2(v_i,x),\qquad M(x)=2(w,x).
\]
The entropy formula follows by differentiating
\(-\operatorname{Tr}(\rho_A\ln\rho_A)\) and using
\(\operatorname{Tr}\delta\rho_A=0\). The quantum state is held fixed
when the geometry force operator is evaluated. No energy constraint,
entropy weight, or gravity coefficient is used to define these observables.

## Stationarity gives a zero-force witness

Differentiate the ground-state eigenvalue equation in a phase convention
with \(\langle0|\partial_i0\rangle=0\). Projection onto the excited
subspace gives \(\partial_i|0\rangle=-Rv_i\). Because the inside factor
is fixed, the vacuum entropy derivative comes entirely from the state:
\[
\partial_i S_0=-2(w,Rv_i).
\]
If the vacuum entropy is stationary in all the allowed geometry
directions, then \((w,Rv_i)=0\) for every \(i\). For \(w\ne0\), choose
\[
|x_*\rangle=\frac{R|w\rangle}{\|R|w\rangle\|}.
\]
The pure family \((|0\rangle+\epsilon|x_*\rangle)/\sqrt{1+\epsilon^2}\)
has the required tangent. Hermiticity and positivity of \(R\) give
\[
F_i(x_*)=0\quad\text{for every }i,\qquad
M(x_*)=\frac{2(w,Rw)}{\|Rw\|}>0 .
\]
This follows without assuming one geometry coordinate or a free-fermion
Hamiltonian. Conversely, for a nonzero \(v_i\), the tangent proportional
to \(Rv_i\) has zero entropy slope and a nonzero load in direction \(i\).
The two responses cannot be proportional on a source space containing
the zero-force witness.

For a nonsingular static energy Hessian \(B\), the selected linear
geometry displacement is \(-B^{-1}F(x)\). The witness therefore shifts
none of the allowed geometry coordinates at first order, while its
entropy changes at first order. Positivity of \(B\) is needed for a
stable static vacuum. It is not needed for the operator identity.
The witness's total energy above \(E_0\) starts at order
\(\epsilon^2\), as for every coherent pure tangent at an energy
eigenstate. The result concerns first-order state and force responses.
It does not classify these preparations as classical mass sources.

## Direct check in GC159-F

In GC159-F let \(|p_\pm\rangle\) denote the two single-mode promotions.
They have equal excitation gaps \(2e\). With the phases used in that
study, the curvature vector is proportional to
\(|p_+\rangle-|p_-\rangle\) and the entropy vector is proportional to
\(|p_+\rangle+|p_-\rangle\). More explicitly,
\[
v=\frac{gJ}{e}(|p_+\rangle-|p_-\rangle),\qquad
w=\frac{LJ}{2e}(|p_+\rangle+|p_-\rangle).
\]
The modular operator of the inside reduced state acts on the vacuum
with only these projected one-promotion components. The inverse gap
operator is \(1/(2e)\) on both components. Thus \(x_*\) is precisely the
equal-amplitude direction in the two-source calculation. The opposite
combination supplies the converse control. The two promotions conserve
particle number and both are independently admitted in GC159-F.

## How to apply the screen outside this example

**Restricted preparation spaces.** Let \(T\) be the real tangent
space of physically admissible sources. Test whether \(x_*\) is in
\(T\). If not, project \(w\) and all \(v_i\) onto \(T\), then subtract
from the projected \(w\) its component in the real span of the
projected \(v_i\). A nonzero residual is an admissible zero-force
witness. A zero residual clears this necessary test, with any required
coefficient matching still to be checked. Restrictions on \(T\) must
come from the model's state-preparation or constraint rules. As a
control, a local unitary confined to the inside or outside preserves
the entropy exactly, so such preparations alone can make the test
insensitive. If \(w=0\), all first-order entropy responses vanish
in the full tangent space and the test supplies no nontrivial balance.

**Geometry-dependent subsystem.** If a model defines a differentiable
identification of states across changing cuts, write the vacuum derivative
as \(\partial_i S_0=b_i-2(w,Rv_i)\). Here \(b_i\) is the explicit cut
contribution from varying the subsystem with the state held fixed in the
chosen identification. Stationarity then gives \(F_i(Rw)=b_i\), rather
than zero. For a lattice cut that gains or loses orbitals in discrete
steps, such a derivative needs a stated limiting or averaging procedure.
GC159-D's ensemble perimeter law illustrates where an explicit cut
response can come from. No entropy formula for a general moving cut is
assumed here.

## Disposition

This rules out nontrivial first-order balance for the stated fixed-subsystem
class when the independently prepared witness is allowed and the static
response has a nonsingular Hessian. It does not establish a general
obstruction to Jacobson's constrained joint variations. Models with a
moving factor, restricted preparation space, degeneracy, or a different
continuum limit require a separate analysis. The next discriminating
design change is to supply an independently defined moving quantum cut
and an admissible source rule, then measure the explicit cut response
and run the projected source test. Another fixed-factor hopping design
with arbitrary coherent sources would face the same identity.
