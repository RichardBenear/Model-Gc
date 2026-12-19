# EX-GC159-F — Curvature coupling screen

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-E](shared_fermion_response_analysis.md)

## Result

The candidate has a statically stable flat reference, stationary disk entropy, and a
nonzero first-order curvature-force operator. It passes the screen that eliminated
GC159-E. The two test sources produce opposite curvature shifts and equal nonzero
first-order entropy changes. The failure is now in the relation between the source
and entropy, with curvature response independently present.

## Geometry and one connected Hamiltonian

Use the fixed-area conical disk and \(u=P/P_0-1\) from GC159-E. Its signed deficit
is \(\delta=2\pi[1-(1+u)^2]\), so \(\delta'(0)=-4\pi\). Small positive and negative
\(u\) are allowed. Two inside and two outside orbitals form two rings at fixed
enclosed areas on opposite sides of the cut. Within the range tested, the disk
moves with the geometry and its orbital membership remains fixed.

The even and odd azimuthal modes \(s=\pm1\) have Hamiltonian blocks
\[
h_s(u)=s b\,I+J(u)\sigma_x+(m+s g u)\sigma_z,\qquad
J(u)=J e^{-a u^2}.
\]
The upper diagonal is the inside orbital. Take \(J,m,a,g>0\) and
\(0<b<e=\sqrt{J^2+m^2}\). In real space the \(b\) term hops between the two
orbitals on each ring. The \(s g u\) term gives opposite curvature derivatives
to those hops on the two rings. The \(J(u)\) term links each inside orbital to
its outside counterpart. The graph is connected already at \(u=0\).
At half filling near the reference, the two lower states remain occupied.

The opposite curvature couplings and the overlap envelope centered at \(u=0\)
are assumed modeling choices. They were chosen to allow a nonzero curvature
operator with a stationary vacuum. They do not follow from an event rewrite
rule. There is no separate geometry energy, source-dependent retuning of the
Hamiltonian, entropy weight, or gravitational constraint in the model.

## Vacuum screen

Write \(e_s(u)=\sqrt{J(u)^2+(m+s g u)^2}\). The same filled-band state gives
\[
E_0(u)=-\sum_s e_s(u),\qquad
S_0(u)=\sum_s H_2\!\left(\tfrac12[1-(m+s g u)/e_s(u)]\right),
\]
with \(H_2(p)=-p\ln p-(1-p)\ln(1-p)\). The Fourier transform acts separately
within the inside and outside rings. Each inside mode contributes the binary
entropy of its occupation, so this is the reduced-state entropy of a pure
many-body vacuum.

Reversing \(u\) exchanges the two eigenvector contributions to the entropy and
the two \(e_s\) in the energy. The scalar shifts \(s b\) sum to zero at half
filling. It follows that \(E_0'(0)=S_0'(0)=0\), while \(h_s'(0)=s g\sigma_z\).
The static energy Hessian is
\[
K=E_0''(0)=\frac{4aJ^2}{e}-\frac{2g^2J^2}{e^3}.
\]
It is positive when \(2ae^2>g^2\). This checks stability under static variations
of the one shape coordinate. There is no evolution law for the geometry.

## Independent source preparations and geometry response

At the same Hamiltonian, rotate the occupied lower state in either mode by a
small real amplitude \(\epsilon_s\) toward the upper state. Choose the upper
state phase so that \(\langle +|\sigma_z|-\rangle=J/e\) in each block at
\(u=0\). These are independent pure Slater determinant perturbations. For a
single rotation the excitation energy is \(2e\sin^2\epsilon_s\). The
coherence changes the expectation of the curvature operator at first order.
An excitation amplitude is not a relativistic energy density.

To first order, the quasi-static response is the vanishing of the ground-state
energy gradient plus the prepared source contribution to the generalized force.
With the state varied independently of the geometry in computing that force,
\[
\Delta\langle \partial_u H\rangle
=2g(J/e)(\epsilon_+-\epsilon_-)+O(\|\epsilon\|^2),
\qquad
u_*=-\frac{2gJ}{eK}(\epsilon_+-\epsilon_-)+O(\|\epsilon\|^2).
\]
The omitted response of the first-order source force to \(u_*\) is of second
order for a smooth preparation. The vacuum's response to \(u\) is already
included in \(K\). This calculation gives a static susceptibility, without
asserting that a coherent source settles or persists under free evolution.

## Entropy response

At the flat reference let \(p=(1-m/e)/2\) and
\(L=\ln[(1-p)/p]=2\operatorname{arsinh}(m/J)>0\). Each rotated mode changes
its inside occupation by \((J/e)\epsilon_s\) to first order. Hence the entropy
change along the selected branch is
\[
\Delta S_* = L(J/e)(\epsilon_++\epsilon_-)+S_0'(0)u_*+O(\|\epsilon\|^2)
            = L(J/e)(\epsilon_++\epsilon_-)+O(\|\epsilon\|^2).
\]
Stationarity of the vacuum with respect to the allowed fixed-area variation
makes its geometric contribution zero at first order on this branch.

| Preparation | Linear curvature response | Linear entropy change |
|---|---|---|
| Rotate mode \(+\) only | \(u_*=-2gJ\epsilon/(eK)\) | \(+LJ\epsilon/e\) |
| Rotate mode \(-\) only | \(u_*=+2gJ\epsilon/(eK)\) | \(+LJ\epsilon/e\) |
| Rotate both equally | Zero | \(+2LJ\epsilon/e\) |
| Rotate with opposite amplitudes | \(u_*=-4gJ\epsilon/(eK)\) | Zero |

For example, \(J=m=g=a=1\) and \(b=1/4\) give \(K=3/\sqrt{2}\).
The first two \(u_*/\epsilon\) values are \(-2/3\) and \(+2/3\).
Both entropy slopes are \(\sqrt{2}\operatorname{arsinh}(1)\).
Turning off \(g\) kills the curvature response while the matter entropy
slopes persist. Setting \(m=0\) instead gives a vanishing linear entropy
response from maximal binary entropy. That saturation supplies no
nonzero balance. At zero perturbation the vacuum remains at the flat
reference.

## What to screen in further candidates

For a fixed-area coordinate \(u\) and a weak independently prepared source
\(\rho'\) at a reference with positive \(K\), define the source load
\(F(\rho')=\operatorname{Tr}(\rho'\partial_u H)\). Let \(M(\rho')\) be the
direct first-order entropy response at fixed geometry. The response along
the selected branch is \(M-S_0'F/K\). A model claiming a nontrivial
cancellation for a class of sources needs the same relation between
these two linear functionals throughout that class. Here they are
proportional to the sum and the difference of the two amplitudes,
respectively. The equal-amplitude control has zero load and nonzero
entropy response. It rules out proportionality even before imposing
\(S_0'=0\).

For the smooth single-entropy comparison used here, a stationary
\(S_0\) makes the geometric contribution vanish at first order on the
selected branch. A future model that splits a geometric area term from
a state term would need to define those variations independently and
justify the admissible joint variations. This result concerns the
present static screen and its independent source class. It does not
exclude a constrained matter–geometry theory with a different set of
admissible variations. No universal area density, stress–energy source,
Newton coupling or Einstein constraint is scored by this candidate.
No simulation is needed to decide this screen.
