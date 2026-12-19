# EX-GC159-E — Shared fermion Hamiltonian

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [Moving geodesic cut analysis](moving_geodesic_cut_analysis.md)

## Result

For the connected two-ring Hamiltonian below, simultaneous stationarity of the
vacuum energy and the disk entropy forces every first-order curvature coupling
in the Hamiltonian to vanish. A stable flat reference can satisfy both vacuum
tests, but then an excitation has no linear curvature force. Two pure matter
perturbations with equal injected energy give opposite first-order entropy
changes at that reference. The specified shared-matter candidate fails the
nontrivial response test.

## Geometry and subsystem

Use the fixed-area cone disk from GC159-D. Its perimeter is
\(P(\delta)=\sqrt{2(2\pi-\delta)V}\), where \(\delta\) is the apex angle deficit.
Write \(u=P/P_0-1\), with \(P_0=\sqrt{4\pi V}\). Then
\(\delta=2\pi[1-(1+u)^2]\) and \(\delta'(0)=-4\pi\). The two concentric rings
each have four orbitals, equally spaced in normalized polar angle. Their
radii enclose the prescribed areas \(V_-<V<V_+\). The geodesic boundary and
the orbital locations move with \(u\). Throughout this family the inner ring
belongs to the disk and the outer ring lies outside it. This is a
geometry-defined cut with fixed orbital membership over the tested range.
It does not test the sampling of new crossings or a perimeter law.

Join corresponding orbitals with radial hopping \(J(u)>0\). Use nearest
azimuthal hopping \(+t(u)\) on the inner ring and \(-t(u)\) on the outer ring,
with \(t(u)>0\). The signs and the common curvature dependence for each
class of link are model choices. The graph is connected. The cone family,
orbital placement and hopping functions are supplied. Curvature is selected
by varying \(u\) and minimizing the fermion ground energy at fixed area.
There is no separate geometry energy or entropy weight.

At half filling the Hamiltonian decomposes into four momentum blocks
\[
h_k=J(u)\sigma_x+d_k(u)\sigma_z,\qquad
d_k=2t(u)\cos k,\qquad k=0,\pi/2,\pi,3\pi/2 .
\]
The upper diagonal corresponds to the inner orbital. Write
\(e_k=\sqrt{J^2+d_k^2}\). Occupying each lower band gives a pure Slater
determinant with total energy and disk entropy
\[
E_0=-2J-2\sqrt{J^2+4t^2},\qquad
S_0=\sum_k H_2(p_k),\qquad
p_k=\tfrac12(1-d_k/e_k),
\]
where \(H_2(p)=-p\ln p-(1-p)\ln(1-p)\).
The Fourier transformation acts within each ring, so it does not change
the inside–outside partition. The reduced correlation matrix is diagonal
with eigenvalues \(p_k\) in the inner-ring Fourier basis. Thus the binary
entropy sum is the von Neumann entropy from the same Hamiltonian used for
the energy. The \(d_k=0\) modes each contribute \(\ln 2\).

## Vacuum test for general differentiable hopping functions

With \(r=2t/J>0\), the two dispersive modes contribute equal entropies. The
probability \(\tfrac12(1-r/\sqrt{1+r^2})\) lies below \(1/2\) and decreases
strictly with \(r\). Its binary entropy therefore decreases strictly with
\(r\). In this open parameter range, \(S_0'=0\) implies \(r'=0\).
At that point \(E_0=-2J(1+\sqrt{1+r^2})\) gives
\[
S_0'=E_0'=0\quad\Longrightarrow\quad J'=t'=0
\quad\Longrightarrow\quad h_k'=0\quad\text{for every }k.
\]
Primes denote derivatives in the allowed fixed-area geometry direction
\(u\). This implication holds for any smooth \(J,t>0\) in the stated
two-band family. The two vacuum conditions impose two independent
restrictions on the two hopping derivatives.

If a matter state \(\rho\) is prepared at such a reference with the
Hamiltonian held fixed, its instantaneous force on the geometry is
\(-\operatorname{Tr}(\rho\,\partial_u H)\), with \(H\) the many-body
Hamiltonian. It vanishes for every state at the reference. For a
reference with a strictly positive vacuum energy Hessian \(K=E_0''(0)\),
the linear static shift under an infinitesimal change of state
\(\delta\rho\) would be
\(\delta u=-\operatorname{Tr}(\delta\rho\,\partial_u H)/K\).
It is zero here. A stationary vacuum can have finite stiffness while its
first-order operator for matter sourcing vanishes.

## Stable example and matter perturbations

For an explicit stable reference choose
\(J(u)=J_0 e^{-a u^2}\) and \(t(u)=t_0 e^{-a u^2}\) with \(a,J_0,t_0>0\).
This assumes one overlap envelope centered on the reference perimeter.
Then \(H(u)=e^{-a u^2}H(0)\), the vacuum entropy is constant in this
one-parameter geometry family, and \(E_0''(0)=-2a E_0(0)>0\).
Small excitations with negative total energy expectation still select
\(u=0\) as a strict minimum for a state held fixed during the variation.
There is no temporal relaxation law in this model.

At \(u=0\), rotate the occupied one-particle state in one momentum block
from \(|-\rangle\) to \(\cos\epsilon\,|-\rangle+\sin\epsilon\,|+\rangle\).
Choose the real relative phase so that the inner-orbital cross term is
positive. Leave the other occupied states unchanged. This is a pure Slater
determinant with conserved particle number. It injects the positive
energy \(2 e_k\sin^2\epsilon\) and changes the inner occupation by
\((J_0/e_k)\epsilon+O(\epsilon^2)\). Consequently
\[
\delta S_k=\frac{J_0}{e_k}
    \ln\!\left(\frac{1+d_k/e_k}{1-d_k/e_k}\right)\epsilon
    +O(\epsilon^2).
\]
Here all coefficients are at \(u=0\). The source is a coherent state
perturbation. Entropy changes at order \(\epsilon\), while the total
energy injection starts at order \(\epsilon^2\). The calculation therefore
does not identify \(\epsilon\) with a relativistic energy density.

| Rotation | Injected energy | First-order entropy change | Selected curvature shift in the stable example |
|---|---|---|---|
| \(k=0\) | \(2\sqrt{J_0^2+4t_0^2}\sin^2\epsilon\) | Positive for \(\epsilon>0\) | Zero |
| \(k=\pi\) | Same | Equal magnitude, opposite sign | Zero |
| \(k=\pi/2\), control | \(2J_0\sin^2\epsilon\) | Zero, since \(p_k=1/2\) | Zero |

The first two states are distinct, symmetry-related momentum perturbations.
The third tests the zero slope of binary entropy at half occupation. The
blocks and entropy are unchanged by a simultaneous relabelling of orbitals
and geometry. These controls concern the finite static model.

## Disposition

A single Hamiltonian is sufficient to define both observables. It does not
supply the required relation between them in this family. The static
vacuum passes the derivative tests in the explicit example, but the
vacuum compatibility condition turns off the linear geometry force.
The perturbed states then have an uncanceled entropy variation along
their selected branch. This failure is separate from the absence of a
Lorentzian stress tensor or independent Newton coupling, which leaves the
Einstein constraint unscored.

A future connected candidate can be screened by asking whether the two
vacuum conditions admit a nonzero operator \(\partial_u H\), whether it
has a nonzero matrix element for an admissible source, and whether the
resulting entropy response works for independently chosen sources. A new
term in the Hamiltonian would need an independent physical motivation.
The result here is limited to the two-hopping family, its fixed orbital
membership, and the half-filled ground state. No simulation was run.
