# EX-GC159-I — Two radial curvature modes

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-H](moving_cut_source_comparison.md)

## Result

Two radial geometry modes distinguish equal-energy sources in different bands.
Two sources within the outer band still select exactly the same spatial curvature
profile and produce different entropy changes. The second geometry degree of freedom
recovers coarse radial information. It remains insufficient at the cut.

## Fixed-area geometry with spatially varying curvature

Use \(A\) for the proper area enclosed by a circular orbit, and let
\(\phi\) have period \(2\pi\). Specify a rotationally symmetric metric by
its perimeter function \(P(A)\):
\[
ds^2=\frac{dA^2}{P(A)^2}+\left(\frac{P(A)}{2\pi}\right)^2d\phi^2 .
\]
The proper area measure is \(dA\,d\phi/(2\pi)\). In a sufficiently small
deformation of the flat disk, the region \(A<V\) is the geodesic disk of
fixed area \(V\); its proper radial distance is obtained from \(dr=dA/P\).
Choose
\[
P(A)=\sqrt{4\pi A}[1+u_1 f_1(A)+u_2 f_2(A)] .
\]
The smooth dimensionless profiles \(f_1,f_2\) have disjoint radial supports
and equal one on their respective annular plateaus. The first plateau is
well inside the disk. The second includes \(A=V\) and the entire range
needed for the cut-crossing dimers. Set both profiles to zero near the
origin and outside the two bands. The choices of profiles and annuli
are geometry inputs.

The Gaussian curvature follows from \(K=-P_{rr}/P\), with \(r\) the
proper radial coordinate. Equivalently,
\[
K(A)=-\tfrac12(P^2)_{AA}
=-4\pi\sum_i u_i(2f_i'(A)+A f_i''(A))+O(\|u\|^2).
\]
Here the profile derivatives are with respect to \(A\). The two
curvature perturbations have disjoint supports, so they can be
distinguished by measuring the spatial profile. Curvature occurs
in the transition zones of each mode. Each compact deformation
has zero integrated curvature perturbation over its support, since
\((P^2)_A\) returns to its flat value at both ends. This model describes
curvature redistribution in an assigned metric family. There is no
prediction of an asymptotic conical deficit.

## Matter, static selection and the quantum cut

Place \(N_i\) independent radial dimers in plateau \(i\). There are
no dimers in the transition zones. The endpoints are separated by
fixed proper radial distance \(\ell\). Choose the plateaus wide
enough to contain those endpoints under small variations. In the
outer band the centers are sampled with uniform proper-area
intensity \(N_2/W_2\), where \(W_2\) is the center band's area.
Equal-area source strata in that band have equal fixed counts as
in GC159-H. Hold the sampled area coordinates fixed during changes
of geometry.

Each dimer in plateau \(i\) uses the same Hamiltonian as GC159-H,
with the local geometry amplitude \(u_i\):
\[
h_i=-E_*e^{-a u_i^2}
      [\cos(\theta_0-u_i) Z+\sin(\theta_0-u_i) X],
\qquad \theta_0=\pi/3,\quad E_*,a>0.
\]
There is one excitation per dimer. At zero source the ground
energy is \(-\sum_i N_i E_*e^{-a u_i^2}\). It selects the flat
reference with a positive diagonal Hessian \(2aE_*\operatorname{diag}
(N_1,N_2)\). The local dependence of the hopping and the static
selection by matter force are assumed, with no bare geometry
energy or prescribed entropy criterion.

On the outer plateau \(P(r)\) is affine in \(r\), because
\(P P_A=2\pi(1+u_2)^2\). If the cut is at \(r=R\), the area of
the annulus of possible split centers is exactly
\[
\int_{R-\ell/2}^{R+\ell/2}P(r)\,dr=\ell P(V).
\]
The inside subsystem contains precisely the orbital endpoints
inside the disk. With \(f(\theta)=H_2((1+\cos\theta)/2)\), the
mean of the individual vacuum entropies is
\[
\overline S_0(u)=C(1+u_2)f(\theta_0-u_2),
\qquad C=N_2\ell\sqrt{4\pi V}/W_2.
\]
The inner dimers are entirely inside, and their joint pure states
do not contribute. The mean includes an explicit moving-cut
response. Its vacuum slope in \(u_2\) is \(C(f_0-f'_0)\), with
\(f_0=H_2(3/4)\), \(f'_0=(\sqrt3/4)\ln3\). It is about \(0.08662C\),
as in GC159-H. The candidate is already nonstationary in that
vacuum direction. The source comparison below tests an additional
obstruction independently of this slope.

## Three equal pulses

At each location apply the same number-conserving pulse
\(e^{-i\epsilon Y}\) to exactly \(M\) dimers, with \(M\le \min(N_1,N_2)\).
Choose the locations and counts before the deformation:
1. The inner plateau, with the dimers wholly inside the disk.
2. The outer plateau, with all selected dimers strictly inward of the split window and wholly inside the disk.
3. The same outer plateau, with all selected dimers strictly in the split window.

Small deformations leave the chosen strata in those classifications,
while other dimers can cross the moving quantum cut. All three pulses
inject \(2M E_*\sin^2\epsilon\) at the flat reference. As in GC159-H,
the pulse is maintained relative to the instantaneous ground state,
and the force is calculated by varying the Hamiltonian with the
prepared state held fixed in that derivative.

Write \(M_i\) for the number pulsed in plateau \(i\). The two mean
force equations decouple. The solution near zero is
\[
u_i^*=-\frac{M_i\sin(2\epsilon)}
 {2a[N_i-M_i+M_i\cos(2\epsilon)]}
=-\frac{M_i}{aN_i}\epsilon+O(\epsilon^3).
\]
A pulse confined to one plateau leaves the other amplitude zero.
All three shifts are computed with the same matter rule.

| Pulse | Curvature profile excited | Direct first-order entropy slope |
|---|---|---:|
| Inner plateau | Inner mode only | \(0\) |
| Outer plateau, wholly inside | Outer mode only | \(0\) |
| Outer plateau, split by cut | Same outer profile as the preceding pulse | \(2M f'_0\) |

Thus the inner and outer loads can be distinguished by the curvature.
The two outer pulses have identical selected \((u_1,u_2)\) for any
sufficiently small pulse, despite their different locations relative
to the cut. Their exact mean entropy difference at that geometry is
\[
\overline S_{\rm split}-\overline S_{\rm inside}
=M[f(\theta_0-u_2^*+2\epsilon)-f(\theta_0-u_2^*)]
=2M f'_0\epsilon+O(\epsilon^2).
\]
The difference is independent of the vacuum entropy slope. Even
an improved vacuum preparation with stationary entropy would leave
this equal-geometry witness if the two prepared sources still
had the same force and distinct direct entropy changes.

## Disposition

The two-mode candidate passes radial discrimination between its
two bands and fails the entropy test within the outer band. It
prescribes the geometric profiles and couples independent dimers
only to their band amplitude. There is no actual metric evolution,
relativistic stress tensor or independently calibrated Newton
coupling. The positive vacuum energy Hessian refers to static
geometry selection.

For a linear source space with load operator \(L\), nonsingular
static Hessian \(B\), and active geometry response \(-B^{-1}L\),
an entropy response that depends on source information outside
the row span of \(L\) will produce an equal-geometry mismatch.
Adding modes can remove a particular witness. The present result
shows why modal counting alone is insufficient. A further candidate
would need a source-dependent geometry with radial resolution
tested on held-out nearby preparations, and an independently
motivated entropy calculation for that same state and geometry.
No simulation was needed for this screen.
