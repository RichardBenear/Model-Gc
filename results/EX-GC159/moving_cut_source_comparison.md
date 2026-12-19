# EX-GC159-H — Moving quantum cut and equal-force sources

EXPLORATORY. Analytical work by ChatGPT / Codex, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-G](general_source_screen.md)

## Result

The moving boundary makes an explicit, calculable contribution to the entropy variation.
Two pulses on the same Hamiltonian nevertheless exert identical curvature forces and produce
different first-order entanglement changes. The mismatch holds independently of the vacuum
entropy gradient and the static geometry susceptibility.

## Geometry and source-independent Hamiltonian

Use a two-dimensional conical region. Its central disk has fixed proper area \(V\), and
its perimeter is \(P=P_0(1+u)\), where \(P_0=\sqrt{4\pi V}\) and
\(\delta=2\pi[1-(1+u)^2]\) is the angle deficit. The cone is a supplied metric family.

Put \(N\) radial dimers of geodesic length \(\ell\) in a band of fixed proper area \(W\).
Draw centers in the enclosed-area coordinate with mean density \(N/W\), and transport
these coordinates with the metric. The band contains the full cut-crossing window and
stays away from the apex. The interior subsystem consists of the orbital endpoints
inside the geodesic disk. Individual dimers can enter or leave the set split by the cut.
Use stratified sampling with fixed counts proportional to stratum area. Choose two
equal-area strata, each containing \(M>0\) dimers. One lies strictly inside the split
window and the other lies strictly on its interior side, such that every dimer there
is fully inside the disk. These classifications persist for sufficiently small \(u\).
The remaining strata complete the band with the same mean density.

Each dimer has one excitation and is governed by
\[
h(u)=-E(u)\,[\cos\theta(u) Z+\sin\theta(u) X],\qquad
E(u)=E_* e^{-a u^2},\qquad \theta(u)=\pi/3-u,\qquad E_*,a>0.
\]
Here \(Z\) distinguishes the inner and outer orbital, and \(X\) exchanges them.
The common energy envelope and angular response to curvature are assumed
matter couplings. They are independent of the source label and cut entropy.
No extra geometry energy or entropy objective is used. Static geometry
selection is by mean force, specified below.

## Explicit entropy contribution of the moving cut

At fixed geometry the vacuum is a product of pure dimer ground states.
A split dimer contributes \(f(\theta)=H_2((1+\cos\theta)/2)\), where
\(H_2(p)=-p\ln p-(1-p)\ln(1-p)\). The mean crossing number is
\(N\ell P/W\), since the area of the radial center window of width \(\ell\)
about the geodesic radius is \(\ell P\). Thus the mean vacuum entropy,
computed from each realization's reduced quantum state, is
\[
\overline S_0(u)=C(1+u)f(\pi/3-u),\qquad C=N\ell P_0/W.
\]
This derivative exists for the mean. In a finite realization the membership
of the cut can change in steps. The entropy of a mixture over realizations
is a separate quantity.

At the flat reference, \(\overline S_0'(0)=C(f_0-f'_0)\). The explicit
moving-cut term is \(C f_0\). The change in each split dimer state contributes
\(-C f'_0\). Here \(f_0=H_2(3/4)\) and \(f'_0=(\sqrt3/4)\ln 3\).
The flat vacuum energy \(-N E(u)\) has a strict local minimum with
stiffness \(2aNE_*\). Its entropy slope is positive, approximately \(0.087C\).
The vacuum fails the stationarity criterion for the specified couplings.

## Equal-force comparison with independently prepared sources

Use a coherent pulse \(e^{-i\epsilon Y}\) on every dimer in one source
stratum, with \(Y\) the Pauli matrix in the orbital basis. The source
preparation rule is the same for either stratum. The pulse preserves
excitation number and rotates the pure state angle by \(2\epsilon\).
No source is chosen according to the amount of entanglement it produces.
The two locations are selected as diagnostic controls. The same number
\(M\) of dimers is pulsed in each case.

For the static response, prepare the rotated state from the instantaneous
vacuum and evaluate \(\langle\partial_u H\rangle\) with each instantaneous
state held fixed when differentiating the operator. This is a quasi-static
maintained source prescription. It does not assert that the source
persistently realizes that state under autonomous unitary evolution.
The total load is identical for the two preparations at every applicable
\(u,\epsilon\):
\[
F(u,\epsilon)=
-E'(u)[N-M+M\cos(2\epsilon)]+M E(u)\sin(2\epsilon).
\]
Indeed, every pulsed dimer has the same orientation with respect to its
local Hamiltonian. The pulse energy at the flat reference is the same
\(2M E_*\sin^2\epsilon\) for both preparations. The local geometry solution
of \(F=0\) is
\[
u_*=-\frac{M\sin(2\epsilon)}
              {2a[N-M+M\cos(2\epsilon)]}
    =-\frac{M}{aN}\epsilon+O(\epsilon^3).
\]
Positive \(\epsilon\) increases the deficit at leading order. The restoring
force gradient is positive near the reference.

For the interior pulse, each excited dimer is still entirely inside, so
its pure state adds zero to the disk entropy. For the split pulse, each
pulsed dimer contributes \(f(\theta(u)+2\epsilon)\) in place of
\(f(\theta(u))\). At the same relaxed geometry \(u_*\) this gives
\[
\overline S_{\rm split}(u_*,\epsilon)-
\overline S_{\rm interior}(u_*,\epsilon)
=M[f(\theta(u_*)+2\epsilon)-f(\theta(u_*))]
=2M f'_0\epsilon+O(\epsilon^2).
\]
It is nonzero for an arbitrarily weak pulse. The vacuum's implicit
state response and explicit cut response are common to the two
preparations and cancel in this difference. Changing the geometry
stiffness cannot make both entropy slopes vanish. The argument also
applies if a different local angle response makes the vacuum entropy
stationary, provided the split-dimer entropy remains sensitive to the
pulse. This statement is conditional and involves no fit of the rule.

An additional linear control applies opposite pulses of equal size in
the two strata. Their pulse forces cancel exactly at \(u=0\), so the
nearby static solution stays flat. Only the split pulse contributes
a first-order entropy change. The equal-force comparison above already
exposes the mismatch even if the source class permits only positive
pulse amplitudes.

## Disposition

The explicit boundary response is present, but the curvature readout
carries only the total dimer load and loses the source's radial location.
The reduced-state entropy distinguishes that location. Even fixing the
vacuum slope would leave this mismatch in the candidate. The model uses
independent dimers, radial placement, one conical geometry coordinate,
and maintained coherent sources. There is no Lorentzian stress tensor,
independently calibrated \(G\), or dynamical stability check.

A useful screen for future candidates is to compare positive-amplitude
sources with the same curvature response and distinct spatial profiles.
This tests whether the geometry resolves the source information used by
the entropy observable without relying on signed-source cancellation.
A richer geometry with spatially varying curvature and connected matter
could distinguish the two source profiles. Whether it actually produces
the required entropy response would be a separate calculation.
