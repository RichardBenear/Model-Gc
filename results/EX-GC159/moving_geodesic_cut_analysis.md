# EX-GC159-D — Quantum entropy of a moving geodesic cut

Exploratory analytical result, 0 simulation core-hours. ChatGPT / Codex.
[Plan](../../spec/EX-GC159_plan.md) · [Curved triangulation analysis](curved_triangulation_analysis.md)

## Result

This candidate computes the entropy of a geometry-defined cut and gives a smooth, independently
selected curvature response. It fails the stationary-entropy criterion. The geometry and source
contributions are separately nonzero. Their sum along the relaxed branch vanishes to first order
only for a specific relation between independent microscopic couplings. Even that relation
leaves a nonzero entropy gradient for an independent shape variation at fixed source.

## Geometry and discrete quantum subsystem

Use a two-dimensional cone with total angle \(\beta=2\pi-\delta\), where \(\delta\) is the apex
angle deficit. Piecewise-flat sectors can realize this continuous family with variable edge
lengths. The cone is an assigned metric family. Choose the central geodesic disk by its proper
spatial area \(V\). Its radius and perimeter are
\[
R=\sqrt{2V/\beta},\qquad P=\sqrt{2\beta V}.
\]
The inside algebra consists of the orbitals whose endpoints are inside the disk.
It changes as the geometry changes.

Use \(N\) independent dimer centers uniformly distributed in proper area in an annulus of
area \(W\) containing the cut. Hold the two enclosed areas defining the annulus fixed.
Equivalently, draw the enclosed-area coordinate \(u=\beta r^2/2\) uniformly between fixed
endpoints and the normalized polar angle uniformly on \([0,1)\). Reuse those coordinates
if comparing the same sample at different deficits. Each dimer has endpoints at \(r\pm\ell/2\)
along its radial geodesic. Assume the annulus contains \([R-\ell/2,R+\ell/2]\) throughout the
variation, and endpoints stay away from the apex. Radial orientation about the chosen center
and the finite hopping distance \(\ell\) are modeling inputs.

Each dimer has one excitation in the ground state of
\(H=(\Delta(q)/2)Z-JX\), with \(J>0\), \(\Delta(q)=\Delta_0-\mu q\), and a small dimensionless
external source parameter \(q\). Put \(z(q)=\Delta(q)/(2J)\). Write
\[
p(z)=\tfrac12(1+z/\sqrt{1+z^2}),\qquad
F(z)=-p\ln p-(1-p)\ln(1-p),\qquad
F'(z)=-\operatorname{arsinh}(z)/(1+z^2)^{3/2}.
\]
A split dimer contributes \(F(z)\) to the reduced-state von Neumann entropy. A dimer entirely
inside or outside contributes zero. The crossing probability for each center is exactly
\[
p_{\rm cut}=\frac{1}{W}\int_{R-\ell/2}^{R+\ell/2}\beta r\,dr=\frac{\ell P}{W}.
\]
Thus the mean of the physical entropies of the individual pure-state realizations is
\[
\overline S(V,\delta,q)=\frac{N\ell}{W}P(V,\delta)F(z(q)).
\]
The perimeter dependence follows from the orbital cut and the reduced states. No perimeter
entropy term is inserted in the Hamiltonian. This is a mean over geometry samples of separate
quantum entropies. The entropy of a mixed state formed by forgetting the samples is a different
quantity. At finite \(N\), the crossing number is binomial at each fixed geometry and changes
in steps for a single sample. The smooth derivative below belongs to the ensemble mean.
The relative counting fluctuation is \(\sqrt{(1-p_{\rm cut})/(Np_{\rm cut})}\).

## Independent curvature selection

Place a finite number of additional dimers on an inner circle of fixed proper area \(V_c<V\),
with endpoints far enough inside that none cross the probe boundary. Each core dimer spans
a fixed fraction of that circle by arc length, so its separation along the arc is
\(d(\delta)=d_0\sqrt{1-\delta/(2\pi)}\). The core hopping is taken to peak at a
source-dependent bond length,
\[
J_c(d,q)=J_{c0}\exp[-(d-d_0(1-\lambda q))^2/(2\sigma^2)].
\]
Here \(\sigma,J_{c0}>0\), and \(\lambda\) is dimensionless. This is an assumed
overlap law for matter dimers, independent of the probe entropy. The annulus dimers have
curvature-independent energies because the radial hopping length and number are fixed.
The core energies \(-\sqrt{\Delta_c^2/4+J_c^2}\), at fixed core detuning \(\Delta_c\), select
the preferred bond length by static ground-energy minimization. Their length Hessian is
positive at the maximum of \(J_c\), giving a local energy minimum in \(\delta\).
This prescription adds no bare gravitational energy.

On the branch near zero deficit with \(1-\lambda q>0\),
\[
\delta_*(q)=2\pi[1-(1-\lambda q)^2],\qquad P_*(q)=P_0(1-\lambda q).
\]
Positive \(\lambda q\) gives a continuous positive deficit and a shorter perimeter.
The geometry law contains neither the entropy of the test disk nor the Einstein equation.
The common external parameter changes both the preferred core distance and the detuning
of the annulus dimers. This is a perturbation of a Hamiltonian with assumed couplings.
It is not a calibrated energy-density perturbation of a fixed relativistic quantum theory.

## Two separate tests of stationarity

**Along the energy-minimizing branch.** Normalize the linear entropy change by
\(C=N\ell P_0/W\). At the flat reference,
\[
\frac1C\frac{d\overline S(V,\delta_*(q),q)}{dq}\bigg|_{0}
=-\lambda F(z_0)-\frac{\mu}{2J}F'(z_0).
\]
The first term is the geometric response and the second is the source response.
For the simple choice \(z_0=1,\ \lambda=1,\ \mu=J\), these terms are approximately
\(-0.4165\) and \(+0.1558\). The residual is approximately \(-0.2607\).
Balance on this branch would require \(\lambda=-(\mu/2J)F'(z_0)/F(z_0)\),
approximately \(0.374\) with the other two choices held fixed. Nothing in the energy law
enforces it. The candidate uses \(\lambda=1\), with no fit.

**Independent fixed-area geometry variation.** At fixed \(q\), vary \(\delta\) around the
selected geometry within the same allowed family. Then
\[
\left.\partial_\delta\overline S\right|_{V,q}
=-\frac{\overline S}{2(2\pi-\delta)}.
\]
It is nonzero even at \(q=0\), where the flat cone is a strict local energy minimum.
This variation is permitted by the finite core energy. Tuning the response along the source
branch would still fail this test. Neither calculation relies on the sign of a finite
topology jump.

## Controls and limits

- Set \(\lambda=0\). The source changes the entanglement while the selected geometry stays flat.
- Set \(\mu=0\). The core still selects curvature, and the moving cut gives the perimeter
  contribution alone.
- Set the annulus hopping to zero at positive detuning. Cut-crossing dimers have a product
  ground state and contribute no entanglement. Curvature selection in the core is unaffected.
- Keep the sample labels or permute them. The cut and entropy depend on geodesic endpoints.
  This checks label independence within this cone family.

This is an explicit negative for the independent core and annulus couplings. The radial
dimer ensemble is tied to one apex and one spatial slicing. The calculation establishes
neither a universal area density nor a Lorentzian evolution law. The static energy Hessian
does not test relaxation or propagating modes. There is no stress tensor or independent
Newton coupling with which to score the Einstein constraint. The next rule would need a
physical relation between the curvature-selecting degrees of freedom and the state across
the moving cut, including the independent fixed-source entropy test. A numerical calculation
of this candidate would only reproduce the analytic formulas.
