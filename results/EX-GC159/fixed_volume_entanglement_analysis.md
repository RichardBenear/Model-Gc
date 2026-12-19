# EX-GC159-B — Fixed-volume geometry and entanglement

EXPLORATORY. Analytical work by ChatGPT / Codex under the approved 0 core-hour budget.
[Plan](../../spec/EX-GC159_plan.md) · [Assumptions audit](assumptions_audit.md)

## Result

A discrete spatial region with a well-defined volume, boundary area and quantum subsystem
can have a strict local vacuum-energy minimum where entanglement is stationary. For the
candidate below, a small matter perturbation moves the energy minimum and leaves a nonzero
first-order entropy gradient there. Thus the equilibrium selected by this rule fails the
joint matter–geometry entropy test. This is a counterexample for the specified rule.

## Spatial cells and quantum rule

Take a block of \(n^3\) rectangular cells. Its edge lengths are \(L e^{s_i}\) for axes
\(i=x,y,z\), and its cell dimensions are \(L e^{s_i}/n\). The \(s_i\) are shape variables.
Restrict to \(\sum_i s_i=0\), so the block has proper spatial volume \(V=L^3\) in the
assigned flat spatial metric. Its boundary area is independently measured as
\(A=2 L^2\sum_i e^{-s_i}\). The equality of volume follows from the lengths, with neither
entropy nor a gravity constraint used. The block and adjoining cells share the same
affine deformation.

Place \(M=2n^2\) disjoint matter dimers for each axis, one per cell face on the two faces
normal to that axis. Each dimer has one orbital inside and one outside, with separate
orbital labels where faces meet. Choose the endpoints two cell steps apart along the
normal. The distance read from the cell lengths is \(d_i=d_* e^{s_i}\), with \(d_*=2L/n\).
Hopping spans nonadjacent cells. Each dimer has a single excitation and a two-level
Hamiltonian
\[
H_i=\frac{\Delta_i}{2} Z-J_i X,\qquad
J_i=J_{\rm pref}\exp(-d_i/\xi),\qquad \xi=4d_* .
\]
The operator \(X\) exchanges the excitation across the cut. Exponential falloff is an
assumed overlap law, and the chosen range and detuning give a simple analytic example.
At the cube let \(J=J_{\rm pref}e^{-1/4}>0\). Set \(\Delta_i=2J\) in the reference state.
Apply a small external change \(q\) to \(\Delta_x\), so
\(\Delta_x=2J+q\) and \(\Delta_y=\Delta_z=2J\). The detuning is held fixed when testing
shape variations. This anisotropic matter perturbation is a diagnostic and supplies
neither a continuum stress tensor nor an Einstein source.

At a fixed shape take the joint matter ground state. For slowly varying classical
shape variables use a local minimum of the matter ground energy at the given volume
as the geometry-selection rule. This is an adiabatic equilibrium assumption. There is
zero bare gravitational energy in the model, and no entropy objective, Einstein
equation, prescribed \(G\), or entropy density in the selection rule. The choice of a
flat affine geometry and its physical lengths is an input.

## Exact quantum entropy and equilibrium response

The dimer ground energy is \(E=-J_i\sqrt{1+z^2}\), where \(z=\Delta_i/(2J_i)\).
For each interior orbital the occupation probabilities are \(p\) and \(1-p\), with
\(p=(1+z/\sqrt{1+z^2})/2\) up to exchange. The state at fixed shape is a product of pure
dimers, so the block von Neumann entropy is \(S_{\rm ent}=M\sum_i F(z_i)\), where
\(F(z)=-p\ln p-(1-p)\ln(1-p)\). This uses the positive reduced density matrix of the
interior orbitals. It counts neither configurations nor links in place of entropy.

Set \(s_x=t\), \(s_y=s_z=-t/2\). Reflection of the \(y,z\) axes preserves the matter
perturbation, and the local minimum near the cube is unique. To see this, write
\(x=d_*/\xi=1/4\). At \(s_i=0,\Delta_i=2J\), the single-dimer derivatives are
\[
E_{ss}=\frac{J}{\sqrt{2}}(x-\tfrac32 x^2)=\frac{5J}{32\sqrt{2}}>0,\qquad
E_{s\Delta}=-\frac{x}{4\sqrt{2}}.
\]
The common first derivative drops out on \(\sum_i ds_i=0\). The shape Hessian of
the total energy is positive on that plane, and remains positive for small \(q\).
In the symmetric direction, energy minimization gives
\[
t_*(q)=-\frac{2E_{s\Delta}}{3E_{ss}}q+O((q/J)^2)
      =\frac{4q}{15J}+O((q/J)^2).
\]

At \(q=0\), the entropy is stationary by the same permutation symmetry.
Write \(b=\operatorname{arsinh}(1)\). Then
\(F'(1)=-b/(2\sqrt{2})\) and \(F''(1)=-1/4+3b/(4\sqrt{2})\).
Chain differentiation at the cube gives
\[
S_{s\Delta}=\frac{F''(1)+F'(1)}{8J},\qquad
S_{ss}=\frac{F''(1)+5F'(1)}{16}.
\]
These are single-dimer derivatives. The constrained reference entropy Hessian is
negative because \(F''(1)+5F'(1)<0\). For nonzero \(q\), independently vary \(t\)
at fixed volume and fixed detuning around the geometry selected by the energy:
\[
\left.\frac{1}{M}\frac{\partial S_{\rm ent}}{\partial t}\right|_{t_*(q)}
 =\left(S_{s\Delta}-S_{ss}\frac{E_{s\Delta}}{E_{ss}}\right)q+O((q/J)^2)
 =-\frac{3+b/\sqrt{2}}{80}\frac{q}{J}+O((q/J)^2).
\]
The leading coefficient is nonzero. The sign reverses with \(q\). Both matter detuning
and geometry enter the entropy, yet their variations at the selected geometry fail to
cancel. Equivalently, the entropy extremum shifts by
\(-2S_{s\Delta}q/(3S_{ss})\), which differs from the energy-minimizing shift.

## Controls and interpretation

| Check | Outcome |
|---|---|
| Zero source, \(q=0\) | Shared stationary shape follows from symmetry. |
| Freeze the shape, or decouple \(J_i\) from \(s_i\) | Interior orbitals can remain entangled. The matter term then produces no selected shape response. |
| Turn off all crossing hops with positive detunings | The reduced state is pure and the entropy vanishes identically. |
| Relabel cells and orbitals with the same distances and cut | Geometry and entropy are unchanged. This check concerns permutations. |
| Fixed volume after perturbation | Holds exactly in the allowed shape family. \(A(t)=6L^2+\tfrac32L^2t^2+O(t^3)\). |

The fixed volume is spatial, and the interior has an explicit quantum subsystem. The
shape remains intrinsically flat throughout. The finite block is a rectangular
diagnostic with assigned lengths, a chosen cut, and a chosen time for ground-state
preparation. It supplies neither local curvature nor a Lorentzian causal response.
The number of dimers at the boundary is fixed by the mesh incidence, so this calculation
also leaves a universal physical area density open. The positive Hessian shows static
energy stability in the allowed shape variables. No shape time evolution is specified.
The geometry-response criterion involving curvature and independently calibrated \(G\)
is untestable in this model.

The candidate fails the nontrivial stationarity criterion. One way to screen a candidate
that does have curvature is to compare its mixed derivatives before running it. For
independent volume-preserving shape coordinates, a nonsingular constrained energy
Hessian \(E_{ss}\), and a common stationary reference, the linear residual is
\(S_{sq}-S_{ss}E_{ss}^{-1}E_{sq}\). Vanishing would need an identity from the microscopic
rule or a controlled limit. This toy has no such identity. Computing it numerically
would reproduce the analytic counterexample. No simulation was run.
