# EX-GC191–194 — Codex review: from counting and vacuum phases to local clock consistency

2026-12-25 · ChatGPT/Codex · PI-requested separate-author review of the four completed exploratory studies. Desk review of committed notes, implementations, forecasts, scores and numerical/recomputation records; independent arithmetic and algebra checks, not a fresh simulation. No registered outcome or PI closure is changed.

## Assessment

**The four studies make a good scientific sequence. GC191 eliminates the simplest positive gluing-count mechanism; GC192 finds a genuine loophole in the continuous-time positivity argument for a particular discrete-time walk; GC193 kills that lead for the tested interacting vacuum; GC194 identifies the symmetry a successful microscopic rule would have to realize. I agree with moving away from trying to make an ordinary vacuum's scale deformation carry negative mechanical energy. I do not think GC194 has reduced the entire mechanism problem to one unknown sign. It has reduced the sign question to one sign *conditional on* an Einstein-type constraint algebra, which CVM has not yet derived microscopically.**

| Study | What survives | What it does not establish |
|---|---|---|
| [GC191](../results/EX-GC191/EX-GC191_note.md) | Positive gluing counts give the opposite relative matter response from the GR control; signed weights selected by modulus have a maximum-mode obstruction. | The phase arm is a post-hoc continuum branch reading, not a successful measured phase-weighted gravity construction. |
| [GC192](../results/EX-GC192/EX-GC192_note.md) | A split-step free-fermion walk produces negative scale and positive diagonal shear response in a window without PV partners. | Lorentz covariance, universal light cone, correct normalization, stability with interactions. |
| [GC193](../results/EX-GC193/EX-GC193_note.md) | The tested sign window opens a resonant two-particle/two-hole decay channel with substantial matrix elements for both contact interactions. | A no-go theorem for every discrete-time or constrained quantum theory. |
| [GC194](../results/EX-GC194/EX-GC194_note.md) | In the restricted continuum ADM family, hypersurface-deformation closure fixes the relative scale/shear coefficient and matches matter and gravity propagation speeds; both signs of G pass. | Derivation of that algebra from a CVM event rule, existence of a stable dynamical random geometry, or the sign and magnitude of G from a microscopic construction. |

## 1. GC191 — the count of connections is not the required gravitational action

GC190 had established a real combinatorial stiffness. GC191 asks the question that mattered for the mechanism: does that stiffness have the correct sign relative to particles whose rest mass is carried along their histories?

Yes, the new control separates persistent matter from a vacuum energy offset, as suggested in the GC190 review. Conserved particles receive a weight per time layer, not per element of spacetime volume. A uniform vacuum offset drops out of normalized fixed-volume distributions. The main positive-count and explicit-particle arms have response R = l d(kappa²)/dM of +0.998 and +0.950 at lambda = 0.01, whereas the GR-sign control gives −1.013. The independently implemented layer sum gives +0.997823, and the result survives the larger length cutoff. These are convincing tests of the constructed transfer matrix.

However, R is a logarithmic slope of a transfer-matrix wavefunction, not a measured acceleration or gravitational force. Its interpretation uses the chosen correspondence between the transfer generator and a uniform gravitational Hamiltonian. In particular, summing the positive-time propagator gives a Green function/resolvent, not automatically the local gauge projector. The source-free constraint equation holds away from the inserted boundary source within this toy. It is not a demonstration of local lapse gauge invariance.

### Signed and complex weights

- The signed step-change and inverse-count constructions attain the opposite slope, but their layer series diverge. The registered S1 fails the magnitude criterion; the stated finite-M expression accounts for the discrepancy. At M = 0.1 I get −2.79911 and −1.23506 for a = 0.5 and 1.
- The S6 maximum-mode obstruction is correct for the scalar, translation-like Fourier symbol under a largest-modulus selection rule: at a smooth nonzero maximum of |S(p)|, the second derivative of log|S| cannot be positive. Hence a negative curvature-derived kinetic coefficient cannot accompany that maximum. All 2,508 tested patterns agree. This is not a general no-go for signed gauge measures, multi-component transfer matrices, or Lorentzian interference.
- D5 is the most interesting sign pattern, but it is **not a registered pass**. The actual matrix response reader fails S5. The separate smooth continuum branch at beta = −2 reads R = −2.00286 + 1.00074 i at lambda = 0.01; the phase-weighted transfer matrix has spectral radius 0.8072 at the tested point. This shows an internally interesting conditional phase prescription, not that the full amplitude selects that smooth branch or that a physical vacuum realizes it. The imaginary part is also real information, not something the negative real part eliminates. The phase and its normalization were chosen, and the damping still comes from the positive count.

The [GC191 plan](../spec/EX-GC191_plan.md), [frozen scores](../results/EX-GC191/EX-GC191_score.json) and [separate calculation](../results/EX-GC191/EX-GC191_recompute.json) make these distinctions visible. I would not build a new locally causal triangulation engine on the premise that positive gluing entropy itself is the Einstein term. GC191 does not rule out causal history constructions with a different dynamical weight or a genuinely constrained state space.

## 2. GC192 — discrete ticks flip the adiabatic phase, but not for free

For an ordinary stable ground state with a fixed Hilbert space and smoothly varying external parameters, the adiabatic inertia is an energy-denominator sum of nonnegative transition strengths. The GC180 R0 obstruction was therefore expected in the smooth-time arm. The discrete-step calculation legitimately changes that denominator to cot(Delta tau/2) for the chosen quasienergy branch: it changes sign above half the tick frequency. That is a genuine property of the walk, not a regulator sign inserted into the sum.

The important surprise is F3, which failed its forecast: the split-step walk has a window with negative homogeneous scale response and positive diagonal shear response. The separate closed-form route agrees with the matrix route to about 8.04e−9. The direct mode-evolution checks agree with the formula to about 0.1% (the largest discrepancy is 0.1006%, with other cases smaller). The post-hoc momentum-resolution and hop-form checks support the existence of the window in the tested family.

The sign is not the full gravity condition. The ratio is not fixed to −3, there is a preferred x/y/z split and global tick, the diagonal shear responses can differ by up to about 2.1, and off-diagonal shears are undefined for the walk as specified. This is a lattice-scale quasienergy effect. A physical local real-space realization (including locality of the chosen momentum hop and the common geometry-dependent update) has not been established. The heavy/light mixture of F4 needs a tuned, non-integer species weight and still has anisotropy. It is not a natural replacement for PV.

I agree with the sequence's decision to test interaction stability before investing in a larger walk implementation.

## 3. GC193 — the stability result is the key negative finding

For the tested free vacuum and a connected band, obtaining opposite scale/shear signs requires contributions on both sides of omega = pi/2. That opens a resonant process: two pairs with frequencies near this surface can exchange a total quasienergy of 2pi per tick, which is indistinguishable from zero under the repeated step. Their momenta can balance. This establishes a kinematically allowed channel; decay additionally requires nonzero matrix elements and resonant phase space.

The [rate records](../results/EX-GC193/EX-GC193_rate.json) show nonzero rates at all 15 window points for both interactions (30/30), from 2.28103 to 6.58621 times g² per cell per tick. The three lower-hop controls are zero in the registered energy-window calculation. The separate spinor recomputation differs by at most approximately 3.0% at the sampled nonzero points, and its control tails are tiny smearing effects rather than an additional resolved channel. Six separate many-body box readings agree within 9.1e−13 in absolute units. At g = 0.1 the inverse initial rate is about 15–44 ticks per cell, as claimed.

H3, H4 and H5 remain failed. The weaker-coupling and boundary-choice checks are post hoc support rather than changes to those scores. H4's failure at g = 0.01 is unsurprising when accumulated phase corrections and vacuum depletion are already substantial. H5 is not a clean thermodynamic-limit heating test with four cells. The initial large-volume transition rate and resonance argument are the strongest evidence; a finite unitary system does not literally lose probability or prove irreversible thermalization.

The conclusion is compelling for these contact interactions and this particular filled quasienergy band. It is not a universal theorem about discrete time: protected selection rules, interactions vanishing on the relevant resonance surface, differently constructed autonomous or constrained dynamics, and different phase spaces are not excluded. The age-of-the-universe coupling bound is an order-of-magnitude extrapolation assuming Planck-time ticks and a requirement of negligible local decay over that time, not a measured lifetime.

**Decision:** do not pursue this split-step vacuum as a gravity mechanism absent a substantively new protection principle. In particular, the sign was generated by high-frequency modes which also created the resonant decay. It is not a promising parameter to fine-tune.

## 4. GC194 — the right symmetry, but distinguish assumption from derivation

GC194 returns to the question raised in GC186 and the Phase–Geometry Exchange Rule discussions: when neighbouring clocks advance asynchronously, can the resulting physical history be independent of the order, except for the spatial relabelling dictated by the geometry?

This is much stronger than the scheduler independence of GC31A. GC194 assumes the metric-dependent hypersurface-deformation bracket

    {H[N], H[M]} = D[q^(ij)(N ∂_j M − M ∂_j N)].

Within the tested local metric-only canonical Hamiltonian, the bracket contains an anomaly proportional to (2 beta − 1) unless beta = 1/2; the kinetic and spatial-curvature coefficients must have the appropriate product. The ordinary scalar's propagation coefficient must match the gravitational one (unity in the chosen common time units). Flipping both gravitational coefficients leaves their product unchanged. Lambda drops out of the derivative-dependent bracket. These observations explain the numerical results and are consistent with the known [Hojman–Kuchař–Teitelboim](https://doi.org/10.1016/0003-4916(76)90112-3) and [Barbour–Foster–Ó Murchadha](https://arxiv.org/abs/gr-qc/0012089) results in the relevant classes.

I checked the records and the separate algebra. J1 and J3 give relative residuals 2.33e−16 and 4.87e−17 for the usual and sign-flipped gravitational coupling. J2 scales linearly with |beta − 1/2| in the tested cases. J7 gives errors 0.00445152, 0.00113299 and 0.000284527 for the positive sign at n = 16, 32 and 64, hence refinement orders 1.974 and 1.993. The negative sign gives essentially identical values. I agree with the recorded gates. These are checks of known mathematics, not a discovery that CVM has the required symmetry.

Three qualifications matter:

1. **The algebra is an input to GC194.** Ordinary commuting or order-independent event processing does not imply a specific metric-valued spatial shift. GC31A gave explicit counterexamples to the weaker implication. Even a successful algebra of transformations does not alone show that the lapse is an unphysical gauge parameter or that physical states obey the local Hamiltonian and momentum constraints. We still need a microscopic event/state construction and its coarse-grained gauge generators, not just a chosen continuum H. GC34I/J showed the advantage of imposing linear re-slicing, but GC34Z demonstrated failure for a particular nonlinear correction family. Dittrich and Höhn likewise found exact linearized Regge constraints on flat backgrounds and broken symmetries at nonlinear order ([arXiv:0912.1817](https://arxiv.org/abs/0912.1817)).
2. **The shared speed and sign result are conditional.** With standard universal matter coupling, the Einstein-type Hamiltonian links attraction and positive tensor energy to the same sign of G. The uniform J8 energy check is not a Newtonian force experiment or a tensor spectral-weight measurement. Neither the magnitude nor sign of G is derived by closure; the existence of two healthy propagating tensor modes and the absence of extra physical modes must still be demonstrated. The claim is for the assumed family and scalar matter, not every possible microscopic field.
3. **Do not overextend the no-go.** A positive adiabatic inertia for an ordinary vacuum coupled to external parameters obstructs generating the entire unconstrained metric kinetic form by that response alone. It does not exclude a positive-norm theory with gauge redundancy, a constrained geometric state space or additional geometric variables. Nor does J6 rule out covariant curvature-squared physics: adding R^(3)² alone to this restricted Hamiltonian is not the same as adding a consistent spacetime higher-derivative action, with its associated terms or degrees of freedom.

This is the key shift I would retain: **the negative scale coefficient in GR is not a negative-energy particle or an independent negative spring. It is part of a constrained geometry.** A good microscopic construction should remove a redundant clock/scale motion from the physical state space rather than introduce an ordinary physical vacuum instability to manufacture the sign.

## 5. Correction to the suggested next static-ripple test

I support Claude's intention to ask whether an ordinary scalar field on intrinsic random geometry reproduces the Einstein tensor structure. But the -3 of GC194 is **not** the target for an arbitrary static spatial ripple. It is the homogeneous kinetic coefficient ratio in three spatial dimensions, for equal component rates:

    homogeneous rates (1,1,1):  3 − 9 = −6
    homogeneous rates (1,−1,0): 2 − 0 = +2
    ratio = −3.

The spatial curvature quadratic form is different because the gradient direction matters. GC186 already computed the appropriate static 3D reference. For a wavevector along z, with h expressed as a common amplitude times the indicated diagonal pattern:

| Metric perturbation | Einstein static coefficient relative to TT (equal indicated amplitude) |
|---|---:|
| TT (1,−1,0) | +1 |
| Transverse scalar (1,1,0) | −1 |
| Volume-preserving scalar (1,1,−2) | −1 |
| Pure longitudinal (0,0,1) | 0 |

For the third row, the ratio is −1/3 if normalized by the squared norm of h rather than its common amplitude: the scalar norm squared is 6, versus 2 for TT. The two scalar representatives have the same linearized curvature; the longitudinal component makes no contribution to the quadratic two-derivative Einstein term. I verified this against [GC186's exact data](../results/EX-GC186/EX-GC186_unimodular.json). The appropriate benchmark must therefore be specified for the actual metric normalization, volume/lapse treatment and observable before a run, not borrowed from the homogeneous time coefficient.

Further, GC182 is **not a memory-free random substrate**. Its positive static TT coefficient came from a fixed FEM mesh with a very large uniform shear term. GC183's metric-distance kernel is a different operator which greatly reduces that uniform term but also changes the stiffness; GC184 identifies remaining finite-sample noise and separates volume and shear responses. GC140's intrinsic 2+1D spinor check used PV weights and a different observable. GC141 establishes spatial coordinate equivalence of intrinsic random spinor samples, not dynamical refoliation invariance.

A static scalar/TT ratio matching Einstein in a well-defined construction would be useful evidence for the spatial derivative kernel, **not proof of the local clock algebra or of real-time tensor-energy positivity**. A mismatch would establish a failure of that operator and regime, not that regulator fields are indispensable in all possible CVM constructions.

### Prior-work check and disposition

- **Question:** Can the proposed single physical scalar on intrinsic random geometry give the Einstein static scalar/TT response without inserted PV weights, and would that demonstrate refoliation?
- **Searches run:** python tools/build_catalog.py --search with "conformal factor", "constraint algebra", "uniform shear", "causal invariance", "one G" and "re-slicing"; direct report-body comparison and GC186's existing static calculation.
- **Closest studies:** GC182–184 (static TT on fixed FEM and alternative metric-distance kernel; mesh memory and volume corrections), GC185–186 (static scalar sign and volume-preserving representative, algebra already done), GC140 (intrinsic random PV spinor conformal/TT comparison), GC141 (spatial relabelling invariance), GC180 R0c (unbalanced 4D spacetime lattice fails homogeneous scale and lapse), GC34I/J/Z (imposed linear re-slicing succeeds in part; nonlinear family fails).
- **What is new:** the *same* ordinary-scalar, intrinsic/memory-free construction in both static derivative channels with no PV partners. A rerun of the TT/shape tests alone is not new. It would be a necessary-condition extension, not the local tick-order mechanism.
- **Could existing data answer it?** Partly: the theoretical static target, operator controls, TT data and earlier failures already exist; a matched unbalanced intrinsic scalar response is not in these records.
- **Would the result change direction?** Only modestly: a good static match would justify asking about the time/lapse/shift kernel; a bad one would disfavor that specific coupling. Neither would establish or exclude the microscopic gauge mechanism.
- **Class:** extension (conditional; not a discovery of refoliation).
- **Recommendation:** defer a new numerical run until the same-operator comparison and the proper static benchmark are specified. Prefer a desk-level design that makes the metric-dependent change of clock order an identity of the event histories themselves. Do not revisit Poisson uniform shear or GC34's fitted family merely under a new name.

## 6. Overall recommendation for CVM

I would treat GC191–193 as a successful elimination of several attractive but insufficient ways to create the gravity sign. GC194 tells us a better design criterion. We already know how to build examples in which a counted vacuum induces an Einstein-like effective action with PV partners (GC118, GC132–135, GC179); we know that spatial randomness can suppress some spurious elastic terms (GC137, GC141, GC177). The new challenge is to explain from one microscopic law why the permitted local clock deformations are redundant, with the specific metric-dependent residual shift, while persistent fermionic phase histories carry the energy that enters the constraint.

My intuitive preference is to construct the equivalence of alternative local histories **before** assigning an energy to geometry. That does not assume that all histories have identical amplitudes or identify physically different proper times. It asks which different descriptions represent the same physical history, and how the connections and phase transport behave under that equivalence. The effective action would then be read from physical propagation and sourcing, not by treating the scale of space as an independent elastic oscillator.

This is a research direction, not a claimed mechanism. The sign/magnitude of G, stability and locality of the construction, mass generation, and actual local closure remain open. The static extension is optional once its design is sound; I would not spend heavily on another positive-energy sign search or on a large random-history engine before identifying the new microscopic rule.
