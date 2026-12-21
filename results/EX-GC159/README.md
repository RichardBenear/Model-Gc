# EX-GC159: entanglement stationarity from a nonlocal discrete rule (EXPLORATORY)

CVM, our construction. Owner for the analytical phase: ChatGPT / Codex. Closure: PI only.

- Plan, question, forbidden inputs, entropy distinction and success criteria: [`spec/EX-GC159_plan.md`](../../spec/EX-GC159_plan.md)
- Assumptions audit (stage 1): [`assumptions_audit.md`](assumptions_audit.md)
- Log entry: [`explore/LOG.md`](../../archive/explore_LOG_to_2026-12-21.md)

Status 2026-12-19: analytical audit and proposed success criteria committed. PI approved the criteria and 0 core-hour analytical budget. Eight analytical candidates, a general source screen, and a matched-stress benchmark are complete. No numerical run has been authorized.

[First analytical candidate](relational_hopping_analysis.md) is complete. It provides graph feedback in a symmetric toy case and fails to establish general stationarity. No numerical run was made.

[Second analytical candidate](fixed_volume_entanglement_analysis.md) tests actual spatial volume and boundary area in a flat cell block. A matter perturbation separates energy equilibrium from entropy stationarity.

[Third analytical candidate](curved_triangulation_analysis.md) shows that a matter-weighted flip creates intrinsic curvature at fixed spatial area. The boundary entropy misses the curvature response of a fixed-area geodesic disk.

[Fourth analytical candidate](moving_geodesic_cut_analysis.md) computes the quantum entropy of a moving geodesic cut. A smooth matter-selected curvature response leaves a nonzero entropy gradient at fixed source.

[Fifth analytical candidate](shared_fermion_response_analysis.md) uses one connected fermion Hamiltonian for curvature selection and entropy. Joint vacuum stationarity makes its geometry force vanish at first order.

[Sixth analytical candidate](curvature_coupling_screen.md) passes the nonzero curvature-force screen. Its independent matter sources fail to give first-order entropy balance.

[General source screen](general_source_screen.md) derives a zero-force source from vacuum entropy stationarity and identifies how a restricted source space or moving quantum cut changes the test.

[Moving-cut source comparison](moving_cut_source_comparison.md) finds distinct entropy changes for equal curvature loads prepared at two radial locations.

[Two radial curvature modes](spatial_curvature_response.md) distinguish sources in different bands, with an equal-curvature entropy mismatch within the outer band.

[Matched-stress benchmark](matched_stress_benchmark.md) compares smooth conformal preparations and a moving-cut control. The entropy distinction begins at second order.

[Quadratic amplitude test](quadratic_amplitude_test.md) compares coherent phases, energy and entropy in E, F and H. A pure quadratic channel survives in F with mode-dependent sign.

[Counted gap response](counted_gap_response.md) distinguishes changes of clock rate from spatial strain and gives a conditional integrated-stress cancellation for isolated bound systems.

[Discrete stress cancellation](discrete_stress_cancellation.md) derives the exact static stress weight and evaluates the residual using archived single and bound-knot energies.

[Stress and entanglement equilibrium](stress_entanglement_equilibrium.md) checks the weighted stress identity and the archived GC127 spatial curvature response.

[Entropy and curvature normalization](entropy_curvature_normalization.md) reconstructs the GC127 spectrum from GC120 and checks the conditional fixed-volume balance.

[Uniform response audit](uniform_response_audit.md) separates counting, mean symmetry and sample fluctuations and identifies a coordinate-dependent relaxation step in GC151.

[Paired relaxation test](paired_relaxation.md) uses GC141 coordinate changes to isolate the GC151 update error and test an intrinsic step on flat geometries.

[Numerical geodesic check and matched pilot](numerical_geodesic_pilot.md) reproduces GC151 relaxed seed 0 and measures its corrected uniform response.

[Uniform response sensitivity](uniform_sensitivity.md) separates strain, probe and finite-period effects for GC151 relaxed seed 0.

[Multi-size uniform shear](P2d/README.md) separates probe noise from variability among 23 independent point sets and reports the finite-period comparison.

[Paired uniform and ripple archive analysis](P3/README.md) checks covariance, cross-probe controls and the wavelength dependence of the residual.

[Localized shear tests](P4/README.md) compare two translated bands, their coupling and sensitivity to the mass-cell volume prescription.

[Spatial averaging and gapped bands](P5/README.md) tests 62 locations, finite gaps and sensitivity of the nonuniform response to mass-cell volumes.

[Volume-counting audit](P6/README.md) distinguishes event counts from integration weights and derives exact normalization checks for the signed vacuum response.

[Equal-event construction](P7/README.md) gives a smooth curved example and an alternating-layer counterexample to a universal effective geometry.

[Shared transport](P8/README.md) passes short periods and a rotated test. Longer slabs expose a fixed-range limitation.

[Vacuum connection relaxation](P9/README.md) identifies a pause for some separated scales. Free exchange continues through it and eventually erases curvature.

[Local matter probes](P10/README.md) approach common transverse coefficients with increasing scale separation. Finite projection errors persist even on smooth backgrounds.

[Matter feedback](P11/README.md) gives stable shear from maintained directional stress. The exterior depends on the vacuum energy and isotropic sourcing remains open.

[Rest response](P12/README.md) finds a nonzero massive transfer-gap derivative and a conditional instability. Microscopic concentration remains a competing explanation.

[Finite size](P13/README.md) bounds microscopic concentration in the P12 scalar model and tests the smooth-action refinement limit.

[Counting limits](P14/README.md) finds no intrinsic contrast cap. Fixed neighbouring ratio limits still permit a shrinking deformation under P13 refinement.

[Induced vacuum reconnection](P15/README.md) compares the GC127 projection with a nonlinear small-box determinant and occupied gap. Spatial resolution remains limiting.

[Resolved profiles and constrained stationarity](P16/README.md) reproduces GC129 and finds an allowed fixed-volume descent in a shape direction omitted by P12.

[Static continuation](P17/README.md) follows a 64-layer branch at fixed mean shape and identifies a remaining uniform reaction.

[Matter stress balance](P18/README.md) checks the clock and spatial forces required to replace the signed P17 source and boundary reactions.

[Mass and geometry](P19/README.md) compares a generated fermion gap, inertia and clock response, with 16 field relaxation checks on P17 backgrounds.

[Dynamical mass](P20/README.md) tests a symmetry-preserving fermion attraction, collective readjustment and fixed-gap ripple costs.

[Geometric exchange](P21/README.md) tests whether the P17 planar fluctuations can generate the P20 scalar gap.

[Vacuum composition and stability](P22/README.md) compares the fermion and Maxwell determinants and tests the static saddle against clock and wave response.

[Clock and shift](P23/README.md) compares mixed time-space and static perturbations and audits the scalar constraint interpretation.

[Displacement identity](P24/README.md) tests coordinate coupling and equal-eigenvalue transport at unequal spatial and time momentum.

[P25 contact counting and signed mass audit](P25/README.md) separates density weighting, an analytical threshold bound in a comparison model and the intrinsic Wilson criterion. See the [research baseline](../../CVM_research_status.md).

[P26 torsion and mass](P26/README.md) checks the axial contact, scalar sign, shared normalization, self-consistency and the intrinsic Wilson operator.
