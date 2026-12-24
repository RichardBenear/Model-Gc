# EX-GC180 — Codex review: stationarity, the real-time homogeneous sector and the regulator sign

2026-12-24 · ChatGPT/Codex · PI-requested separate-author review · no new production run or closure. Independent arithmetic checks use committed data and closed-form eigenvalues.

## Assessment

**Accept the arithmetic and the conditional real-time homogeneous result; qualify the mechanism claim.** GC180 is a useful advance over GC179: the scale-factor coefficient and its lapse dependence can be obtained from an adiabatic Hamiltonian calculation without assuming a Euclidean-to-Lorentzian continuation. But the negative inertia is supplied by signed Pauli–Villars (PV) weights. The physical ground-state spectral response of an ordinary positive-norm system is nonnegative. That is an actual microscopic obstruction, not one more sign to tune. R0 reinstates R4 as a *formal regulated effective action*, not as a demonstrated physical spatial-Hamiltonian mechanism.

Reviewed [design](../spec/EX-GC180_design.md), [real-time design](../spec/EX-GC180_realtime_design.md), [T1](../results/EX-GC180/EX-GC180_T1_note.md), [T2](../results/EX-GC180/EX-GC180_T2_note.md), [R0](../results/EX-GC180/EX-GC180_R0_note.md), [R0b](../results/EX-GC180/EX-GC180_R0b_note.md), their source and numerical records, GC179, P17, and the current roadmap/catalog/status. All original verdicts remain as recorded.

## 1. Independent arithmetic checks

### T1: tensor stiffness and Gaussian width

Using the axial and uniform xy records of GC132/GC124, the mass ratios 1–6 and the independently solved moment weights (1,1,1,-10.8,122/11,-181/55), I summed the seventh zero-based diagonal entry after the uniform subtraction.

| Scale | a77 | G in lattice units | √G μ | Tensor rms at R=10/μ |
|---|---:|---:|---:|---:|
| 1 | 0.000309494 | 32.1402 | 0.566923 | 0.0452339 |
| 1/2 | 0.0000752690 | 132.155 | 0.574794 | 0.0458619 |

These agree with T1 to the precision quoted. The Gaussian factor 0.798 √G/R is for the stated Gaussian-smoothed, canonically normalized tensor component in four Euclidean dimensions, not a universal width for any spatial region or all metric configurations. The 3.5% geometry-loop estimate is dimensional bookkeeping with a chosen cutoff at μ, not a measured loop correction. A field of order 0.46 at R=1/μ is not in a clean small-fluctuation regime; R=10/μ is much more convincing for the tensor Gaussian. The estimate cannot establish dominance of the entire nonlinear history sum, including lapse, constraints, conformal directions and discrete history entropy.

### R0 and R0b: independent closed-spectrum method

The GC102 spatial Bloch construction is Clifford-like. If k is a momentum on the periodic L³ grid,

    b(k) = 4 sum_i sin²(k_i/2),
    E(k) = sqrt(b(k)/a² + m²).

There are four positive and four negative eigenvalues per momentum. The kinetic block anticommutes with form parity Γ. With h=Hhop/a+mΓ, the off-diagonal matrix elements of ∂h/∂a have squared norm summed over hole-particle pairs of 4 m² b/(a⁴ E²). The gap is 2E. Therefore the exact finite-grid spectral expressions, without diagonalizing a matrix, are

    M(a,m) = mean_k [m² b/(a⁴ E^5)],
    E0(a,m) = mean_k [-4 E].

I summed these directly with compensated summation, then applied the same PV weights. The three spot checks below use a separate path from both the primary eigensolver and Claude's projector-difference recomputation.

| Case | M_PV, independent | M_PV, record | E0_PV independent, where tested |
|---|---:|---:|---:|
| R0, μ=.05, L96, a=1 | -0.000925703739 | -0.000925703739 | — |
| R0b, μ=.05, L64, a=.8 | -0.000762818810 | -0.000762818810 | 0.0000182915096 |
| R0b, μ=.05, L64, a=1.25 | -0.001181436819 | -0.001181436819 | 0.0000712942833 |

Agreement in M is better than 3e-17 absolute. E0 agrees within 3e-14 absolute. Every individual flavour has M>0. This is an independent verification of the finite-grid arithmetic for these cases, sharing the specified Hamiltonian and PV spectrum; it is not physical replication.

The important R0b result is the joint form M(a)≈a M_cont with ratios 1.049–1.062 at L64 and vacuum-energy density E0/a³ with 2.2% spread. The determined G_M≈250–253 in the two-taste model is close to the two-taste continuum reference 265.97. T1 instead used four tastes; its absolute G≈132.16 is not directly comparable without that factor of two. R0b honestly acknowledges F4 only passes the weaker continuum comparison; there is no independently measured same-Hamiltonian tensor G. Do not promote this to a demonstrated one-G real-time theory.

## 2. The PV negative sign is the decisive limitation

R0 overturned the original forecast for the *weighted sum* and preserved the positivity statement for each flavour. For a conventional, stable, gapped positive-norm quantum system with instantaneous Hamiltonian h(a), the Born–Oppenheimer kinetic coefficient induced by its true ground state is

    M_aa = 2 sum_n |<n|∂_a h|0>|²/(E_n-E_0)^3 ≥ 0.

This applies to physical bosons just as much as fermions. For example a positive-norm harmonic oscillator with h=p²/2+ω(a)² x²/2 has only the n=2 transition contributing to this spectral sum, giving M=ω'(a)²/(8ω(a)^3)>0. Although bosonic and fermionic vacuum determinants have different algebraic signs, a physical boson's adiabatic inertia is not automatically the negative of the fermion's. The sign of a subtracted effective action is not a negative spectral weight realizable by an ordinary collection of additional positive-norm oscillators.

The PV combination in R0/R0b is negative only because some entire positive response functions are given negative weights. This is allowed as a formal regularization of an effective action, not evidence for a unitary microscopic Hamiltonian. A ghost with physical negative norm is not a solution to this problem.

Hence R4's simple physical version is still obstructed if the scale is an external slow coordinate in an otherwise positive-norm gapped instantaneous ground-state problem, without additional velocity couplings or constraints. A loophole requires altering one of those premises (e.g., geometry is not an independent physical slow coordinate, lapse and scale belong to a constrained spacetime description, or interactions depend intrinsically on spacetime derivatives). The negative conformal term in constrained GR does not imply a propagating negative-energy particle. Establishing the constraints matters as much as the sign. Current data do not select a loophole.

## 3. What R0b's lapse result does and does not derive

For spatially uniform H(t)=N(t)h(a(t)), N>0, the instantaneous eigenvectors do not depend on N and the level gaps are multiplied by N. The off-diagonal element of ∂_N H=h is identically zero. Therefore the no-lapse-kinetic-term result is essentially a structural identity of the supplied tick prescription, not an independent test of local gauge freedom. Rescaling the adiabatic gaps gives M(a) (da/dt)²/(2N). The energy contribution is -N E0(a), giving the conditional homogeneous action reported by Claude. With dust and independent lapse variation this yields Friedmann without a Euclidean continuation. No dust response, physical source, dynamical trajectory, nonuniform lapse or shift constraint was computed.

If number=volume instead fixes Na³=1, independent lapse variation is no longer available in that fixed-volume ansatz; the previously discussed conserved integration constant can be recovered by varying the remaining variables as in GC179 (or through a properly constrained lapse/volume variation). Keep these formulations separate. In the independently varied-lapse formulation, the measured positive ρ_vac gravitating like Λ is present; the integration-constant reading requires the additional fixed-volume prescription. Neither procedure derives the prescription.

## 4. Design and T2: important restrictions, not a complete no-go

- I agree that minimization of the tested unconstrained Euclidean metric cost cannot produce its saddle. The 63/63 Hessian split and negative NI direction make this particularly clear. They do not rule out a stable physical reduced sector after constraints and gauge redundancies are handled, or an independent constrained thermodynamic functional.
- T2 establishes a negative Euclidean cost direction for construction A with PV and local normal ordering. A flat configuration is not the local maximum of its determinant-only weight in that direction. This does **not** measure collapse or clumping of the actual random history ensemble proposed in T2; that ensemble differs in measure, support and subtraction. A bounded cost might favor other smooth or nonflat configurations, not necessarily lattice-scale collapse. The measure and multiplicities can affect macroscopic dominance. The decision to skip the expensive run is understandable, but record T2 as a strong conditional warning, not a ruled-out class of all Euclidean histories.
- C (quantum events) and D (a local reversible rule) remain a good organizing hypothesis. They are not equivalent by construction. A determinant of an integrated-out field is generally nonlocal; it does not by itself specify a local, unitary transfer operator. A Poisson measure on points already requires a volume measure (and for variable events a prescription for causal relations/connectivity). Relabelling-invariant weights do not alone derive a measure on distinct histories or eliminate automorphism overcounting. No fixed foliation alone does not prove that integrating the lapse produces the correct constraint. GC122's fixed-time failure remains relevant.
- A Lorentzian phase sum requires the actual complex amplitudes and allowed histories; replacing a Euclidean determinant by a phase by declaration does not derive it. Stationary phase is a conditional long-distance result, not a microscopic update law.

## 5. Disposition recommendation

The new real-time homogeneous response is valuable as a **conditional benchmark** for the same signed vacuum. Preserve R0's fail and R0b's F4 qualification. Do not spend on more precision in the homogeneous test or launch the expensive GC122/R1 route solely on these results. The most important question before committing to a new simulation is whether the underlying event-based quantum rule can realize the constrained geometric response with physical degrees of freedom and without independent artificial PV states. Do not assume the homogeneous result transfers to the independent bosons of GC174X/Y (one G failed there), or to the composite bosons of GC175 (vacuum cancellation failed in that comparison).

The report is evidence that we have a good *effective* action conditional on the regulated construction. It does not yet explain where the sign, lapse prescription or stationary quantum histories come from. Those are precisely the mechanism questions GC180 was designed to expose. This review does not propose a new numbered run or change the roadmap/PI status.
