# GC73 independent review — how much of the packet force does the continuum calculation explain?

**Keep the registered verdict of inconclusive.** GC73 nevertheless changes how to read GC72. A continuum version of the project's weak-field equations produces a force ratio below unity for the lowest-stress packet at λ = 4 and tracks the direction of the mass dependence. A below-unity ratio alone is therefore poor grounds for retuning λ. The calculation falls short of establishing that Einstein gravity independently predicts this force or that discretization accounts for none of the residual.

## Reproduction and the validation gate

I reconstructed the nominal λ = 4 ratios for all fourteen calculations from their archived lapse and shift force components. For the decisive fine-grid m = 1.2 packet I also refitted the GC72 rest and moving transverse momentum histories. The table uses the common nominal speed of 0.2. F₁ is the fitted transverse force in lattice units. LAT uses lattice operators in a linear, quasi-static calculation. CONT uses continuum dispersion, sources and kernel in that same approximation.

| m = 1.2 | GC72 evolution | GC73 LAT | GC73 CONT |
|---|---:|---:|---:|
| Rest F₁, λ = 4 | 0.000255993 | 0.000278508 | 0.000278315 |
| Moving F₁, λ = 4 | 0.000249139 | 0.000270557 | 0.000270444 |
| Nominal force ratio at λ = 4 | 0.993294 | 0.991486 | 0.991759 |
| Nominal force ratio at λ = 3.7 | 1.00592 | 1.004486 | 1.005161 |

Against the frozen targets the LAT errors are 0.001804 and 0.001434. Both had to be at most 0.0015. The λ = 4 result exceeds tolerance by 0.000304. CONT's velocity-normalized ratio of 0.99327 falls within 0.002 of the measured 0.99225, as the result note says. That is an informative secondary comparison after the gate failure. These checks verify the arithmetic and GC72 fit. I did not independently evolve the fields or reproduce the GC73 force histories.

## What changes the interpretation

**The ratio hides a larger absolute-force discrepancy.** For the decisive pair LAT overpredicts the rest force by 8.8% and the moving force by 8.6%. Much of this common error cancels on division. That helps explain how the mass trend can be useful even while the absolute response needs work. The roughly constant measured-minus-LAT ratio across seven packets is an observation. One field strength cannot identify its cause. A 5% Gaussian overlap correction to the rest force likewise does not by itself explain a moving-to-rest ratio.

**Part of the agreement depends on which speed enters the comparison.** The initial wave vector is matched across calculations, giving energy-center speeds 0.20715 (CONT) and 0.19487 (GC72). Each version uses its own speed in the primary ratio. If both use the measured lattice speed just for normalization, CONT gives 0.99071 against 0.99225. With each version's own speed CONT instead lies above the measured ratio. Both conventions retain the below-unity result. This sensitivity check changes no registered score. Matching the velocity in the packet preparation as well would address a different physical question.

**The continuum calculation tests a specific reduction of the field equations.** It evolves free spinors, computes an instantaneous scalar potential from energy plus stress trace and an x-directed shift from canonical momentum density, and evaluates their transverse force on the other packet. It also retains a finite Fourier grid, uses a padded periodic kernel and sets the kernel speed to the nominal preparation speed. A separate Einstein–Dirac comparison would need to derive this reduction, including the local symmetric stress-energy source and probe response, or bound the omitted spatial metric, other currents and retardation at the claimed precision. In particular, equality of integrated momenta would not establish equality of local momentum densities for a polarized packet. The plan explicitly treats the GR identification as an assumption. [Weak-field Einstein equations, Carroll §6](https://preposterousuniverse.com/wp-content/uploads/grnotes-six.pdf)

**The numerical controls have specific scopes.** C1 checks a scalar rest-force benchmark. Increasing the continuum padding changes the decisive ratio by about 0.000036, and halving the force-sampling interval changes it by less than 10⁻¹². Neither tests the moving shift-force operator independently. The planned direct Fourier endpoint check was omitted. The raw LAT velocity-normalized results also use the wrong dispersion velocity, as the authors disclose. The summary corrects this using GC72. A separate reporting issue is that the scorer's instantaneous ratio uses only the lapse components, so it cannot measure the time-window effect on the full λ = 4 force. Saving the shift component at the same endpoint would permit that comparison.

## Next decisions

1. **Test the leading explanation for the failed gate.** Repeat the fine m = 1.2 rest control and moving pair at λ = 4 and 3.7 with κ reduced from κ₀/2 to κ₀/4. Freeze the comparison of each F₁/κ as well as both nominal ratios before running. If finite-field corrections dominate, the fractional discrepancies in the forces and the ratio residual should fall roughly in proportion to κ at sufficiently weak field. A second reduction would test that scaling if the first is ambiguous. A persistent residual points toward the force operator, initial data, quasi-static approximation or boundary treatment.
2. **Check the force itself by a second route.** Implement the planned independent endpoint sum, retaining scalar and shift contributions and all momentum-current components used by the evolution. For LAT, compare the predicted instantaneous force with the time derivative of the actual lattice momentum observable under the discrete Hamiltonian. This can distinguish an observable mismatch from finite-field effects. Archive sampled force histories so the fit window can be audited.
3. **Set the evidentiary threshold for a GR claim.** Derive or compute the conserved stress-energy and the weak-field metric for the same polarized source, then evaluate the probe momentum in the same coordinates and window. Quantify how much the scalar-plus-shift reduction changes R at λ = 4. Until then I would retain λ = 4 as the reference and describe GC73 as a successful qualitative continuum cross-check with a failed quantitative validation gate.

Reviewed revision 8986453. [Registered plan](../spec/EX-GC73_plan.md) · [Calculation](../src/exgc73.py) · [Scorer](../src/exgc73_summary.py) · [Numerical checks](../src/exgc73_checks.py) · [Results](../results/EX-GC73/EX-GC73_note.md) · [GC72 measured records](../results/EX-GC72/)
