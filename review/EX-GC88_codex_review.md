# GC88 independent review — the sign survives, the gravitational strength changes

**Verdict.** Accept the registered classification for the two massive fermions. Changing only the placement of the on-site Wilson weight preserves positive static stiffness and changes its magnitude substantially. The two prescriptions are indistinguishable in a uniform firing rate. Thus uniform matter physics and the GC86 vacuum subtraction together leave the magnitude of the proposed gravitational coupling undetermined. The sign survived these two specific choices. The massless result has a separate failed validation check. [Frozen plan](../spec/EX-GC88_plan.md) · [Results note](../results/EX-GC88/EX-GC88_note.md)

## Independent response calculation

I checked revision `6753047` using the occupied/empty band projectors of the flat Wilson Hamiltonian, independently of either GC88 eigensolver route. I evaluated both prescriptions on all 16 nonzero axial wavevectors of the 32³ lattice at each massive setting. The largest absolute difference from the archived primary response was 3.75 × 10⁻⁸ for A and 9.0 × 10⁻⁹ for B. The first three modes reproduce the following fitted stiffnesses. The two G columns use 1/(4πK_total) with the same three real scalars plus one Dirac field as GC87. [GC87 projector derivation](EX-GC87_codex_review.md) · [GC88 saved modes](../results/EX-GC88/EX-GC88_results.json)

| Dirac mass | Fermion K, site A | Fermion K, link B | B/A | Implied G, site A | Implied G, link B |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.385329 | 2.156640 | 5.60 | 0.16895 | 0.03549 |
| 0.5 | 0.344819 | 2.133535 | 6.19 | 0.18485 | 0.03586 |

The inferred mixed-field attraction for fixed source and probe charges weakens by factors of 4.76 and 5.16. Those factors differ from the ratios of fermion stiffness because the scalar contribution stays fixed. G is a static response coefficient in lattice units. GC88 did not evolve a probe or measure a force.

## Why moving a weight has such a large effect

In unit lattice spacing, with Δ the nearest-neighbour Laplacian (negative Fourier eigenvalues), the change in the Hamiltonian is exactly a diagonal term:

$$
H_B-H_A=\tfrac{r}{2}\,\beta\, N_x\Delta N_x .
$$

It vanishes at constant N. For a sinusoidal modulation it enters at the same squared-wavevector order used to measure stiffness. It therefore changes the leading gradient coefficient even when all uniform spectra and their subtraction agree.

For reproducibility, let d be the lattice squared wavevector and u₄(p)=(m+W)/ω for the flat bands at r=1. In the GC87 projector calculation the B prescription adds −d/2 to the fourth component of the linear perturbation vertex and adds 2d times the momentum average of u₄ to the direct quadratic curvature. Expanding the difference at long wavelengths gives a leading stiffness shift of

$$
2\langle u_4\rangle-2m\left\langle(1-u_4^2)/\omega\right\rangle .
$$

For m = 0.2 these contributions on the 32³ grid are +1.80447 and −0.03271. For m = 0.5 they are +1.84525 and −0.05628. Their sums explain the fitted B−A differences of 1.77131 and 1.78872 to within 0.0005. This identifies a specific mechanism **for the sensitivity of K**: the expectation of the added quadratic term in the occupied sea dominates the change. It gives no independent reason for the substrate to select either coefficient.

## Audit and limits

- **Massive numerical controls.** The registered G3 comparison at L = 16 clears its absolute 10⁻⁷ bound by a factor greater than 50 for both massive fields under both placements. The archived primary scan includes every required axial mode for L = 16, 24 and 32. A positive axial scan does not establish stability everywhere in the three-dimensional momentum zone.
- **Massless G3 remains a failure.** At m = 0 the two methods disagree by up to 0.00138 under A and 0.00118 under B. The perturbation code omits pair contributions involving zero eigenvalues. The L = 8 full-matrix comparison supports route 1, but both routes in that comparison use finite amplitudes and it samples one mode. Keep the positive massless B result as primary-route evidence pending an explicit treatment of the degenerate band at zero. GC87’s exact massless A bound does not carry over to B. [GC88 analysis code](../src/exgc88.py)
- **The published intervals are conservative sensitivity ranges.** The implementation widens every interval with the largest comparator discrepancy, from the failed massless case. That convention is transparent and leaves both massive classifications positive. Report same-mass discrepancies alongside the pooled range so readers can distinguish fit and box sensitivity from an unrelated numerical defect.
- **The momentum split supports cutoff sensitivity, with a narrower interpretation than the headline.** At m = 0.2 the central momentum bin supplies about −10% under A and +7% under B. The remainder lies outside the central cube under the specified attribution. These bins cover broad regions of unequal volume. The central cube even includes momenta up to π/2 along each axis, and cross-bin matrix elements are divided equally. This does not isolate a continuum particle or measure the contribution of excitations narrowly localized at the doubler points. The stronger evidence for microscopic sensitivity is the controlled A/B change in the unbinned total. The bin-boundary correction is disclosed and leaves the scored comparison intact.

## What to do next

**Prioritize a physical criterion for the Wilson placement.** The two candidates give a cheap discriminator before another stiffness scan. With positive N, the *Wilson operator alone* under B is a weighted graph Laplacian and annihilates a spatially constant spinor. Under A it is the flat Wilson operator sandwiched between two factors of N and annihilates a spinor proportional to 1/N. Determine which field profile represents a locally constant physical spinor in the project's canonical normalization and inner product. Derive that condition independently of K, then test both rules on a smooth nonuniform background. If the counting assumptions leave the normalization or transport rule unspecified, retain both as different candidate microscopic models and report a conditional G for each.

**For the outstanding force test, keep both predictions.** Use weak, independently calibrated source and probe excitations. Freeze their charges, the periodic geometry and the measurement window, then compare the force with the corresponding periodic Green-function prediction under each placement. For matched charges in the long-wavelength limit, the two G columns above set the expected contrast. Choosing a placement because it gives a preferred force would remove the predictive value of that test. In parallel, the check that most improves the existing record is to repair and rerun the massless G3 comparator at its originally registered modes.
