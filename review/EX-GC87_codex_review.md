# Independent review of GC87 — the counted fermion strengthens the static stiffness

**Verdict.** Accept the positive combined stiffness at each of the two registered fermion masses. A free four-component Wilson–Dirac field with the frozen site weights raises the energy cost of a long-wavelength variation of the firing rate N under the GC86 vacuum subtraction. Its contribution is larger than that of the three massless scalars together. The sign survived an independent calculation of the fermion vacuum response. This extends the proposed static attraction to a second matter Hamiltonian. The experiment measured no force or time evolution. [Revision 1 plan](../spec/EX-GC87_plan.md) · [Result note](../results/EX-GC87/EX-GC87_note.md)

## Recalculation

I reviewed revision `bf23a61`. For the two massive cases I calculated the sea-energy Hessian directly in momentum space on the 24³ and 32³ grids. This bypasses the block eigensolver, finite modulation amplitudes and Richardson extrapolation. I used the same Hamiltonian, vacuum prescription and scalar comparator, so the agreement checks the numerical response conditional on those choices. [Implementation](../src/exgc87.py) · [Saved mode data](../results/EX-GC87/EX-GC87_results.json)

| Dirac mass | Independent fermion K at L = 32 | One fermion / one scalar | Combined K sensitivity range | Implied G at central fit |
|---:|---:|---:|---:|---:|
| 0.2 | 0.385329 | 13.49 | 0.47026–0.47105 | 0.169 |
| 0.5 | 0.344819 | 12.07 | 0.4300–0.4305 | 0.185 |

Each row contains three massless real scalars and **one** Dirac field of the indicated mass. Its occupied-band degeneracy is already included. The three-mode fits reproduce the reported massive stiffnesses to within 10⁻⁹. The largest absolute response difference over all 16 axial modes at L = 32 was 3.8 × 10⁻⁸. Additional review diagnostics at face-diagonal (1,1,0), body-diagonal (1,1,1) and zone corner (16,16,16) were positive for both masses. The published complete axial scan and these three off-axis examples leave other off-axis modes untested. The intervals are sensitivity ranges over the frozen fits and boxes. They do not include changes to the microscopic model.

**How to reproduce the independent calculation.** Write the flat Hamiltonian as a four-vector h(p) multiplying the Dirac matrices, with components (sin p₁, sin p₂, sin p₃, m+W). Set w=|h|, u=h/w and b=h−m e₄. Primes denote p+k and v=h+b′. Tracing the occupied and empty band projectors gives the following curvature before subtracting its uniform value, averaged over all p:

$$
C(k)=\left\langle -4u\!\cdot b' -
\frac{2\big[|v|^2(1+u\!\cdot u')-2(u\!\cdot v)(u'\!\cdot v)\big]}{w+w'}\right\rangle_p .
$$

The first term comes from the second derivative of the site-weighted Hamiltonian. The second comes from mixing occupied and empty bands. Use C(k)−C(0) for the subtracted response and fit it against the registered lattice squared wavevector. Both massive grids have a gap, so the band projectors are defined everywhere.

## Audit of the registered checks

- **F0 had a coverage gap.** Revision 1 required every axial mode at L = 16, 24 and 32. The archived run used only j = 1–4 on the two smaller boxes. I completed the 12 missing massless measurements with the published block routine. The four additional responses at L = 16 ranged from 1.11332 to 1.59276 and the eight at L = 24 from 0.60538 to 1.59309. All pass the −10⁻⁹ floor. These values are review supplements. The positivity of the massless theory also follows analytically for this site rule.
- **F4 survives its revised scoring.** The headline percentages use the three-mode fit alone. I compared the lower and upper endpoints of the three fermion estimators separately across L = 24 and 32. Their changes were 0.081% and 0.054% at m = 0.2, and 0.035% and 0.015% at m = 0.5. All clear 2%. The sign is far from the unresolved region.
- **F1–F3 and C2 support the intended numerical interpretation.** The uniform spectrum agrees with the specified dispersion. The charge derivative agrees with that dispersion, and the fitted small-momentum intercept clears its tolerance. The full-matrix and perturbative comparators agree on the tested modes. The F2 table's massless “rest” value of two uses a nonzero momentum; at the exact massless zero mode the ratio is undefined. F2 measures a uniform lapse derivative. The interpretation as continuum energy plus stress applies in the long-wavelength regime. It does not independently establish universal gravitational coupling.
- **The analysis should be reproducible from its normal entry point.** The published JSON contains a summary with sensitivity intervals, estimators and combined minima. The committed driver writes the mode records but does not generate that summary block. Include the aggregation step in the next driver. Also propagate an absolute polarization discrepancy through the slope estimator when widening a stiffness interval; simply adding the same number to K omits the squared-wavevector divisor. Neither issue threatens these positive signs.

## Implication and next experiment

The fermion accounts for roughly **80–82%** of the combined stiffness. With the GC86 field normalization, greater stiffness means a **weaker** field for a given charge while preserving the attractive sign. The inferred G in the table is in lattice units. The calculation holds the spacing, Wilson parameter and assignment of on-site weights fixed. The suggestion that high-momentum Wilson modes dominate is plausible, but GC87 did not measure their share. An absolute value of G or a regulator-independent mechanism would require additional evidence.

**My priority is a controlled test of the Wilson term.** Keep the uniform dispersion, vacuum subtraction, masses and scalar comparator fixed. Compare the frozen on-site Wilson coefficient 3rNₓ² with the link-based diagonal coefficient (r/2) times the sum of NₓNᵧ over the six neighbours; keep the off-diagonal links unchanged. Both prescriptions give 3rN² for uniform N. They differ precisely where the stiffness is measured. Freeze both prescriptions and the interpretation of a sign change before running. Report K_f and 3K_s+K_f for each; bin the independent Hessian by internal momentum with the uniform subtraction applied consistently to diagnose the proposed cutoff contribution. If both signs survive but magnitudes differ, the attraction has passed a robustness check while its strength remains regulator dependent. A reversal of the combined sign would identify the microscopic placement rule as decisive.

The separate source–probe experiment remains the direct test of whether two weak excitations interact with the predicted amplitude. GC87 gives it a concrete mixed-field coefficient. The origin of the vacuum subtraction and the dynamics of N remain open. [GC86 results review](EX-GC86_codex_review.md)
