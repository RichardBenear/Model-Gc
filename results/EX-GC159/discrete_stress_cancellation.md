# EX-GC159-M — Does the discrete knot stress cancel?

EXPLORATORY. ChatGPT / Codex, analytical check and arithmetic on archived records, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-L](counted_gap_response.md)

## Finding

The counted knot stencil preserves the relation between the clock response and the integrated stress trace exactly at rest. The stress trace itself remains finite on the tested grids. Refinement reduces the excess for relaxed single knots and a bound double knot. The binding-energy difference is a more sensitive test. Its calculated clock response is 36.95% high at spacing 0.20 and 16.48% high at 0.15. Two spacings leave the continuum limit open.

## Which derivative the archived data support

Use the [GC75 weights](../../src/exgc75.py), [density stencil](../../src/exgc75_stencil.cpp) and the static massless Skyrme reference matter at zero shift. A spatially uniform lapse N changes both clock rate and proper spatial scales along the prescribed family with links proportional to 1/N. Write E₂ and E₄ for the flat quadratic and quartic gradient energies of a fixed field array. For any lattice spacing h,

$$
H_h(N)=E_2+N^2 E_4,\qquad
E=E_2+E_4,\qquad Q=\left.\partial_N H_h\right|_1=2E_4.
$$

The fractional response and integrated static stress trace satisfy

$$
q=Q/E,\qquad S=Q-E=E_4-E_2,\qquad q-1=S/E.
$$

The trace follows independently by spatial scaling. For a common proper link multiplier b at fixed clock, the cell volume contributes three powers, and each gradient contributes one inverse power. Thus the static energy is $bE_2+b^{-1}E_4$ and its negative logarithmic derivative at unity is S. The orientation average in the stencil preserves both powers. This identity measures a trace. Separate directional stresses need their own checks, especially for a nonspherical pair.

An additional way to see the finite-grid issue is to hold the array and number of cells fixed. Then $E_2\propto h$ and $E_4\propto h^{-1}$, so $S=-h\,\partial_h E$ along this particular dilation. Relaxing the field at a specified h makes the energy stationary against admissible **field** variations. It leaves the spacing and physical wall location outside that minimization. A continuous coordinate dilation of the profile is generally unavailable as an exact lattice symmetry. Differencing archived runs with different cell counts would measure a different derivative.

## Single-body check

From the [12 GC96 single-body records](../EX-GC96/records), use the files named single_h{h}_{r,c,d}.json. For each, form 2E₄/E from the archived E4 and E, and compare 2E₄ with the archived Q_a. They agree in all 12 at stored precision. The stencil shares these energy terms, so this tests bookkeeping. The [GC96 finite-difference check](../EX-GC96/EX-GC96_note.md) additionally varied the lapse at selected sites and found a maximum relative discrepancy of 4.1 × 10⁻¹¹.

| h | Relaxed q | Squeezed q | Stretched q | Relaxed S/E |
|---|---:|---:|---:|---:|
| 0.20 | 1.06341 | 1.16286 | 0.95259 | +6.34% |
| 0.15 | 1.03523 | 1.13740 | 0.92103 | +3.52% |
| 0.12 | 1.02408 | 1.12732 | 0.90850 | +2.41% |
| 0.10 | 1.01835 | 1.12212 | 0.90228 | +1.83% |

The squeezed and stretched states have matched energies and are prepared away from equilibrium. Their instantaneous responses remain about 22 percentage points apart on the finest grid. They test sensitivity to stress. The relaxed control is a padded configuration with finite walls. The archived [GC83](../EX-GC83/EX-GC83_note.md) check found a small initial dilation drift in the padded box.

## Bound pair and the binding difference

Use the **flat static** gradient components of the degree-one single and degree-two bound solution on matched boxes. The underlying model shares the quadratic and quartic gradient discretization. The original GC26E force experiment employed a different scalar coupling. Here we apply the GC75 counted derivative to the stored flat energies. This is a new analytical inference about these arrays. The two separated bodies in GC95/96/123 are force tests and serve a different purpose.

- h = 0.20 — [single](../EX-GC26E1/static_B1.json) and [bound pair](../EX-GC26E1/static_B2.json).
- h = 0.15 — [single](../EX-GC26E2/static_B1.json) and [bound pair](../EX-GC26E2/static_B2.json).

For the positive energy needed to unbind the pair, define

$$
B=2E_{\rm single}-E_{\rm pair},\quad
Q_B=2Q_{\rm single}-Q_{\rm pair},\quad
Q_B-B=2S_{\rm single}-S_{\rm pair}.
$$

| h | Single q | Bound pair q | B | Calculated Q_B | Q_B/B |
|---|---:|---:|---:|---:|---:|
| 0.20 | 1.06403 | 1.05158 | 0.0941723 | 0.128964 | 1.36945 |
| 0.15 | 1.03521 | 1.02963 | 0.100577 | 0.117155 | 1.16482 |

The two whole-body fractional responses differ by only 0.00559 at h = 0.15, yet the binding difference is about 4% of twice the single-body energy. Subtraction magnifies the unequal residual stresses. The absolute excess Q_B − B drops from 0.0347921 to 0.0165776. The static files have finite optimizer residuals and wall tails. They give the partial lapse derivative at frozen profiles. For exactly stationary unconstrained profiles the first derivative along a relaxed branch would coincide by stationarity. Neither re-relaxation under a changed lapse nor the full matter-plus-induced-field stress was measured here.

## Boundary and time check

The [GC83 discrete summation](../../src/exgc83.py) uses the momentum moment D, the boundary traction moment B_face, the face-to-site correction K, and the momentum-balance residual moment F. Its finite-region identity is

$$
S=\dot D+B_{\rm face}-K-F .
$$

The residual uses the same momentum derivative and stress divergence. Closure alone cannot prove that F vanishes. A bounded D suppresses its averaged time derivative over long windows. Surface transfer and the mean residual require independent bounds. In [GC84](../EX-GC84/EX-GC84_note.md) the relaxed core at h = 0.20 and radius 6 retained about 0.0616 E, with 0.0576 E from −F and 0.0039 E from the effective surface term, to rounding. The squeezed and stretched excesses relative to the relaxed control averaged +3.8% and −3.1% of their initial contrasts over time 8–16. This measures approach to a nonzero control with energy export and oscillations.

## Disposition

Exact at rest in this prescription — the clock derivative includes the integrated trace with unit weight. Approximate on the archived grids — stress cancellation for relaxed configurations. Open — disappearance of the residual in the joint fine-grid and large-box limit, the binding response at finer spacing, and the response of the full induced theory. The primitive clock count by itself gives no proof of universal sourcing.

The discriminating follow-up would use matched degree-one and degree-two relaxations at additional spacings and larger boxes, direct lapse differences for both energies, and a componentwise stress and surface ledger. Keep the binding difference as a separate observable. This analysis used the existing records only and leaves all earlier verdicts intact.
