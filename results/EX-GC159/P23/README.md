# EX-GC159-P23 — Do clock and shift impose a constraint?

2026-12-20 · EXPLORATORY · ChatGPT / Codex · single local worker · PI closure open

**The shift couples strongly to spatial shape while its own squared coefficient is small.** The static clock behaves similarly. This supports an approximate constraint interpretation at the two sampled scales. The coordinate identity does not close numerically. Positive tensor stiffness is encouraging, but the physical spectrum is unresolved.

[P22](../P22/README.md) · [GC127](../../../spec/EX-GC127_plan.md) · [Code](clock.py) · [Measurements](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## What varies

Use coordinates z, x, y, Euclidean time. The unit-volume scalar perturbation has diagonal $(B,C,C,A)$ with $B=-A-2C$ and off-diagonal $h_{zt}=h_{tz}=D$. A changes the clock rate. D is the shift, which mixes a spatial displacement with a step in time. We impose no gravitational equation. The fourth axis is the same Euclidean transfer direction used earlier, without assuming the microscopic existence of physical time.

Use momentum $(k,0,0,\omega)$ of magnitude Q. A transverse infinitesimal coordinate displacement in the z-time plane produces $(B,A,D,C)$ proportional to $(2k\omega,-2k\omega,\omega^2-k^2,0)$. At zero frequency it is pure shift. At equal frequency and spatial momentum it stretches one axis and contracts the other. The continuum and centered-difference coordinate tests have identical directions for both choices. Neither changes linear curvature. By reflection or axis interchange these directions decouple from the remaining scalar block in the integrated quadratic form. Thus a nonzero cost is a direct test of the coordinate identity on those cuts.

## What a constraint would look like

This comparison is derived from the P22 ratio and axis rotation. It is a diagnostic, not a term in the determinant. In a rotation-invariant two-derivative limit with the P22 target ratio, rotate the clock axis to the direction perpendicular to the momentum. Its metric perturbation is

$$H_\perp=(\omega^2 B+k^2 A-2k\omega D)/Q^2.$$

Writing K for the tensor stiffness divided by $Q^2$, the scalar quadratic form in that limit is

$$2W=-K[Q^2 C^2+2C(\omega^2 B+k^2 A-2k\omega D)].$$

There is no $A^2$ or $D^2$ after imposing the volume condition. Varying A and D in vacuum would require $(k^2-\omega^2)C=0$ and $k\omega C=0$. Together these force $C=0$ for nonzero real Euclidean momentum. The other equation then fixes the remaining curvature combination. One scalar coordinate direction remains undetermined. This reasoning does not discard a negative eigenvalue by hand.

At equal $k=\omega$ the clock difference is the coordinate direction. The **shift** must then enforce the constraint. This is why a purely static clock test cannot settle the issue.

## How to read the measurements

Use the P22 signed fermion design and one Maxwell field with its P22 regulator. Include the GC126 centered spin term. The local uniform cost is subtracted for every polarization. Integrate the whole four-dimensional momentum zone with a common quadrature for both sectors. These are continuous external momenta, not finite P22 boxes. For each positive half-axis use Gauss–Legendre quadrature with $p=\pi u^2$ and reflected partners. Reflection and interchange of x and y reduce the grid. At equal transfers interchange of z and time gives an additional reduction. The shift is included in both the Whitney metric and the spin connection.

The code uses the first variation of the Hodge matrix to differentiate the symmetric square root. For the fermion operator $S=R d R^{-1}$, the quadratic product term comes from differentiating $SR=Rd$. It includes the reverse first derivative of S times the forward first derivative of R on the right. Purely local second metric variations cancel against the uniform cost. The spin connection has no mean second-order term for a single cosine. For the photon, P22's gauge-fixed vector and scalar determinants now use the full metric vertex including off-diagonal terms.

Static columns in the raw data are P22's T, S and the shift. The mixed columns are E (diagonal $1,-1,-1,1$), shift D, E+D, the coordinate stretch and the tensor $h_{xx}=-h_{yy}=1$. Each entry contains the fermion and photon contributions separately. Divide each cost by $Q^2$. Reconstruct the mixed cross coefficient as half the E+D cost minus half each separate cost. K is the measured tensor cost divided by $Q^2$. Static K uses P22's equal-norm normalization $4t/3$.

The comparison predicts a mixed E,D matrix in units of K of

$$\begin{pmatrix}1&-1\\-1&0\end{pmatrix}.$$

The negative determinant is compatible with a multiplier. The direct tests are the shift square and the coordinate cost, each ideally zero, together with a nonzero cross coefficient. The static clock square is $(4t/9+s)/K$ in the same normalized units. The exchange symmetry used here holds for equal Euclidean components. It does not prove a symmetry under arbitrary boosts.

## Results

Fermions plus one regulated photon. Ratios are signed fractions of the corresponding K. A pure coordinate change should have zero cost. The clock and shift squares should vanish in the two-derivative comparison. The cross term should be −1.

| Half-axis nodes | Q | Static coordinate | Mixed coordinate | Static clock square | Mixed shift square | Mixed cross |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 0.10 | 0.0203 | 0.0224 | −0.0201 | −0.0237 | −0.9490 |
| 16 | 0.10 | 0.0281 | 0.0369 | −0.0125 | −0.0217 | −0.9468 |
| 12 | 0.04 | 0.0269 | 0.0135 | 0.0038 | 0.0163 | −0.9198 |
| 16 | 0.04 | 0.0266 | 0.0316 | 0.0222 | 0.0171 | −0.9163 |

The finest mixed block at Q=0.04 in units of K is approximately

$$\begin{pmatrix}1.022&-0.916\\-0.916&0.017\end{pmatrix},\quad \det=-0.822.$$

The cross term is stable under refinement and dominates the shift square. The mixed coordinate residual changes from 1.35% to 3.16% there, so its exact size remains uncertain. The static residual is closer between grids. Neither grid shows exact coordinate cancellation. The sign of the small diagonal terms changes with wavelength. A second independent scalar disturbance cannot be excluded. The physical mode count must not be inferred by declaring these entries zero.

For the finer Q=0.04 mixed calculation the fermion contribution to K is +0.00061939 and the photon contribution is −0.00025590. The corresponding coordinate costs divided by their own signed K are 1.885% and 0.071%. The fermions account for most of the combined residual. The photon reduces the denominator. [GC129](../../EX-GC129/EX-GC129_results.json) previously reported a small nonzero static gauge ratio with a different polarization, sampling and amplitude. No old result was rescored.

## Energy and next decision

At 16 nodes, static and mixed tensor coefficients are 0.00032674 and 0.00032630 at Q=0.10 and 0.00036360 and 0.00036349 at Q=0.04. The difference is under 0.14% of the static value at both momenta. These use one transverse polarization. Axis permutation makes purely temporal and purely spatial costs equivalent on the symmetric infinite lattice. This alone cannot identify a preferred clock. Comparing equal mixtures adds an independent check of angular dependence.

If the leading tensor kernel is local and continues as $K(k^2+\omega_E^2)\to K(k^2-\omega^2)$ with positive K, the resulting free wave has positive kinetic and gradient energy. The sampled coefficients have the required sign. We have not established that continuation for the signed regulator theory, checked other poles or shown positivity of the full Hamiltonian. There is no basis yet to invert the entire saddle as a real probability distribution or to count a negative-energy particle.

**Next test.** Derive the discrete coordinate identity directly by varying the cell geometry, fermion transport and measure under a common displacement. Check it on a generic unequal k and frequency, where symmetry no longer forces coordinate mixing to vanish. Determine whether the residual is a missing variation or an actual lattice symmetry violation before eliminating clock or shift. Repeat at higher quadrature order to separate the small residuals from integration error.

## Verification and reproduction

The dense GC129 shift check exposed a multiplication-order error in the first implementation of the quadratic fermion contact term. That sweep was discarded. After correction the dense-minus-linear difference at period 8 fell from 2.85e−7 to 6.61e−8 upon halving the amplitude from 0.01 to 0.005. At the P22 period-16 reference grids, static fermion T and S agreed within 1.7e−8 absolute and Maxwell within 2e−16. These checks validate the static implementation. They do not provide an independent dense mixed-frequency solution.

Run **python results/EX-GC159/P23/clock.py** with **src** on PYTHONPATH. The archived JSON groups printed checks, integrals and ratios. Checks and summaries were run separately from the final sweep and assembled into the script. CPU timings are per process. The final sweep used 132.30 process seconds, plus checks, pilot and a discarded 209.61 second sweep, within 0.40 local core-hours. No cloud jobs.
