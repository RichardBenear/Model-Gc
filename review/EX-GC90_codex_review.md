# Independent review of GC90 — positive static stiffness for the full cell field

**Verdict.** Accept the revised primary result at both massive settings. The vacuum of the eight-component Dirac–Kähler (DK) field itself has positive long-wave stiffness under the specified subtraction. Adding the three massless scalars preserves that sign. The change from the Wilson fermion in GC89 matters: GC90 is evidence for a particular cell-based matter construction. It leaves the regulator ambiguity of the earlier Wilson field open. [Revised plan](../spec/EX-GC90_plan.md) · [Results note](../results/EX-GC90/EX-GC90_note.md)

## What I verified

I reviewed revision `7e04749`, refitted the saved per-mode vacuum responses independently of the summary, examined the operator and scoring code, and derived a separate flat-spectrum test of the geometric-versus-arithmetic response. I used the archived eigenvalue measurements for the absolute stiffness. The analytic test below needs no modulated-background diagonalization. [Mode data](../results/EX-GC90/EX-GC90_results.json) · [Implementation](../src/exgc90.py)

| Dirac mass | DK stiffness alone | Three scalars + full DK | Conditional G in lattice units | Minimum full axial response |
|---:|---:|---:|---:|---:|
| 0.2 | 4.85851 | 4.94418 | 0.01610 | 0.19006 |
| 0.5 | 4.85142 | 4.93709 | 0.01612 | 0.18980 |

These are the geometric cell rule and symmetric square-root lapse ordering, using the three-mode fit on the 32³ grid. All sixteen nonzero axial modes of the full mixture are positive. The DK field contributes about 98.3% of the long-wave total. Thus the scalar baseline could not be masking a negative fermion response. The half-normalized comparison also passes and is useful for comparison with GC87; the full mixture is the identified physical endpoint. The reported intervals quantify fit and box sensitivity within each prescription.

## Why the cell average changes the answer so much

For an axial modulation N = 1 + εc, a cell that spans the x direction sees two distinct vertex rates. To second order its arithmetic rate exceeds its geometric rate by ε²(cₓ₊₁−cₓ)²/8. All other cells have the same rate under both prescriptions. Hence the linear Hamiltonian perturbation and the occupied-to-empty band mixing are identical. The entire difference in the vacuum Hessian comes from the flat sea's first-order response to the *second-order* change in those cell rates. The vertex vacuum subtraction is also identical.

For an explicit check, scale the uniform rates of all x-spanning cell types by the same infinitesimal increment. In the flat sea the negative-band projector is (1−H/ω)/2. Tracing it against the Hamiltonian derivative gives the per-unit-cell response −4 times the zone average below. Combining this derivative with the mean squared axial rate difference gives, for the specified geometric sandwich and either positive mass,

$$
\frac{\Pi_{\rm geom}(q)-\Pi_{\rm arith}(q)}{4\sin^2(q/2)}
=\left\langle\frac{\lambda(p)+m^2/2}{\sqrt{\lambda(p)+m^2}}\right\rangle_p,
\qquad \lambda(p)=4\sum_i\sin^2(p_i/2).
$$

On the 32³ lattice the right side is **2.387639** at m=0.2 and **2.388644** at m=0.5. I compared these flat-spectrum predictions with the saved differences for modes 1–4 on both the 24³ and 32³ boxes. The largest absolute discrepancy after division by squared wavevector was 2.4 × 10⁻⁹. This explains the near-halving of the DK stiffness without fitting a coefficient. At m=0.2 the implied full-mixture G changes from 0.01610 to 0.0311. The size sensitivity is a leading gradient effect of the chosen cell averaging. Simply enlarging the box cannot remove it.

## What the controls establish

- **GC89's cutoff objection is addressed for the new field.** E2 checks the flat incidence operator's square against the lattice Laplacian. E3 and R7 find the expected harmonic 0-form and all eight massless null modes on the nonuniform periodic test box. E4 gives nearly second-order convergence for the raising and lowering parts separately. These are structural checks. The positive static energy cost is the separate result of the vacuum calculation.
- **The numerical comparisons support the registered sign.** Independent block and full cell-list builds agree on a small axial case; a full 3D diagonal perturbation is checked on the small box. The massive geometric and alternative lapse-ordering calculations also clear the independent exact-vertex comparator. The full-mixture stiffness at m=0.2 changes from 4.94487 at L=24 to 4.94418 at L=32. A different fit window has little effect. The sign is well separated from the numerical uncertainties tested here.
- **Keep the geometry claims specific.** The arithmetic cell average and alternate lapse ordering were each varied separately. Only the primary massive rule received the full axial scan. The alternate rules have four positive measured axial modes each, and the small-box diagonal check uses the primary rule. These data do not establish stability throughout the momentum zone or long-wave isotropy. The weak mass dependence alone also cannot locate the momentum contributions to the absolute primary stiffness. The analytic check above identifies the cause of the *difference* between prescriptions.
- **The gravitational interpretation is conditional.** Local normal ordering at vertices, how rates are assigned to extended cells, and lapse ordering are physical inputs. The measured stiffness predicts a static coupling once a source charge is specified. GC90 used an empty sea and imposed rate profiles; it measured neither the lapse charge of a localized DK excitation nor a force between two excitations. It supplies no propagation law for N.

## Next experiment

**Prioritize a parameter-free weak source–probe prediction within one frozen prescription.** Use the geometric primary rule, and select one mass, packet preparation, periodic box, separations and observable before inspecting the interaction. Measure the excitation's charge distribution from the change of its energy under small *local* rate variations. Obtain the probe charge independently. Use the measured vacuum response, or the periodic Poisson limit over a justified distance range, to predict the sign and absolute interaction energy. Compare that prediction with the change in the independently evaluated matter-plus-vacuum energy when the probe is translated by one site. Subtract isolated-source and isolated-probe energies, keep the mean rate fixed, and check that the result approaches the prediction as source strength decreases. A Gaussian source inserted by hand followed by inversion of the same kernel would test the solver again.

An arithmetic-rule comparison can make this a sharper discriminator: at matched charges the long-wave force is predicted to be about 1.93 times the geometric-rule force at m=0.2. Calibrate the charges under each rule before making that comparison. If the intended endpoint is a force between Skyrme knots, a separate step must establish how a knot sources and responds to this same DK-induced field.
