# EX-GC159-P3 — What cancels between uniform shear and a ripple?

2026-12-20 · CVM · Exploratory post hoc archive analysis · ChatGPT / Codex · Zero new simulations

**The responses share a large component that depends on the point set.** The correlation survives independent trace probes and direct determinant controls. Taking their difference removes a local, wavelength-independent response algebraically. A microscopic reason for the physical observable to take that difference remains open.

![Paired GC147 response scatter](paired.svg)

## Data and fixed comparison

[Driver](../../../src/exgc159p3.py) · [Raw channels](paired_channels.csv) · [Statistics](paired_summary.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

Use $U$ for the uniform shear response and $R_n$ for the **sum** of the raw cosine and sine responses at wavenumber $2\pi n/L$. The phases together have unit squared amplitude. No fit enters $P_n=R_n-U$. Gain below is the sample SD of $R_n$ divided by the SD of $P_n$. The slope is covariance divided by the variance of U with an intercept, for diagnosis only. Average repeated probes before comparing point sets.

The 56 records cover 46 point sets. [GC147 Stage 0](../../EX-GC147/EX-GC147_stage0_note.md) supplies sides 4, 5 and 6. [Stage 1](../../EX-GC147/EX-GC147_stage1_note.md) supplies side 8. For fixed points the [GC149](../../EX-GC149/EX-GC149_note.md) ripple and [GC151](../../EX-GC151/EX-GC151_note.md) uniform records share point generation, phase seeds, sample IDs, point counts and mesh quality. The original relaxed GC151 records contain both channels but use the [older update](../paired_relaxation.md). [P2d](../P2d/README.md) contains corrected uniform data only. Pairing it with an old relaxed ripple would mix algorithms, even at identical seed. No result below establishes the corrected relaxed correlation.

| Group | Sets | Correlation U vs R₁ | Slope | Raw SD | Difference SD | Gain |
|---|---:|---:|---:|---:|---:|---:|
| GC147 L4 direct determinants | 9 | 0.9640 | 0.926 | 0.1355 | 0.0375 | 3.61× |
| GC147 L5 direct determinants | 7 | 0.9958 | 1.025 | 0.6533 | 0.0617 | 10.60× |
| GC147 L6 three probes | 6 | 0.9974 | 0.930 | 0.7673 | 0.0795 | 9.65× |
| GC147 L8 three probes | 8 | 0.9996 | 0.954 | 1.0086 | 0.0564 | 17.88× |
| GC149/151 L8 additional Poisson | 4 | 0.9990 | 1.017 | 1.5513 | 0.0739 | 20.99× |
| GC149/151 L8 fixed separation 0.85 | 6 | 0.9995 | 1.018 | 0.9539 | 0.0336 | 28.43× |
| GC151 L8 original relaxed | 6 | 0.9909 | 0.978 | 3.2455 | 0.4428 | 7.33× |

The last three groups use one probe per set. The exact and stochastic L4 and L5 entries in the CSV reuse the same point sets. Do not count them twice. All findings are descriptive. Earlier failed gates and scores remain unchanged.

## Is it just common measurement noise?

* At GC147 L8 omit each point set once. The first-mode gain remains 15.98–19.91×. Cyclically mismatch U by one to seven seeds and the residual SD rises to 1.365–1.965 versus 0.0564 paired. These shifts are controls, not independent experiments.
* Within each set use one probe index for U and another for R₁. Across the six ordered index pairs the correlations are 0.942–0.968. The mean cross-probe covariance is 1.048, compared with 1.101 for the same probe and 1.066 for three-probe means. The slope from cross-probe covariances is 0.9542. Independent unbiased trace errors cancel in expectation in this covariance estimator. Shared systematic errors may remain.
* The direct determinant controls remove trace-probe noise entirely. They retain finite-difference and discretization errors. The gain also survives in the fixed-spacing control whose mean U is +15.97. **A strong correlation alone cannot establish a zero uniform cost.**

## A second pattern after subtraction

The following step was added after inspecting the covariance. A pure quadratic response $R(k)=U+B k^2$ gives $P_2=4P_1$. Define $Q=P_2-4P_1$. Compute it within each point set so that shared uncertainty enters the standard error. Results are in the archive sign convention. Errors are SE across point sets.

| L8 group | Mean P₁ | Mean P₂ | Correlation P₁ vs P₂ | Slope P₂ on P₁ | Mean Q ± SE |
|---|---:|---:|---:|---:|---:|
| GC147 Poisson | +0.137 | +0.904 | 0.9929 | 3.68 | +0.356 ± 0.011 |
| Additional fixed Poisson | +0.184 | +1.035 | 0.9891 | 4.24 | +0.298 ± 0.025 |
| Fixed separation 0.85 | −0.343 | −0.655 | 0.9297 | 3.49 | +0.718 ± 0.020 |
| Original relaxed | −0.109 | +0.276 | 0.9937 | 3.17 | +0.711 ± 0.164 |

GC147's cross-probe slope is 3.82. Independent-probe correlations range from 0.722 to 0.960. **The variation across samples approximately tracks a factor of four, while the means depart from it.** Q is positive in every one of the 24 L8 sets, including fixed-spacing data where the ripple difference $R_2-R_1$ reverses sign. A common U in both residuals can itself induce correlation. A random U error alone would shift both equally. The cross-probe analysis and the nonunit slope help separate that possibility.

Q suppresses the quadratic response sought in the gravity programme. It must not be used as a cleaner estimate of that response. The two finite wavenumbers 0.785 and 1.571 exceed the lightest mass 0.3. Three measurements at 0, k and 2k can always fit a constant, quadratic and quartic polynomial. They cannot identify a quartic law, eliminate regulator effects or establish a long-wave sign.

## What the microscopic rule would need to explain

Suppose the three strains probe one twice differentiable response functional of a scalar shear field at fixed reference coordinates. Let H be its symmetric Hessian including contact terms from the metric path. In a discrete basis with $c_i=\cos(kz_i)$, $s_i=\sin(kz_i)$,

$$
R_1=c^THc+s^THs=\sum_{ij}H_{ij}\cos(k(z_i-z_j)),\qquad U=\sum_{ij}H_{ij}.
$$

Hence, with $d_{ij}=z_i-z_j$,

$$
P_1=-2\sum_{ij}H_{ij}\sin^2(kd_{ij}/2),\qquad
Q=2\sum_{ij}H_{ij}[1-\cos(kd_{ij})]^2 .
$$

An arbitrary site-diagonal cost disappears from both expressions, even if it changes dramatically between samples. A continuum kernel needs the corresponding distributional pairing, with derivatives of contact terms retained. The identities assume a common quadratic response. Geometry changes, finite strain and branch changes can spoil a literal finite matrix interpretation. The cancellation does not locate all observed noise on the diagonal. A short-range kernel can also give nearly equal responses.

One candidate is a rule depending only on **relative** shear, invariant under adding the same shear everywhere. Such a symmetry would imply $H\mathbf 1=0$ in that sector. A zero summed U alone is weaker. Ordinary coordinate relabelling does not supply this symmetry on a fixed-period torus. Imposing relative shear in the energy would build in the cancellation.

**Next discriminator.** Use a constant shear and a localized smooth perturbation f in the same polarization. Read the mixed response $\mathbf 1^THf$ by a centered four-sign difference of the original vacuum functional. Test translated f, period dependence and paired probes. Keep the response to two separated perturbations as a check that coupling survives. A persistent bulk mixed term would disfavor this shift symmetry. A vanishing result for a few profiles would need further checks. No uniform reference is subtracted from the tested Hessian. This would address the mechanism more directly than another correlation estimate.

Reproduce from the repository root with python src/exgc159p3.py. The analysis used the same program with the 56 GitHub records staged by path using its bundle option. The CSV and JSON are the generated outputs. No new vacuum run, fit to gravity, or closure.
