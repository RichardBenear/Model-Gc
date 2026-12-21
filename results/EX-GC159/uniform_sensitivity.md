# EX-GC159-P2c — Separating shear, probe noise and finite-box shape

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · [Log](../../archive/explore_LOG_to_2026-12-21.md) · [Pilot](numerical_geodesic_pilot.md)

**Decision.** The corrected relaxation makes the response more negative on the first GC151 relaxed point set. Shear refinement is stable. Single-probe stability failed, so the other five point sets were held out. A separate nine-probe diagnostic resolved the shift on this sample. Whether the corrected ensemble retains a bulk shape cost remains open.

## Fixed points and variable shear

Repeat the L8 s0 construction from the [original record](../EX-GC151/records/L8_R_s000.json). Start both algorithms with identical initial points and pair their trace probes. Hold the coordinate periods fixed. The physical period vectors therefore change under shear. Report total second derivatives of log absolute determinant with GC151 signed weights, in the same normalization throughout.

| Magnitude of ± shear | Original | Corrected | Corrected minus original |
|---|---:|---:|---:|
| [0.0005](sensitivity_half.json) | −0.796985 | −2.235503 | −1.438518 |
| [0.001](sensitivity_base.json) | −0.785577 | −2.235266 | −1.449689 |
| [0.002](sensitivity_double.json) | −0.766968 | −2.233862 | −1.466893 |

The middle row reproduced P2b exactly. Relative deviations of the shift were 0.77% and 1.19%. All solver calls completed and no incomplete stars were reported. This tests the step on one probe and one point set.

## Why the expansion gate failed

At 0.001 the original and two fresh matched phase sets gave shifts −1.449689, −1.633619 and −0.661794. The last differs from baseline by 54.35%, above the prospective 50% limit. The individual-probe rule failed even though the signs agree. The passed field of each driver record indicates execution checks. The [summary](probe_summary.json) contains the cross-run decision. No original verdict was rescored.

The [diagnostic extension](../../src/exgc159p2c_diagnostic.py) then used nine new phase sets, indices 3–11, at fixed geometry and shear. Each phase set estimates a matrix trace with paired random vectors for both algorithms, all masses and both signs. The three worker groups use unique phase seeds. They share the same 4,136 initial points. [Group 1](sensitivity_probe1.json) · [Group 2](sensitivity_probe2.json) · [Group 3](sensitivity_probe3.json)

| Nine fresh probes only | Mean | SD | Approximate 95% interval for mean |
|---|---:|---:|---:|
| Original | −0.599 | 0.903 | [−1.293, +0.095] |
| Corrected | −2.681 | 0.750 | [−3.257, −2.104] |
| Paired shift | −2.082 | 0.371 | [−2.366, −1.797] |

Student t intervals with 8 degrees of freedom describe trace-probe uncertainty conditional on this point set, assuming independent draws and approximate normality. They exclude realization variability and systematic error. Pairing helps because original and corrected estimates covary (+0.620). The initial three-probe mean was −1.248. All 12 shifts were negative, with pooled descriptive mean −1.873 and SD 0.539. The fresh nine and initial three differ enough to warrant caution about precision.

### Where the noise enters

For matrix K, the response is the sum of the direct second derivative term and the term quadratic in its first derivative,

$$
\mathrm{Re\,Tr}(K^{-1}K'')-\mathrm{Re\,Tr}(K^{-1}K'K^{-1}K').
$$

In the nine fresh paired differences the first contribution was +7.457 (SD 0.404) and the second −9.538 (SD 0.105), covariance −0.0184. Their sum is −2.082. Most of the probe fluctuation originates in the first contribution. This explains sensitivity of the small residual. It does not identify a microscopic cause of the mean. Matched phase averages are preferable for a new ensemble test.

## A separate continuum reference

A uniform volume-preserving strain leaves the local Euclidean geometry flat but changes the lengths of paths that wrap around the periodic box. Even a continuum field can distinguish those periods. Using [GC137's antiperiodic image sum](../../src/exgc137.py) avoids a fixed coordinate-momentum cutoff for this constant metric. This is an independent reference for the finite-period contribution. No term is removed from any measured response.

For integer winding vector $w\ne0$, set $a=L^2 w^Tg w/4$ and $\chi=(-1)^{\sum w_i}$. At zero shear, $a'=L^2 w_0 w_1/2$ and $a''=L^2(w_0^2+w_1^2)/4$. Define $I_j=2(m^2/a)^{j/2}K_j(2m\sqrt{a})$, with modified Bessel function $K_j$. Since $\partial_a I_j=-I_{j+1}$, the finite-period shear Hessian is

$$
-\frac{L^4}{8\pi^2}\sum_{w\ne0}\chi\left[I_4(a')^2-I_3 a''\right].
$$

Sum over masses (0.3, 0.6, 0.9, 1.2) with weights (1, −2, 9/7, −2/7). The [calculation](../../src/exgc159p2c_torus.py) groups by squared winding length within a symmetric cube.

| Box side L at fixed masses | Continuum total |
|---|---:|
| 4 | −0.08158 |
| 6 | −0.28119 |
| 8 | −0.44410 |
| 12 | −0.42675 |
| 16 | −0.24670 |
| 24 | −0.05009 |
| 32 | −0.00795 |

[Reference records](torus_response.json). Winding cutoffs 20 and 32 agree within 1e−14 at the tabulated sizes. Direct GC137 second differences at L8 with cutoff 10 and shear 0.001 give −0.44409959 versus analytic −0.44409988. This is a total response. The finite-period term decays at large L for positive masses. An extensive bulk cost would instead grow as $L^4$. The continuum value is not an exact target for a discrete relaxed realization. The excess on s0 cannot by itself distinguish sample noise, lattice effects and a residual bulk term.

## Next decision and reproducibility

Keep the covariant update because it passed coordinate tests. Avoid interpreting one random probe on each of five more boxes as a clean test. A separately budgeted design should pair several probes per realization, estimate within- and between-realization variance separately, and compare response per volume across sizes. A larger box with only one probe cannot perform that separation. No ripple response, physical ball entropy or equilibrium was tested here.

Run [sensitivity driver](../../src/exgc159p2c.py) with half, base and double separately. Run the diagnostic driver with probe1, probe2 and probe3 separately in the same output directory. Run [summary](../../src/exgc159p2c_summary.py) there and the continuum calculation separately. All sampling runs used one thread per process, up to three concurrent. Recorded driver CPU totals about 1.465 core-hours including the continuum calculation, within 2 core-hours. The small summary operation is additional. Original GC151 code and scores remain unchanged.
