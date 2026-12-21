# EX-GC163D | Moving from L4 to L6 reverses the excess shear response

21 December 2026 · Codex · Exploratory · [Frozen plan](PLAN.md) ([b1eed66](https://github.com/RichardBenear/Model-Gc/commit/b1eed665f32aeb286299e015b54f2437ebbd5e5f)) · [Measurements](measurements.json) · [Summary](summary.json) · [GC163C addendum](../EX-GC163C/ADDENDUM.md)

**The geometric effect repeats. The two roughly equal decreases in the L4 vacuum response do not.** Frozen, pre-relaxed points retain a signed shape response at both sizes. At L6 preparing them raises the signed vacuum response. Allowing readjustment lowers it. The continuum-subtracted density changes sign and shrinks in magnitude in all three preparations. Two volumes leave the large-volume limit undetermined.

## Primary comparison

U is the paired total second derivative of log absolute determinant under volume-preserving uniform 01 shear. The continuum reference has the same four-torus, antiperiodic spin structure, masses and weights. The excess density is (U − U_cont)/L⁴. For legibility the last three columns multiply densities by **one million**. Differences are L6 minus L4 with individual 95% Welch intervals for independent groups of six draws. Repeated seed indices across sizes do not denote matched samples.

| Preparation | U at L4 | U at L6 | L4 density × 10⁶ | L6 density × 10⁶ | Change × 10⁶ [95%] |
|---|---:|---:|---:|---:|---:|
| A · fixed Poisson | +0.20806 | −0.65773 | +1131.4 | −290.5 | −1422 [−1499, −1345] |
| B · relaxed once then frozen | +0.19712 | −0.59569 | +1088.7 | −242.7 | −1331 [−1393, −1270] |
| C · re-relaxed at each shear | +0.18649 | −0.63307 | +1047.2 | −271.5 | −1319 [−1390, −1247] |
| Continuum | −0.08158 | −0.28119 | 0 | 0 | — |

The signed density ratios are −0.257, −0.223 and −0.259. Absolute mean densities fell 74.3%, 77.7% and 74.1%. The intervals above test the signed change. The individual density intervals in the summary are also well separated in magnitude. Total excess magnitudes actually grew, for example from 0.290 to 0.377 in A, while volume increased by a factor of 5.0625. The large change shared across preparations cautions against assigning it to point mobility. A simple fixed excess density cannot describe both boxes. An offset plus a size-dependent term is still possible.

## Matched preparation effects

| Contrast | L4 total | L6 total [97.5% paired interval] | L4 per volume × 10⁶ | L6 per volume × 10⁶ [97.5%] |
|---|---:|---:|---:|---:|
| B−A, preparation | −0.01094 | +0.06204 [+0.05080, +0.07327] | −42.75 | +47.87 [+39.20, +56.54] |
| C−B, readjustment | −0.01063 | −0.03737 [−0.04238, −0.03237] | −41.50 | −28.84 [−32.70, −24.97] |

Both L6 contrasts have the indicated sign in all six draws. For C−B the **signed** response falls at both sizes. Its absolute magnitude increases at L6 because both L6 totals are negative. Describing the effect as universal softening is unwarranted. Relative to A, C shifts by −0.02157 at L4 and +0.02466 at L6. The continuum reference cancels in same-size contrasts. Student intervals use independent draws as units and assume approximately normal differences. The samples are small.

| L6 draw | Events | A | B | C |
|---|---:|---:|---:|---:|
| 0 | 1312 | −0.65281 | −0.59308 | −0.63217 |
| 1 | 1240 | −0.65377 | −0.60235 | −0.63675 |
| 2 | 1253 | −0.67048 | −0.60072 | −0.64472 |
| 3 | 1356 | −0.63060 | −0.57745 | −0.61118 |
| 4 | 1237 | −0.66923 | −0.60354 | −0.64158 |
| 5 | 1264 | −0.66949 | −0.59703 | −0.63201 |

## Geometric control

| Preparation | L4 signed 01 | L6 signed 01 [95%] | L4 RMS | L6 RMS |
|---|---:|---:|---:|---:|
| A | −0.00010 | +0.00044 [−0.00063, +0.00150] | 0.16880 | 0.16865 |
| B | +0.03674 | +0.03752 [+0.03520, +0.03983] | 0.14356 | 0.14577 |
| C | −0.00073 | +0.00163 [−0.00153, +0.00478] | 0.21266 | 0.21119 |

The signed 01 component measures alignment under applied shear. RMS measures typical local deformation across all tensor components. Only B has a clear positive signed mean at both sizes. That similarity coexists with a reversal of B−A in the vacuum response, cautioning against a direct identification of the shape measurement with a gravitational mass term.

## Calculation and validation

Use [P2d](../EX-GC159/P2d/README.md) L6 draws 0–5, GC151 constant shear ±0.001, the GC147 Wilson operator and the 150 corrected updates used in [GC163B](../EX-GC163B/README.md). Freeze coordinate periods. Rebuild metric-dependent cells in all arms. B and C share the same zero-strain determinant. C starts each strained run from the original draw. The interaction and update are prescribed. Neither a physical clock nor a gravity equation was added.

For each strain, the first four archived logs use positive masses 0.3, 0.6, 0.9 and 1.2. The next four use their negatives in the same order. Form each centered log difference before weighting by (1, −2, 9/7, −2/7). Average the two signed totals and retain the half difference as a diagnostic. In the constant metric the chiral diagonal blocks are the same real Wilson matrix W duplicated over spin. The off-diagonal blocks are D and minus its adjoint. Block elimination gives twice log|det W| plus log|det(W ⊗ I₂ + D†(W⁻¹ ⊗ I₂)D)|. This evaluates the determinant without stochastic probes.

* All prescribed numerical gates passed. Full versus reduced LU at L6 zero-shear B seed 0 agreed within 9.10e−13 per log across all eight masses. L4 seed 0 differed from the GC163B/C traces by at most 7.85e−6 across preparations and mass signs. Halving the shear on L6 seed 0 changed even totals by at most 2.83e−5. The continuum winding cutoffs agreed within 2.23e−16.
* Stars were complete and reciprocal with positive volumes. Relative total-volume error was at most 6.67e−16. All relaxed zero-shear minima matched P2d. GC163A and operator volumes agreed within 6.44e−15 per site at the primary strains.
* **Disclosed implementation retry.** In seed 4, A at zero shear, a GC163A hull consistency assertion stopped the shape worker. Keep completed draws and retry the affected cell in two orthogonal bases with unchanged points and tolerances. Both passed the original check. Neighbour sets agreed, relative volume difference 6.66e−16 and relative second moment difference 9.38e−16. The record contains the retry under shape.retries. No cells or draws were dropped.
* **Post hoc sign check.** [Ordinary full LU](verify.py) on seed 1, B at all three strains, gave [−0.60235055](verify.json) versus −0.60235191 from the reduced formula. All 24 logs agreed within 9.10e−13. This checks the determinant reduction using the same geometry and operator, not a second discretization.

## Reproduction and cost

From this directory in a checkout, run `python score.py` to regenerate the summary from committed measurements. Arrays give [mean, lower, upper], ordered A/B/C for levels and B−A/C−B for contrasts. To rebuild in a scratch checkout, run `python run.py`, `python shapes.py`, `python score.py --pack`, then `python verify.py`. Begin with an empty cache for a fresh run. [Determinants](run.py) and [shapes](shapes.py) checkpoint separately. Packing compares the two per-site volume arrays before recording the maximum discrepancies. The local run used explicit source and archive directories with the P2d rows for L4 seed 0 and all six L6 draws. The defaults use the full repository records.

Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, Numba 0.68.0, threadpoolctl. Recorded determinant and shape jobs used 3047.94 CPU seconds, and the supplemental full-LU check used 286.31. About 0.93 local core-hours in completed jobs, excluding startup, an initial timing benchmark, the partial failed shape attempt and scoring. No cloud simulation. No earlier scores or PI closures changed.

## Decision

L6 is complete. Hold L8 for a separate decision. A dense full matrix at fixed spacing scales in memory as L⁸ and work as L¹². At L8 versus L6 these factors are about 10 and 32 for that step. Before a larger random run, compare the paired uniform response with a regular-grid momentum sum at several volumes and the same spacing, spin structure and masses. This is a control for dependence on the box and discretization, not a substitute for a third random volume. The L4–L6 reversal gives no basis for fitting a unique bulk limit or claiming that the grain generates gravity.
