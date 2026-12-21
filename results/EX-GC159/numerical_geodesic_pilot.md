# EX-GC159-P2b — Numerical geodesics and a paired uniform response

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · Local single-thread pilot

**The geodesic check passed. The corrected uniform response moved farther from zero on the one tested point set.** The original [GC151 relaxed sample 0](../EX-GC151/records/L8_R_s000.json) was reproduced exactly at all four masses. Changing the update shifted its signed total from −0.785577 to −2.235266. This tests implementation sensitivity. It cannot establish a mean, a graviton mass, the ripple sign, or entanglement equilibrium.

## What was checked

The [P2a test](paired_relaxation.md) used known coordinate maps to move points exactly. Here the [numerical driver](../../src/exgc159p2b.py) obtains initial tangent vectors by solving a boundary-value problem, sums the raised repulsive forces, and integrates the resulting step along a geodesic. The exact coordinate maps supply reference answers only. The update is specialized to the tested metric families, not an arbitrary four-dimensional metric solver.

For a pair with separation tangent $v=\log_x(x')$ and distance $r$, its displacement contribution before multiplying by the step size is $-4(1-r/r_c)^3 v/(r_c r)$ inside the cutoff. Using $v$ directly raises the index of the old covector $g v$. Neighbour search uses a lower bound on length stretch (0.7 for gauge cases, 0.8 for the tested constants and ripples). The candidate radius stays below half the shortest coordinate period. Use $r_c=1.15$, step 0.05 and 150 sweeps.

The varying metrics depend on coordinate $z=x_2$. For the TT1 ripple the transverse metric has diagonal $\sqrt{1+h^2}$, off-diagonal $h=e\cos(kz)$ and determinant one. With conserved transverse momentum $p$, evolve transverse velocity $g_\perp^{-1}p$ and acceleration $\ddot z=-p^T(\partial_z g_\perp^{-1})p/2$. The shift uses conserved transverse momentum and constant z velocity. Longitudinal evolution conserves signed proper speed. The solver uses fourth-order Runge–Kutta and iterative endpoint correction. Constant metrics use exact straight geodesics. Use an explicit translation by minus one quarter wavelength for sine waves as in the verification driver.

## Numerical accuracy

L=4, seed 141004000, 259 points. The prospective criterion was below $10^{-7}$ spacing units for maximum physical displacement and active-distance error, with identical active links after 1 and 150 steps and decreasing error on refinement. All tested comparisons passed. Values below are maximum physical position differences at 150 steps.

| Test | 16 integration steps | 32 integration steps |
|---|---:|---:|
| Clock +0.10 | 8.44e−15 (straight) | — |
| Shear +0.001 | 6.61e−15 (straight) | — |
| Shift +0.30 | 1.28e−9 | 8.02e−11 |
| Longitudinal +0.30 | 2.54e−8 | 1.64e−9 |

The curved TT1 cosine case (+0.001, first mode) changed by at most 1.42e−10 in coordinate position after 150 steps when increasing from 8 to 16 integration steps. [Verification record](numerical_check.json).

**Independent curved check.** The [supplemental driver](../../src/exgc159p2b_verify.py) compared 64 short pairs in each of eight L=8 cases (first and second modes, sine and cosine, ±0.001) against [GC139](../../src/exgc139.py) using its connection-based solver with 48 steps. All 512 reference shots converged. Largest initial tangent difference 1.801e−11, largest cross-integrated endpoint difference 1.803e−11. These descriptive checks sample individual geodesics. They do not test every curved relaxed point set. [Record](independent_tt1.json).

## Fixed-period vacuum pilot

The [pilot](../../src/exgc159p2b_pilot.py) used L=8, relaxed seed 0, 4,136 points, ±0.001 constant shear and 150 relaxation sweeps. Both arms used the same flat reference, 18 colours, phase vector, spin dilution, masses, weights, geometry builder and linear solver settings as the [original driver](../../src/exgc151_run.py). Constant metrics allow exact straight tangents and steps. The transient straight-log shortcut asserts zero connection. Both arms share the same candidate radius and differ in the force update. Periods remain fixed in coordinates, so this is a physical shear of a finite torus. A coordinate-invariance test cannot require this response to vanish.

| Mass | Weight | Original and archive | Corrected |
|---|---:|---:|---:|
| 0.3 | 1 | −61.942481 | −138.505960 |
| 0.6 | −2 | −59.110091 | −131.366884 |
| 0.9 | 9/7 | −56.289886 | −124.713512 |
| 1.2 | −2/7 | −53.583015 | −118.590042 |
| Signed sum | | **−0.785577** | **−2.235266** |

[Paired record](matched_uniform.json). Zero reproduction discrepancy against tolerance 1e−4. No incomplete stars reported. The largest point displacement between arms was 0.001267 spacing units. The geometry builder flagged 947 and 892 vertices for rebuilding in the original pair, 817 and 815 after correction. Those are risk flags, not counts of actual flips. The signed difference is −1.449689 and the magnitude ratio is 2.845. The response involves second differences and cancellation between large terms. Probe noise, connectivity changes and step sensitivity can still affect this comparison.

**Interpretation.** The pass flag refers to numerical checks and reproduction. There was no directional success threshold for the corrected response. A single point set and one set of trace probes cannot separate a change in the mean from a change in sample scatter. The [original GC151](../EX-GC151/EX-GC151_note.md) reported a relaxed uniform sample SD of about 3.3. Do not replace one member of that ensemble with a different algorithm or revise its verdict. No ripple vacuum response was rerun.

**Recommendation.** Check strain-step and probe sensitivity on the same seed, then use the other five archived relaxed seeds as matched pairs if stable. Compare the distribution of paired shifts and the raw dispersion. Defer a full ripple campaign until those diagnostics justify it.

## Reproduction

From the repository root, run these separately in the same working directory with the recorded dependencies. The pilot requires the successful numerical check file. The intermediate checkpoint is marked incomplete until the corrected arm finishes. Use matched_uniform.json for the final result.

```text
python src/exgc159p2b.py
python src/exgc159p2b_pilot.py
python src/exgc159p2b_verify.py
```

Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, Numba 0.68.0. Driver CPU 38.70 + 548.17 + 2.39 seconds, 0.164 core-h of 0.50. [Exploration log](../../archive/explore_LOG_to_2026-12-21.md). Original code and verdicts unchanged. No wider P2 run.
