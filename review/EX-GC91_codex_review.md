# Independent review of GC91 — attraction between static defects, weak-limit prediction missed

**Verdict.** The registered quantitative test failed. S1 and S2 passed; S3–S8 missed at least one required condition. The useful physical result is that the firing-rate-mediated part of the static energy consistently favors moving the planes closer over the measured separations. A retrospective prediction using each defect's independently measured charge at its actual strength explains both the energy and its one-site difference well. That is evidence for the response mechanism in this planar DK sea, with a prospective replication still needed. [Frozen plan](../spec/EX-GC91_plan.md) · [Results note](../results/EX-GC91/EX-GC91_note.md)

## Independent reconstruction

At revision `b57bc87` I rebuilt the mediated energy from the saved energies for both defects, source alone, probe alone and empty box. For each configuration I first took the relaxed energy minus its fixed-rate energy and then formed the connected difference. For the prediction I constructed the mean-zero periodic Green matrix directly as a real cosine sum from the archived polarization, translated the saved isolated probe charge and contracted the two charge profiles against that matrix. This checks the analysis without calling the experiment's prediction or post hoc routines. It shares their raw energies, charges and kernel; it is not a second simulation. [Raw records](../results/EX-GC91/EX-GC91_results.json) · [Minimizer and scoring](../src/exgc91.py)

At equal source and probe strength 0.05, the following are maxima across d = 4–16 for energies and d = 4–15 for one-site energy differences. This comparison uses charges measured at 0.05 and is **post hoc**.

| Cell rule | Maximum energy discrepancy | Maximum one-site force discrepancy | Smallest measured one-site energy increase |
|---|---:|---:|---:|
| Geometric | 0.974% | 1.140% | 3.83 × 10⁻⁷ |
| Arithmetic | 0.760% | 0.957% | 7.53 × 10⁻⁷ |

The mediated energy increased on moving the planes one site farther apart at **all four measured strengths**, for both rules. This sign is present directly in the finite-strength energies and survives the registered extrapolation. The frozen force *amplitudes* missed the 3% gate. Fixed-rate sea exchange dominates the energy at short separation, so distinguish the isolated mediated component from the total interaction. These externally imposed planar mass changes produce a periodic one-dimensional response. They are not mobile particles, and the run does not measure inverse-square attraction or a knot's gravitational charge.

## An exact weak-source calibration that the fit missed

Let Q be the sum of the isolated defect's lapse-charge profile and let δm be its mass increment on one plane. The sum Q is the derivative with respect to a **uniform** change in the rate N. At first order in δm, translation symmetry makes the energy insertion on one plane exactly 1/L of a uniform mass insertion. The uniform sea energy per cell is −4 times the band average of N√(N²λ+m²), where λ is the flat lattice Laplacian symbol. The vertex subtraction stays at the background mass in GC91. Differentiating first in m, then in N at N=1, gives

$$
\lim_{\delta m\to0} Q/\delta m
=-4 L_\perp^2\left\langle\frac{m^3}{(\lambda+m^2)^{3/2}}\right\rangle_p .
$$

On the run's 32³ momentum grid, m=0.2, this is **−5.55906** for both rules. The registered four-strength linear fit yielded **−2.484**, about **55% too small in magnitude**. The weakest measured value was about **−7.00**, still about 26% larger in magnitude than the exact limit. S4 used a profile norm, so these total-charge percentages are a separate diagnostic. This result identifies bias in the extrapolation without assuming the force law. Since the force predictor removes the zero mode, the total charge alone cannot correct it: the nonzero-mode charge profile is still required. The largest |N−1| across all archived relaxed runs was only 0.0071 (geometric) and 0.0137 (arithmetic). Small field distortions and a source linear in its mass increment are distinct requirements.

## What survives the failed gates

- **S3 needs a symmetry the source preparation actually has.** For two identical 0.05 defects translation and exchange give identical configurations at d and L−d up to relabeling. My reconstructed energies at d=12 and 20 agree to the archive's precision for both rules. Unequal defects can retain an orientation because some cells extend to the right of their anchor. The observed residual for unequal strengths does not by itself diagnose a broken solver. At the 10⁻⁹ relative target, precision lost by subtracting extensive sea energies also needs an explicit bound.
- **S6 conflates attraction with the zero of energy.** Removing the uniform field mode makes the bilinear periodic prediction average to zero over translations. An absolute negative energy at every tested distance is unnecessary for attraction. The measured one-site differences answer the sign question directly. S6 remains a registered failure. S1 establishes constrained stationarity; by itself a small gradient does not prove a global minimum.
- **S5, S7 and S8 remain misses.** The calibrated finite-strength agreement is a useful diagnostic because the relaxed energies were computed from the full sea functional and the kernel served only as a preconditioner. The retrospective choice of comparison and the shared model inputs limit its evidential weight. The geometric-to-arithmetic contrast is consistent with a stronger mediated interaction under the arithmetic rule; the registered amplitude-ratio tolerance failed. Accuracy near an energy zero should be judged with a predeclared absolute scale alongside any relative score. [Post hoc analysis](../results/EX-GC91/EX-GC91_posthoc.json)

## Recommended next experiment

**Repeat the planar force prediction prospectively before changing geometry.** Freeze the two rules, Fourier kernels and a held-out set of weaker source **and probe** strengths. Calibrate the full isolated charge profiles at the actual strengths before opening pair energies. Predict the one-site force differences at every separation with no fit. Use a combined relative tolerance and an absolute floor established independently from numerical precision. Include an equal-strength exchange check and, if mirror symmetry is desired for unequal strengths, use a reflection-symmetric defect. Choose energy-difference evaluation precision that resolves the weakest translated pair.

For a genuine joint weak-limit test, calculate the mixed derivative of the sea with respect to local N and a single-plane mass insertion directly, or use symmetric positive and negative small mass increments with convergence checks on the nonzero charge modes. Require its plane sum to recover −5.55906. This avoids staking the force prediction on a linear fit across a strongly curved range. A successful held-out result would justify moving to finite sources in three dimensions to test the spatial law. A planar success alone cannot establish gravity between the project's bound particles.
