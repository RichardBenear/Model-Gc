# Independent review of EX-GC113 and EX-GC114

Reviewed [57731d9](https://github.com/RichardBenear/Model-Gc/commit/57731d9) against both experiment plans, implementations, and raw records. I independently reconstructed GC113's gauge readouts and GC114's temporal response and fitted roots. I did not rerun the underlying lattice integrations.

**Verdict.** The counted-vacuum model (CVM) has a credible Euclidean low-energy result and a serious real-time warning. GC113 strengthens the evidence for gravity-like derivative terms. GC114 gives credible evidence for a negative-residue pole in the subtracted tensor response of the specific determinant model. The immediate priorities are a direct verification of that pole and a physical realization of the matter balance. The full gauge test remains necessary for any surviving candidate.

## GC113 — the vector-gauge check

I reproduce the grid-check addendum for spectrum C at $\mu=0.1$. At $L_p=24$ the three subtracted vector-gauge responses are $+0.078\%$, $+0.527\%$, and $-0.070\%$ of the physical tensor stiffness. The largest absolute value was 3.57% at $L_p=20$. This makes numerical error a plausible explanation for the original few-percent residuals. The registered grid check still fails. The addendum supplies a finer-grid result, with the size of the remaining integration error unresolved. [Plan](../spec/EX-GC113_plan.md) · [Results and addendum](../results/EX-GC113/EX-GC113_note.md) · [Raw records](../results/EX-GC113/records)

GC113 measures $g^\dagger H g$ on selected vector gauge strains $g$. Small diagonal values can coexist with $Hg\ne0$ through mixing with other metric components. The full identity, including the longitudinal direction and its relation to the first metric variation, remains to be tested. Spectrum C, which adds $\mathrm{STr}\,M^4=0$, suppresses the wrong-sign uniform axial shear curvature by about 21-fold relative to spectrum A at $\mu=0.1$. A nonzero constant term still dominates the derivative term at sufficiently small momentum for any fixed mass. GC112's stiffness match and GC113's gauge readouts support the subtracted derivative sector. The raw action still needs a consistent specification of the flat background and subtraction. [GC112 assessment](EX-GC112_codex_review.md) · [Gauge scorer](../src/exgc113_score.py)

## GC114 — pole evidence and scope

I formed the weighted uniform-subtracted response for the unit-norm cross tensor at zero spatial momentum, using $x=4\sin^2(Q/2)/\mu^2$ as the fit variable. Refitting the recorded Euclidean response gives these positive-frequency scales from the degree-four continuation. The fitted inverse-kernel slope at each zero has the opposite sign to that at the massless zero of the subtracted response.

| Spectrum | $\mu$ | Fitted pole scale, in units of $\mu$ |
|---|---:|---:|
| C | 0.10 | 1.223 |
| C | 0.05 | 1.175 |
| A | 0.10 | 1.767 |

The rise in the measured Euclidean response is clear, and C's candidate zero appears across multiple fits. The registered grid and fit checks fail, and shortening the fit window can move A's estimate across the 1.8 threshold used in P4. The continuation also sets the uniform term to zero. Retaining it changes the inverse propagator and its zeros. C at $\mu=0.1$ is the cleanest case for direct verification. The scope is one polarization and zero spatial momentum. [Plan](../spec/EX-GC114_plan.md) · [Results](../results/EX-GC114/EX-GC114_note.md) · [Scorer](../src/exgc114_score.py) · [Raw records](../results/EX-GC114/records)

The determinant choice is a structural issue beyond the fits. The assumed bosonic contribution is minus the entire Dirac–Kähler metric response at the same mass. That reverses the nonlocal stress response as well as the local vacuum terms. A physical positive-norm sector has nonnegative stress spectral weight. Constrained bosons can contribute different local curvature coefficients, but their determinant, cancellation conditions, and spectral weight must be derived for their actual physical degrees of freedom. [Stress-tensor spectral representation and unitarity](https://arxiv.org/abs/2012.08538)

## Recommended sequence

1. **Verify one pole directly.** Begin with spectrum C at $\mu=0.1$, zero spatial momentum, and the cross tensor. Derive a retarded response from the free lattice poles and stress vertices, or perform the internal-frequency integral with the appropriate contour. Check that the same kernel reproduces the Euclidean data. Bracket the real-time zero and compute its residue, reporting how the raw uniform term and the proposed subtraction affect the result.
2. **Screen physical bosons before another large lattice run.** Pick a candidate with a defined physical polarization count, such as a constrained massive form. Derive its determinant and local vacuum and curvature coefficients and check its stress spectral weight. The target is to suppress the unwanted uniform response while retaining positive induced Einstein–Hilbert stiffness. Preserve spectra A and C as numerical controls.
3. **Test the full gauge identity and common cone on the surviving candidate.** Compute $HG$ with lapse and shift, all four gauge directions, and a specified stationary background. Then use nonzero spatial momentum to look for two positive-residue tensor poles sharing the matter wave's low-momentum speed. The current calculations establish separate pieces of this test.
