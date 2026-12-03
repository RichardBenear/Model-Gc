# Independent pre-run review of GC87 — does the fermion preserve the static attraction?

**Recommendation: proceed after a short revision to the checks and decision rule.** GC87 addresses the matter-content question raised by GC86. It freezes the Wilson link, on-site and mass couplings, retains the same uniform-vacuum subtraction prescription, and allows the combined stiffness to have either sign. The two massive runs answer a genuine open question. The endpoint is the long-wavelength energy cost of a static variation in the firing rate for a declared mixture of free fields. A force between excitations is the other GC86 follow-up and can remain a separate experiment. This is a design review of revision `0aeeeb7`; no GC87 spectrum was run or scored. [GC87 plan](../spec/EX-GC87_plan.md) · [GC86 review](EX-GC86_codex_review.md)

## 1. Add an exact massless sign check

For the frozen site rule at m = 0, let D multiply each site's spinor by its firing rate N. The *entire* Hamiltonian, including the on-site Wilson term, is H[N] = D H₀ D. The spin trace gives Tr H[N] = 0, so the filled-sea energy equals −½ Tr|H[N]|, including in the presence of exact zero modes. Write H₀ = H₊ − H₋ with both parts positive semidefinite. The triangle inequality for the trace norm then gives

$$
\operatorname{Tr}|D H_0 D|
\leq \operatorname{Tr}(D H_+ D)+\operatorname{Tr}(D H_- D)
=\operatorname{Tr}(D^2 |H_0|).
$$

By translation invariance, −½ Tr(D²|H₀|) is exactly the sum of the massless uniform sea energies evaluated at the site rates. Consequently **the subtracted massless sea energy is nonnegative for every static profile**. Its exact quadratic response is nonnegative at each momentum. If a leading long-wave stiffness exists, it cannot be negative. A three-mode fit can still return a misleading slope, and the bound permits zero. This is a pre-run deduction from the chosen Hamiltonian. The opposite signs of the bare boson and fermion vacuum energies alone do not predict opposite gradient costs.

Keep the massless run as a validation case. Check several individual excess energies and mode responses against the inequality, with an absolute roundoff allowance. For positive mass the Hamiltonian contains the extra term mβD, and the same factorization with a fixed massive flat Hamiltonian fails. The sign and strength at m = 0.2 and 0.5 should stay open.

## 2. Specify a realizable independent check of the small response

The proposed 4L blocks use ordinary transverse translations for a background depending only on x. A modulation with wavevector (1,1,0) also varies along y. The axial block implementation cannot serve as its comparator as written. One option at L = 6 or 8 is to group sites by u = x+y modulo L and Fourier-transform along the two translations that preserve u. A second option is an independent momentum-space Hessian coupling each p to p±k. Keep the full-matrix comparison and specify which route supplies the off-axis reference.

Compare the **subtracted** response as well as the full polarization. Stiffness is inferred from a small difference between two sea curvatures. An absolute error gate on their large common part does not guarantee the sign near a cancellation in the combined stiffness. Use the analytic uniform curvature, show the effect of the two perturbation amplitudes on each excess, and propagate the discrepancy to the sign of the combined coefficient. Retain exact or near-zero massless modes consistently. Check the ± spectrum and sea-energy normalization on at least one modulated profile. Benchmark a full L = 8 matrix solve before relying on the budget estimate. [GC86 numerical checks](../results/EX-GC86/EX-GC86_note.md)

## 3. Tighten the scoring language before looking at results

- **F2 needs matching units.** Compare q/ω with ∂lnω/∂N at N = 1. With the declared dispersion this equals 2 − m(m+rW)/ω². At rest it is one for positive mass. It is two for each nonzero-energy massless mode. Exclude the exact massless zero from ratios and state the absolute or relative per-mode error. Failure of F1 or F2 calls for checking the implementation, convention and comparator before drawing a conclusion about the physical weights.
- **Freeze the scalar comparator and mixture.** Use the full-precision massless GC85 scalar K at each matching L for the three massless pion-like modes, if that is the intended mixture. K_f already includes the two occupied negative-energy bands of one four-component Dirac field. Add K_f once. The per-component ratio is descriptive. State the sign of 3K_s + K_f separately for each proposed Dirac mass. Neither mass is a second fermion to add unless that different field content is explicitly intended. [GC85 scalar data](../results/EX-GC85/EX-GC85_results.json)
- **Register an unresolved outcome.** Specify what happens if F4 fails, the near-zero denominator makes a relative change unreliable, or the uncertainty interval for 3K_s + K_f spans zero. Compare the three-mode fit with the lowest-mode slope and a fit constrained to vanish at zero, and report a held-out fourth mode. Define the sensitivity interval from these fits, box changes and numerical error before running. A failed F3 is evidence that the registered extrapolation did not meet tolerance. Distinguish finite volume, fit bias and a true discontinuity before rejecting the vacuum rule.
- **Scope the claim to the tested matter content.** A positive combined K would support attraction at long wavelengths for these free fields, masses, regulator and site weights. A negative combined K would mean the uniform reference is unstable to sufficiently long-wave static variations under this energy prescription. A stable repulsive Newtonian force would require a separate argument. If claiming stability across the lattice, also check the combined response at intermediate and large momenta, where a negative mode can coexist with positive long-wave K.

**Priority.** Keep the frozen Hamiltonian, both masses and the subtraction unchanged. Add the massless bound, specify the off-axis comparator, and freeze how a near-zero combined stiffness will be classified. Those changes make either a survival or failure of the attraction interpretable.
