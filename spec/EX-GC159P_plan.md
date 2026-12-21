# EX-GC159-P — Can event counting explain the uniform vacuum response?

CVM · Exploratory · 2026-12-19 · [P1 analytical result](../results/EX-GC159/uniform_response_audit.md) complete, [P2a paired check](../results/EX-GC159/paired_relaxation.md) complete · ChatGPT / Codex

Part of [GC159](EX-GC159_plan.md). The PI approved the paired geometry diagnostic and [P2b numerical verification and one-sample pilot](../results/EX-GC159/numerical_geodesic_pilot.md), both complete. [P2c](../results/EX-GC159/uniform_sensitivity.md) checked sensitivity. Single-probe gate failed. [P2d](../results/EX-GC159/P2d/README.md) completed the multi-size uniform shear test (1.82 of 2 core-h). [P3 archive analysis](../results/EX-GC159/P3/README.md) complete. [P4](../results/EX-GC159/P4/README.md) measured localized shear mixing on nine sets. [P5 spatial averaging and gapped bands](../results/EX-GC159/P5/README.md) complete. [P6 volume audit](../results/EX-GC159/P6/README.md) complete. [P7 equal-event construction](../results/EX-GC159/P7/README.md) complete. [P8 shared transport](../results/EX-GC159/P8/README.md) complete. [P9 vacuum relaxation](../results/EX-GC159/P9/README.md) complete. [P10 local probes](../results/EX-GC159/P10/README.md) complete. [P11 matter feedback](../results/EX-GC159/P11/README.md) complete. [P12 rest response](../results/EX-GC159/P12/README.md) complete. [P13 finite size](../results/EX-GC159/P13/README.md) complete. [P14 counting limits](../results/EX-GC159/P14/README.md) complete. [P15 induced vacuum](../results/EX-GC159/P15/README.md) complete. [P16 resolved profiles and stationarity](../results/EX-GC159/P16/README.md) complete. [P17 static continuation](../results/EX-GC159/P17/README.md) complete. [P18 matter stress balance](../results/EX-GC159/P18/README.md) complete. [P19 mass and geometry](../results/EX-GC159/P19/README.md) complete. The wider response study remains proposed. P1 used paper and archive work only, 0 simulation core-hours. Any further numerical work requires a separate PI decision, named owner, costed cap and prospective scoring rules. Earlier verdicts stand.

## Decision this test should support

Can we retire the uniform subtraction in the static scalar response of a specified 4D spinor construction? Test three progressively stronger possibilities.

1. Proper event density alone forbids a uniform shape cost.
2. The probability law for the events plus the intrinsic geometry rule forbids a bulk cost on average. Individual samples can still have residual forces.
3. That cancellation is accurate enough in one large realization to leave a measurable response to curvature. This requires a separate fluctuation and long-wave check.

A zero constant term would explain one function of local normal ordering (LNO). Equality with the whole subtracted GC127 kernel, physical entanglement and Jacobson stationarity are separate questions.

## What we can reuse

| Study | Evidence | Missing for this test |
|---|---|---|
| [GC128](../results/EX-GC128/EX-GC128_note.md) | Random events, regular cells and regular ticks differ at fixed density in 1+1D. | Four-dimensional clock response |
| [GC133E](../results/EX-GC133/stageE/EX-GC133E_note.md) | 4D random Hodge shear consistent with zero in one small box. | Spinor vacuum and scalar sector |
| [GC141](../results/EX-GC141/EX-GC141_note.md) | Spinor vacuum passes paired coordinate relabellings. | A squeeze at fixed event labels and fixed periods changes the physical torus. |
| [GC151](../results/EX-GC151/EX-GC151_note.md) | Uniform tensor squeeze costs 0.51 ± 0.76 on Poisson points and 15.97 ± 0.38 with a fixed coordinate exclusion distance. Relaxed controls were inconclusive on the mechanism. | Direct scalar test. The difference of two ripple responses cancels a constant by construction. |
| [GC159-O](../results/EX-GC159/entropy_curvature_normalization.md) | Raw regular-grid scalar response gives the wrong sign. LNO gives conditional near-balance. | Independent explanation of the subtraction |

## P1 — Paper test first

**Hold the count fixed and vary the shape.** Work in Euclidean order $(t,x,y,z)$ with wavevector along $x$. Take $g=\exp(\epsilon H f)$ for symmetric traceless $H$, with $f=1$ or a periodic cosine. This keeps the proper four-volume element exactly fixed. For uniform clock versus space use $H=\mathrm{diag}(-3,1,1,1)/\sqrt{12}$. Compare a transverse shear of the same norm. Include the second-order metric change when translating a linear metric Hessian. A volume term can otherwise masquerade as a shape cost.

* Try to construct a nonzero shape energy obeying the same counting constraint. Identify exactly which extra structure it uses, such as a reference cell metric. If it is allowed, reject sufficiency of counting alone.
* For a constant metric, change variables to $y=g^{1/2}x$. Track the point measure, boundary periods, triangulation, spin frames, transport, cutoffs, measure factors and determinant. Test whether the full rule is carried to its flat version. A homogeneous Poisson law or fixed-count uniform sample in the transformed domain is the baseline. Repeat for a coordinate exclusion distance and a distance defined in the proper metric. For the latter include the change of sampling law and its normalization.
* Derive the condition for shape-independent bulk vacuum density as the box grows. State assumptions on locality, integrability and boundary sensitivity. A finite torus can retain real shape dependence. Distinguish averaging log determinants from taking the log of the averaged weight. Include changes of connectivity and possible failures of differentiating under the average.
* If full Euclidean rotation symmetry holds in the bulk, derive whether the uniform quadratic form on traceless strains has a single coefficient. Check whether the clock, spin prescription or cutoff breaks that symmetry. Do not extend a zero-momentum symmetry to nonzero momentum without a derivation.

**Deliverable and stop rule.** Produce a table of necessary assumptions, a counterexample or proof for each claim, and an inventory of usable archived channels, sample sizes, periods and uncertainties. If the symmetry requires changing the physical rule or explicitly subtracting a flat reference, label that additional assumption. If only the ensemble mean is protected, proceed to feasibility for single realizations. Stop before simulation.

## P2 — Conditional numerical design

Use one archived 4D spinor implementation and lock its masses, regulator weights, solver, boundary conditions, units and point law before new data. Translate to GC127 only where these match. Start with a small precision and cost pilot if approved.

1. Pair the same random points and trace probes at $0,+\epsilon,-\epsilon$, then halve the strain. Rebuild intrinsic geometry at each strain. Keep the old coordinate-spacing control and a pure relabelling control. For a metric-dependent point law use paired draws with the correct marginals. Record first derivatives as well as second differences. Do not discard connectivity flips.
2. For raw vacuum action $W$, measure $[W(+)+W(-)-2W(0)]/(V\epsilon^2\langle f^2\rangle)$. The baseline centers a finite difference. Never remove the uniform Hessian from the ripple. Report by mass before signed sums. A cancellation only after a special regulator combination is a different mechanism.
3. Recover the full constrained scalar matrix with $v=\mathrm{diag}(1,-1,0,0)$, $w=\mathrm{diag}(0,-2,1,1)/\sqrt2$ and $v+w$ by polarization. Check the direct clock squeeze against the reconstructed form. Test a second orientation. Retain a tensor channel. Separate coordinate modes from curvature-producing modes using the linearized curvature readout in [GC159-N](../results/EX-GC159/stress_entanglement_equilibrium.md).
4. Use at least three box sizes and multiple wavelengths, including a common physical wave number across boxes. Examine the raw intercept and the leading wave-number dependence separately. Only interpret a quadratic slope in a demonstrated long-wave range below the lightest mass and well below the cutoff. Otherwise restrict the verdict to the uniform term. A zero response everywhere fails the curvature test.
5. Track the ensemble mean, sample spread and trace-estimator error separately. Compare fluctuations with the physical signal at fixed wavelength and at the longest mode. For example, if density noise scales as $V^{-1/2}$ in four dimensions, it falls as $L^{-2}$, exactly like the lowest quadratic signal. More seeds can resolve the mean while leaving a typical universe noisy.

## Prospective decision rules

Before production, freeze the target mode, admissible boxes, amplitude and solver checks, seed counts, confidence procedure and uncertainty budget using independent pilot data. Proposed engineering tolerance is 10% of the independently predicted or independently measured curvature signal at that mode. Propagate the full matrix uncertainty to the energy-to-curvature response. Tighten the tolerance if inversion amplifies errors. This tolerance tests usefulness and cannot establish exact symmetry.

* **Supported at tested scales** requires a resolved curvature response of the expected sign, controls behaving as predicted, and a simultaneous 95% interval for the unwanted contribution wholly within tolerance. Require the same bound on typical sample fluctuations for a single-realization claim.
* **Residual shape cost** requires a resolved out-of-tolerance bulk contribution surviving the size and strain checks. Identify whether it follows the event law, regulator or fixed extra structure.
* **Inconclusive** covers broad intervals, unstable inversion, unresolved finite-size tails or insufficient wavelength separation. A mean compatible with zero is insufficient.

Only after this check should we revisit the entropy coefficient. The fixed proper four-volume used here differs from Jacobson's fixed spatial ball volume. Keep signed vacuum sums, configuration counts and physical entanglement separate. No Einstein equation, imposed entropy stationarity, fitted G or tuned uniform counterterm enters the candidate.
