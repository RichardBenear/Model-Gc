# EX-GC174 plan — geometric length-imbalance boson and the nonlinear continuation

2026-12-23 · EXPLORATORY desk derivation, no production simulation · CVM, our construction.
Owner/design/analysis: ChatGPT/Codex. PI go-ahead: "We have already used GC173 so you should use GC174. Go ahead and derive the bosonic operator."
Claude to review the analytical work before any production study. PI closure pending.
Base reviewed: main b336259521d231ab9fd6603552f566ddd3e48bab. GC173 is reserved by PI but absent on that accessible tree; do not infer its findings. Reconcile with GC173 before follow-on.

## Question and scope

Can a positive-energy microscopic geometric length fluctuation give a physical bosonic operator, rather than a negative-weight copy of the GC172 fermion operator? Can the same potential have a nonlinear hardening term, as a prerequisite for later discrete-breather work? Derive the Hessian, mode multiplicity, and a continuum curvature benchmark, not actual finite-grain gravity. The latter requires a separate curved spinor/scalar calculation.

## Prior-work check

- Question: what does a scalar internal geometric length-imbalance coordinate induce at quadratic order and in the vacuum curvature benchmark?
- Catalog search on pinned main (equivalent text searches): "Klein Gordon" (GC128), "boson spinor" (GC108,115,118,161,172), "deformation mode" (GC159-P14,170), "ring twist" (GC164–172), "breather" (no hit). Earlier repository code search for breather found none; this is not proof of novelty. GC06 is prior breathing-clock work; see its note. GC173 is not visible. Avoid any claim of exhaustive novelty.
- GC128 derives proper-volume counting of a second-order scalar, correcting GC99's scalar weighting.
- GC116 true spin transport changes curvature response and removes ghost in a mixture; GC117 reveals unequal G and gauge failure at lattice scale. GC118 fixes these below the PV scale, not at a physical grain.
- GC170-T5 fails physical mode counting (5 geometric modes vs 16 DK modes); GC161 separates physical cutoff from removing a continuum regulator.
- GC170-D0 loses regulator-dependent binding; GC171 A2 supplies a true spinor with a half-turn ring twist.
- GC172 uses a sign-reversed matched DK operator; flat mass moments balance but K_N is negative. GC137 random spinor symmetry test uses PV, not physical scalar plus spinor.
- GC06 breathing clock is a driven reaction-diffusion mechanism rather than conservative discrete breather.
- What is new: scalar internal length-imbalance Hamiltonian, its geometric Hessian, explicit rank mismatch and conditional heat-kernel response for actual spinors. No repeated GC172 DK run or previous Poisson test.
- Could existing data answer it? Partly (geometry weighting and spectra); no operator for the proposed internal length coordinate.
- Change in direction: retain or reject candidate analytically; if conditional sign good but mode counts fail, no full-volume run until physical count and microscopic matching are addressed.
- Class: extension / discovery screen. Recommendation: derive and check only.

## Candidate and assumptions (pre-check)

One real internal length-imbalance coordinate q per supplied ring site per cell. A complementary pair of positive proper lengths ell+delta, ell-delta has fixed sum 2ell; the two labels are transported consistently so q is signed. Treat the pair as constrained internal geometry, not metric/graviton variables. Postulate an identical positive squared-metric-length mismatch cost for the two members. Apply it to displacement differences delta=q_{j+1}-q_j, with positive kinetic inertia I and no onsite restoring term; keep the ring shift symmetry. Derive the potential and Hessian, not a new chosen curvature coefficient. A fixed-sum constraint, labels, ring length n, ell, cost scale, kinetic coefficient and external transport are assumptions; none is fixed by CVM so far. No postulated fourfold copy as a physical solution.

Use GC128 proper event weights and an intrinsic scalar gradient quadratic form on external simplices; continuum minimally coupled reference conditional on shared light cone, scalar transformation, proper rest lengths independent of external curvature and no additional curvature-dependent stiffness. Do not claim emergence of these assumptions. Derive the normalized scalar Laplacian plus periodic ring Laplacian, rank, PSD and zero mode. Compare with actual twisted Dirac squared operator on a smooth background, not a DK copy. One positive real scalar gives one determinant component; one 4-component Dirac spinor gives four signed components in the squared operator, with antiperiodic ring. Audit one scalar and a diagnostic four-scalar multiplicity separately. No manual splitting of hops; equal t=.5 is only the GC172 comparison, not a predicted equality. Evaluate reference heat coefficients and exact finite proper-time integrals at a common illustrative physical cutoff a=1, varying a as a sensitivity check. The cutoff is a benchmarking device, not a regulator field or proof of the finite lattice response.

## Checks and interpretation

- Algebraic expansion of the length-pair energy, Hessian and positive quadratic kinetic term; ring eigenvalues against analytic periodic/antiperiodic spectra (n=4,6,8,12). Compare moments p<n. Check external 4-simplex mass/stiffness on a relabelled and rotated simplex, constant mode, numerical Hessian of the energy. Zero mode is retained in mode counts; in the infinite-volume proper-time integral it is IR-integrable at a0/a1 order, not a finite-box logdet.
- Show heat-kernel signed curvature coefficient with and without rank matching; quantify flat leading mismatch and residual conditional flat term, not just G. No chosen xi*R*q^2, EH term, G input, PV fields, entropy extremization, vacuum counterterm or spectral tuning. Do not equate a0 cancellation to zero shear mass, tadpole or one G at the cutoff.
- The same potential may supply a hardening nonlinearity but a breather is not asserted; stability, localization, phase winding, quantization, microscopic multiplicity, external transport and gauge constraints are separate, pending.
- No production compute or new simulations authorized. Small deterministic numerical algebra checks only on one process, default exploratory desk cap 0.02 core-h (own stop; no production), record actual use. No fitted parameters or scoring of confirmatory forecasts. If any exact identity fails, record and stop.

## Deliverables

Plan; derivation and limitations (results/EX-GC174/EX-GC174_note.md); small reproducible Python check and compact JSON; catalog/roadmap update and reviewer questions. Claude review next, no PI closure presumed.
