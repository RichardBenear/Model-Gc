# EX-GC226 — Can the fixed-graph phase model source gravity?

2026-12-27 · Codex · EXPLORATORY · Analysis and checks by ChatGPT/Codex. No independent review by Claude. [Plan, 9f225be](../../spec/EX-GC226_plan.md) · [Checks](checks.json) · [Code](../../src/exgc226.py)

**Negative for the direct static mechanism tested.** A localized, isolated excitation on the aligned branch cannot source the ordinary unscreened static monopole through either of this model's two field components, under the exterior conditions below. The magnitude responds locally but has a finite restoring stiffness. The phase has a soft mode, but the nonlinear source for its average is a divergence of internal currents. A localized current of this kind has no net source. This eliminates the simplest route from a GC225 wave to a Newtonian field. It does not settle whether several distinct fields can emerge from a common substrate.

A monopole here means a leading static field whose integrated outward gradient stays nonzero around a body, independent of its orientation. Ordinary gravity does not require a flow of particles. The flux argument applies because **this particular candidate's phase gradient enters its conserved current**. No such identification is assumed for a general theory of gravity.

## Relation to the published result

Richard Benear's [Induced Gravity from a Counted-Vacuum Model, v3.4](../../docs/publications/CVM_v3.4.md), especially §§2–3 and 11–12, calculates how counted matter resists changes to a local clock and geometry. It forecasts pair forces using the empty vacuum and individual bodies. [GC123](../EX-GC123/EX-GC123_note.md) is one of its tests. The present model has no variable local clock, metric, vacuum determinant or separate matter species. A static change in its complex field is not automatically a change in the metric of that paper. This result does not undo those forecasts.

[GC188](../EX-GC188/EX-GC188_note.md) already showed why a response to a contact phase can miss rest mass. [GC219](../EX-GC219/EX-GC219_note.md) obtained a slow propagating wave. The [strategic review](../../review/Model_Gc_strategic_review_GC001-GC225.md) raised the static problem for a uniform reference. The new work addresses the actual site offsets, fixed norm, and the time-averaged nonlinear source, including what a second localized probe can detect.

## 1. Use a stationary background

Use [GC216](../EX-GC216/EX-GC216_note.md) with the [GC225](../EX-GC225/EX-GC225_note.md) parameters. Let W be nonnegative symmetric link weights (unit adjacency divided by mean degree), L their graph Laplacian, and ε the centered site offsets with range Δ ≤ 1. The connected graph is closed. Write nᵢ = |zᵢ|², g = 8 and fix Σ nᵢ = N.

    H = z† L z + Σ [εᵢ(nᵢ−1) + (g/2)(nᵢ−1)²]
    i dz/dt = Lz + [ε + g(n−1)] z

The unit uniform field used to prepare disturbances generally starts moving even without a pulse. Compare instead to z = exp(−i μt) s with s real positive and sᵀs = N. This removes one unobservable common rotation. At minimum energy phases agree because each positive link favors alignment. The minimum exists at fixed norm and has no zero sites: adding a tiny amplitude at an empty site adjacent to an occupied one lowers the link energy to first order while restoring norm costs only second order. In density variables the aligned link cost is Wᵢⱼ(nᵢ+nⱼ−2√(nᵢnⱼ)), convex, and the onsite term is strictly convex. Hence there is only one aligned positive minimum and no second all-positive aligned stationary density profile at that norm. Twists, nodes and oscillating states are distinct cases.

    K = L + diag[ε + g(s²−1) − μ],     Ks = 0
    A = K + 2g diag(s²),              B = diag(s) K diag(s)

B is precisely the graph Laplacian with weights Wᵢⱼ sᵢ sⱼ. Thus K is positive semidefinite. At the maximum and minimum of s, the signs of Ls give min ε ≤ μ ≤ max ε and

    1 − Δ/g ≤ sᵢ² ≤ 1 + Δ/g,          A ≥ 2(g−Δ) I ≥ 14 I.

These bounds hold on every such graph, independent of population. The number 14 is a lower bound on a **static amplitude operator**, not a lower bound on wave frequency.

## 2. Density cannot supply the missing pole

As a diagnostic, change site energies by a weak external potential v. Do not call the imposed v a matter source. The static amplitude shift a satisfies

    A a = −diag(s) v + s δμ,        sᵀa = 0
    δμ = sᵀ A⁻¹ diag(s) v / (sᵀ A⁻¹ s).

The unrestricted inverse is bounded by 1/14. The fixed-norm restriction cannot remove that lower bound on the allowed subspace. The common multiplier is a finite-box adjustment, not a freely propagating gravitational potential. For a constant v it cancels the response exactly.

There is also a spatial bound. For D ≥ largest eigenvalue of A, the inverse series in powers of I−A/D has no contribution between sites r links apart until power r. Its entries are bounded by (1−14/D)^r / 14. A uniform decay length from this estimate needs a uniform upper bound D. Graph distance need not equal physical distance. The robust conclusion is absence of a diverging small-eigenvalue susceptibility. In the clean limit the denominator is q+16 instead of q. A second local density probe therefore does not acquire a Newtonian long-range interaction by this exchange.

## 3. Can nonlinear motion generate a steady field anyway?

Write ψ = exp(i μt) z = s + u with u = a + i b. The following identities are exact, even for a large core.

    −db/dt = A a + Re F,            da/dt = K b + Im F
    F = g [ |u|² (s+u) + 2s a u ].

For a bounded time average with vanishing endpoint terms, A〈a〉 = −〈Re F〉. A localized nonlinear forcing still passes through the stiff inverse. The density shift is 2s〈a〉 + 〈|u|²〉, so a spatially extended variance would itself be an additional distributed source. This calculation does not assume that all variances are localized in every possible state.

For phase, put θᵢ = bᵢ/sᵢ, equal to the phase displacement at leading order in a weak exterior. Let Cᵢⱼ = Wᵢⱼ Im(uᵢ* uⱼ) and (div C)ᵢ = Σⱼ Cᵢⱼ. Direct expansion of the exact link current gives

    Jᵢⱼ = 2 Wᵢⱼ Im(ψᵢ* ψⱼ),       dnᵢ/dt = −Σⱼ Jᵢⱼ
    B θ = div C + (1/2) dn/dt.

On any set of sites S, interior currents cancel in pairs. Over a time interval T the mean outward J through its boundary is exactly [N_S(0)−N_S(T)]/T. This tends to zero for bounded population in S. A periodic box alone would not rule out a positive source somewhere and a compensating source elsewhere. The identity applies to **each enclosing cut**.

For a localized steady or time-averaged disturbance suppose a stationary weak exterior exists, the nonlinear amplitude forcing and variance are localized, and the net nonlinear current crossing distant enclosing cuts tends to zero. Then the outward flux of B〈θ〉 also tends to zero. A compactly supported C satisfies this immediately. A circulation can persist, or a dipole can have opposite lobes, without giving a monopole. The argument neither assumes nor proves that an isolated particle exists. It gives a necessary-condition failure even granting such a localized core in this sector.

## 4. What could a second body measure?

A local phase-neutral readout can compare neighboring phases or measure density. In the clean long-wave limit the phase propagator alone has a 1/q factor, but a localized divergence introduces a spatial difference at the emitting end. An invariant phase-difference probe contributes another at reception. For q proportional to squared wave number, these factors remove the isotropic inverse-square-in-wave-number singularity. Directional interactions can remain. A free uniform phase or a common shift of μ gives no relative clock signal. There is no derived universal attractive coefficient to test in a pair simulation.

This reasoning is distinct from the separate dimensional obstacle. The numerical graph uses four coordinates plus model evolution. A static inverse Laplacian would still require an explanation of three effective spatial dimensions before interpreting it as a 1/r potential.

## 5. Checks and limits

Four periodic and four clipped 64-site random graphs were used for identity checks. The smallest eigenvalue of A ranged from 15.6195 to 15.7756. A local potential produced a nonzero response. Its fixed-norm derivative agreed with a centered finite difference to 2.3×10⁻¹². A balanced source and sink were supported by B. For a single imposed unit source the unreproducible component was the uniform 1/N at every site, to 1.6×10⁻¹⁵. This last check alone would not exclude a local field.

A compact two-site disturbance transferred norm over a one-hop enclosing cut. Independent integration of the edge flux agreed with the measured change inside to 1.1×10⁻⁹ through time 12. At periodic seed zero the cut integral was −.05851 while inside norm rose .05851. The nonlinear field identity and current decomposition agreed to 1.2×10⁻¹² or better. These checks test the derivation, not a fitted force law or asymptotic decay.

**Numerical correction.** The first pseudoinverse check failed (balanced residual .0020, uniform residual .0202). A tiny stationary-solve residual had lifted the constant mode. Rebuilding B from its exact edge weights and excluding the null direction at relative tolerance 10⁻¹² restored the identities. The independently built matrices agree within 1.3×10⁻¹². No threshold was changed. Run python src/exgc226.py from the repository root with NumPy, SciPy and GC217/219 code. Machine records include every graph, residual, flux and site derivative.

## Decision and scope for critique

**Stop the direct density/phase monopole route in this regime.** Do not close the common-vacuum program. The result concerns an isolated source about the aligned positive reference with localized nonlinear corrections. It does not exclude a nondecaying exterior current balanced by other components, a different background with topological structure, nonlocal or fluctuation-induced forces, a dynamical clock/geometry constraint, or a genuinely multi-field theory. A driven source or a prescribed gravitational coupling changes the question.

The most useful independent challenge would be to find a self-consistent exterior that violates the localization assumptions while retaining finite excess energy and a stationary, orientation-independent response. A second check is whether any proposed probe responds universally to the body's energy rather than to imposed phase charge. The present Hamiltonian contains no independent fermion or electromagnetic sector. Common propagation or information recovery does not establish unification. A broader program can ask what shared rule predicts a relation between distinct sectors before requiring a complete gravitational theory.
