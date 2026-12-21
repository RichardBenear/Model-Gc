# EX-GC159 plan: can a nonlocal rule on discrete events produce fixed-volume entanglement stationarity? (EXPLORATORY)

CVM, our construction. Status: **Analytical work through GC159-P19 complete, including separately authorized numerical diagnostics.**
Set up 2026-12-19 at the PI's request (Richard, 14:55 UTC: "I would like to have it [ChatGPT/Codex] do some of the
early analytical work"; 14:58 UTC: "Could you go ahead and create what is necessary?").

| | |
|---|---|
| Track | EXPLORATORY (RESEARCH_PROTOCOL.md). Cannot by itself support a programme claim. |
| Owner, analytical phase | ChatGPT / Codex (one owner at a time; write a handoff before any switch) |
| Owner, numerical phase | to be assigned by the PI when numerics start |
| Compute cap | 0 core-h for the analytical phase. Any run needs its own PI go-ahead and cap, logged first. |
| Closure | PI only |
| Files | this plan; [`results/EX-GC159/`](../results/EX-GC159/) (audit, notes, later results) |

## Question (PI's wording)

Investigate whether a nonlocal rule governing discrete event relationships can generate fixed-volume entanglement
stationarity.

Begin with a mathematical audit of the assumptions and identify a minimal discrete model. Establish whether
stationarity follows from the rule, whether it is stable, and whether the resulting geometry satisfies the appropriate
Einstein constraint.

Preserve the distinction between quantum entanglement entropy and the statistical count of configurations. Avoid
inserting Einstein's equation or an entropy-maximization condition into the rule being tested.

## Motivation

- **Jacobson's maximal vacuum entanglement hypothesis** (T. Jacobson, "Entanglement equilibrium and the Einstein
  equation", Phys. Rev. Lett. 116, 201101 (2016), arXiv:1505.04753): in small geodesic balls, the vacuum entanglement
  entropy is stationary at fixed volume; with an area-law UV entanglement density this is equivalent to the Einstein
  equation.
- **EX-GC120** (PI CLOSED 2026-12-06; [note](../results/EX-GC120/EX-GC120_note.md)): in the CVM, the induced 1/G
  (GC119 stiffness) equals the counted vacuum's entanglement entropy per unit area across a plane, S/A = 1/4G, in the
  continuum limit (M4ln +3.7%, both -1.6%; M6 +12.8% from a lattice term that falls as μ²).
- Link to the core goal (a mechanism for gravity): GC120 gives the area-law density Jacobson's argument needs. This
  study asks whether the *stationarity* half can come from a rule rather than being assumed. A clean negative (the rule
  only works if stationarity is built in) is an acceptable stopping point.

## Stages

1. **Assumptions audit** (owner: ChatGPT / Codex). Fill in
   [`results/EX-GC159/assumptions_audit.md`](../results/EX-GC159/assumptions_audit.md): every assumption in
   Jacobson's argument and in the GC120 result, its source, and whether a discrete rule would have to derive it or may
   assume it.
2. **Success criteria** (PI + ChatGPT / Codex): fill in the section below and commit it **before any model is
   written**.
3. **Minimal discrete model**: [relational hopping analysis](../results/EX-GC159/relational_hopping_analysis.md) completed analytically. It fails to establish stationarity or the Einstein constraint. No numerical run recommended for this candidate.
   [Fixed-volume analysis](../results/EX-GC159/fixed_volume_entanglement_analysis.md) finds that energy equilibrium and entropy stationarity separate under a matter perturbation. The model has a spatial volume and area readout, with curvature outside its state space.
   [Curved triangulation analysis](../results/EX-GC159/curved_triangulation_analysis.md) finds matter-selected intrinsic curvature at fixed area. The fixed triangulation boundary misses the area response of a geodesic cut.
   [Moving geodesic cut analysis](../results/EX-GC159/moving_geodesic_cut_analysis.md) computes a perimeter law for quantum entropy and a smooth curvature response. The independently selected geometry fails entropy stationarity.
   [Shared fermion response analysis](../results/EX-GC159/shared_fermion_response_analysis.md) shows that the two vacuum stationarity conditions turn off the first-order geometry force in the two-hopping family.
   [Curvature coupling screen](../results/EX-GC159/curvature_coupling_screen.md) retains a matter curvature force at a stationary vacuum. Independent source perturbations show that curvature load and entropy response do not obey a common balance.
   [General source screen](../results/EX-GC159/general_source_screen.md) constructs a zero-force source with nonzero entropy response for a stationary gapped vacuum and fixed quantum subsystem, when the source is admissible.
   [Moving-cut source comparison](../results/EX-GC159/moving_cut_source_comparison.md) computes the explicit cut response and shows that equal curvature loads can produce unequal entropy responses within one Hamiltonian.
   [Two radial curvature modes](../results/EX-GC159/spatial_curvature_response.md) distinguishes sources across radial bands. Equal loads within the outer band still produce distinct cut entropies.
   [Matched-stress benchmark](../results/EX-GC159/matched_stress_benchmark.md) gives equal first-order ball entropy for two smooth preparations with identical stress and a quadratic difference at fixed finite regulator.
   [Quadratic amplitude test](../results/EX-GC159/quadratic_amplitude_test.md) finds a phase-dependent energy response with opposite signs in the two F modes.
   [Counted gap response](../results/EX-GC159/counted_gap_response.md) gives unit clock response for fixed proper gaps and derives the stress condition for complete rest systems.
   [Discrete stress cancellation](../results/EX-GC159/discrete_stress_cancellation.md) checks the static stencil, archived single knots, bound pair, binding difference and boundary terms.
   [Stress and entanglement equilibrium](../results/EX-GC159/stress_entanglement_equilibrium.md) derives the fixed-volume area kernel and checks transverse stress response using GC127.
   [Entropy and curvature normalization](../results/EX-GC159/entropy_curvature_normalization.md) compares the matched GC120 and GC127 spectrum, including raw and stress controls.
   [GC159-P proposed investigation](EX-GC159P_plan.md) tests whether proper event density, the event distribution and intrinsic geometry explain the uniform response. [P1 audit](../results/EX-GC159/uniform_response_audit.md) complete. [P2a paired geometry diagnostic](../results/EX-GC159/paired_relaxation.md) complete under separate approval (0.0216 of 0.10 local core-h). [P2b numerical pilot](../results/EX-GC159/numerical_geodesic_pilot.md) complete (0.164 of 0.50 local core-h). [P2c sensitivity](../results/EX-GC159/uniform_sensitivity.md) complete, single-probe gate failed (~1.47 of 2 core-h). [P2d](../results/EX-GC159/P2d/README.md) multi-size uniform test complete. [P3 paired archive analysis](../results/EX-GC159/P3/README.md) complete. [P4 mixed responses](../results/EX-GC159/P4/README.md) complete. [P5 spatial averaging and gaps](../results/EX-GC159/P5/README.md) complete. [P6 volume-counting audit](../results/EX-GC159/P6/README.md) complete. [P7 equal-event construction](../results/EX-GC159/P7/README.md) complete. [P8 shared transport](../results/EX-GC159/P8/README.md) complete. [P9 vacuum relaxation](../results/EX-GC159/P9/README.md) complete. [P10 local probes](../results/EX-GC159/P10/README.md) complete. [P11 matter feedback](../results/EX-GC159/P11/README.md) complete. [P12 rest response](../results/EX-GC159/P12/README.md) complete. [P13 finite size](../results/EX-GC159/P13/README.md) complete. [P14 counting limits](../results/EX-GC159/P14/README.md) complete. [P15 induced vacuum](../results/EX-GC159/P15/README.md) complete. [P16 resolved profiles and stationarity](../results/EX-GC159/P16/README.md) complete. [P17 static continuation](../results/EX-GC159/P17/README.md) complete. [P18 matter stress balance](../results/EX-GC159/P18/README.md) complete. [P19 mass and geometry](../results/EX-GC159/P19/README.md) complete. Wider P2 remains proposed.
4. **Numerics** (if any): handed to the assigned owner with a handoff note; PI go-ahead and cap first.

## Forbidden inputs (apply to every rule tested here)

The rule being tested must not contain, directly or in disguise:

- the Einstein equation, or any of its components or constraints (Hamiltonian, momentum, G_ab = 8πG T_ab);
- an entropy-maximisation or entropy-stationarity condition, or a fixed-volume variational condition on entanglement;
- a Lagrange multiplier, penalty or acceptance rule whose effect is to impose either of the above;
- a value of G, or of the entanglement density η, put in by hand (G must come out, as in GC119/120).

If the audit finds that a candidate rule needs any of these to work, record that as the result.

## Two kinds of entropy (keep them apart)

- **Entanglement entropy** S_ent = -Tr ρ_A ln ρ_A of the reduced quantum state of a region. This is what Jacobson's
  hypothesis and GC120 are about.
- **Configuration-count entropy** S_count = ln (number of discrete configurations, or of rule histories, compatible
  with a macrostate). A statistical count; not a quantum quantity.

Every quantity in this study is labelled with which one it is. A result about one is never reported as a result about
the other unless a derivation connecting them is written down and checked. (Protocol: "a graph cut or classical
correlation is not automatically quantum entanglement.")

## Success criteria (analytical criteria specified before any model)

Status: PI approved the criteria and analytical budget (2026-12-19: “the criteria and budget look good”).
The scientific criteria below are fixed for the first candidate;
record any amendment and rationale before inspecting its outcomes.

1. **Admissibility.** State the rule, state space, quantum evolution or state preparation, geometry
   readout, physical subsystem and volume measure. Audit all inputs against the forbidden list.
   Reject a candidate that encodes the target via a weight, initialization, boundary condition,
   fitted normalization or output selection. Compute G and eta independently if accessible.
2. **Stationarity from the rule.** Obtain a state/ensemble selected by the rule without optimizing
   entanglement. Compare independent admissible first variations of physical S_ent at fixed
   local spatial volume around that state. Require the linear residual to vanish analytically
   or tend to zero under controlled refinement within independently estimated errors. Test both
   signs of perturbations, multiple centers, radii and local timelike directions. Show the result
   is nontrivial with nonzero geometric and matter contributions under controlled perturbations.
   Report directions excluded by the dynamics and why. A zero gradient caused by a frozen
   geometry, constant entropy, averaging unrelated states or postselection is insufficient.
3. **Stability.** Report the constrained second variation on physical perturbations (negative
   semidefinite for an entropy maximum, with gauge zero modes identified), and separately test
   evolution of small perturbations. Bounded perturbations support linear stability; attraction
   requires a specified relaxation/coarse-graining mechanism and measured decay. Unitary
   recurrence or neutral modes do not establish attraction. Stationarity alone earns no stability pass.
4. **Geometry response.** After evolution, compare the local energy constraint with the independently
   read geometry: (G_ab + Lambda g_ab) u^a u^b = 8 pi G T_ab u^a u^b, in consistent units and
   relative to a stated reference. Determine G from a separate response measurement of the same
   rule; never fit it to this test. Handle Lambda by a separately stated reference/subtraction.
   Check multiple source strengths, orientations and observers, with conservation and scale
   separation. If G or the geometry is not independently measurable, mark this inconclusive.
   This constraint alone does not establish full Einstein evolution.
5. **Controls.** Compare a local or non-entangling rule and a nonlocal entangler without responsive
   geometry. Test a relabelling and a zero-source reference. An imposed-equilibrium calculation
   may be used only as a labelled scoring oracle, never as a candidate or evidence of emergence.
   Compare S_count separately; no substitution for S_ent. Evaluate all controls with the same
   readout and error estimates.
6. **Stop / negative.** Stop the mechanism claim if a forbidden input is needed, if no positive
   physical reduced state or local volume readout exists, if stationarity fails under admissible
   perturbations, or if the geometry response has the wrong sign/scaling or depends on a preferred
   frame. Report which test failed. A null or inconclusive result is acceptable. A successful toy
   model remains exploratory and requires a separately approved confirmatory design.

For any future numerical phase, preregister the perturbation set, volume tolerance, refinement
window, error budget and quantitative thresholds before running. No numerical model is authorized
by this analytical handoff or the PI's approval of the 0 core-hour analytical budget. See the [audit](../results/EX-GC159/assumptions_audit.md).
