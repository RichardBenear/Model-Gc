# EX-GC159 plan: can a nonlocal rule on discrete events produce fixed-volume entanglement stationarity? (EXPLORATORY)

CVM, our construction. Status: **SKELETON, analytical phase only. No model, no code, no compute.**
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
3. **Minimal discrete model**: proposed only after stages 1-2 are on `main`. Needs its own entry in `explore/LOG.md`.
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

## Success criteria (to be filled in by the PI and ChatGPT / Codex before any model is written)

Frozen status: **NOT YET FROZEN.**

- What counts as "stationarity follows from the rule":
- What counts as "stable":
- What counts as "satisfies the appropriate Einstein constraint", and which constraint:
- Controls / null rules (e.g. a local rule, a rule with stationarity inserted by hand):
- What result would stop the study (clean negative):
