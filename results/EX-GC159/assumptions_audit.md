# EX-GC159 assumptions audit (EXPLORATORY, SKELETON)

CVM, our construction. Owner: ChatGPT / Codex (analytical phase). Plan: [`spec/EX-GC159_plan.md`](../../spec/EX-GC159_plan.md).
Status: **skeleton; to be filled in by the owner.** The rows below are the starting list of items to audit, not
findings. Add, split or remove rows as the audit requires, and say why in the change log at the end.

Column key:
- **Source:** where the assumption enters (Jacobson 2016 = arXiv:1505.04753; GC119/GC120 = this repo).
- **Entropy kind:** E = quantum entanglement entropy, C = configuration-count entropy, - = neither.
- **Status in a discrete rule:** *derived* (must follow from the rule), *assumed* (may be put in, stated openly),
  *forbidden* (see the plan's forbidden inputs), or *open*.

## A. Jacobson's maximal vacuum entanglement argument

| # | Assumption (to audit) | Source | Entropy kind | Status in a discrete rule | Notes |
|---|---|---|---|---|---|
| A1 | The vacuum state is a quantum state with a well-defined reduced state ρ for a small ball | Jacobson 2016 | E | open | |
| A2 | The ball's entanglement entropy has a UV area term η A with η universal (state- and position-independent) | Jacobson 2016 | E | open | GC120 supplies η = 1/4G for the CVM vacuum |
| A3 | The comparison is made at fixed ball volume (what "volume" means discretely: event count, cell count, other) | Jacobson 2016 | - | open | |
| A4 | Hypothesis itself: δS_ent = 0 at fixed volume in vacuum (maximal vacuum entanglement) | Jacobson 2016 | E | **forbidden as an input**; derived or not | The question of this study |
| A5 | First law of entanglement for the IR part: δS_IR = δ⟨K⟩ / T with the modular Hamiltonian K of a conformal ball | Jacobson 2016 | E | open | |
| A6 | Small balls in a maximally symmetric reference space, with a conformal Killing vector | Jacobson 2016 | - | open | |
| A7 | Non-conformal matter: the extra scalar term in δ⟨K⟩ and how it is handled | Jacobson 2016 | E | open | |
| A8 | Local Lorentz symmetry / a light cone at the scale of the ball | Jacobson 2016 | - | open | |
| A9 | Separation of scales: lattice spacing << ball size << curvature radius | Jacobson 2016 | - | open | |
| A10 | Stationarity (first-order variation) vs a true maximum (second order): which one is claimed | Jacobson 2016 | E | open | Links to "stable" in the success criteria |

## B. GC119 / GC120 (CVM entropy-area result)

| # | Assumption (to audit) | Source | Entropy kind | Status in a discrete rule | Notes |
|---|---|---|---|---|---|
| B1 | Gaussian (free) counted fields; vacuum entanglement from correlation matrices | GC120 | E | open | |
| B2 | Planar cut (not a ball); infinite / periodic transverse directions | GC120 | E | open | Jacobson needs balls |
| B3 | Regulator design (M6, M4ln, both) and the continuum limit μ -> 0 | GC119/GC120 | E | open | M6 carries a lattice m⁴ ln m² term |
| B4 | Induced 1/G from vacuum stiffness equals S/A x 4 only in the continuum limit | GC120 | E | open | |
| B5 | Fixed regular lattice background (no dynamical geometry) | GC120 | - | open | |
| B6 | Static (Euclidean / equal-time) vacuum; no time-dependent state | GC120 | E | open | |

## C. The rule to be tested (nonlocal rule on discrete event relationships)

| # | Assumption (to audit) | Source | Entropy kind | Status in a discrete rule | Notes |
|---|---|---|---|---|---|
| C1 | What the discrete events and relations are (state space of the rule) | this study | - | open | |
| C2 | What "nonlocal" means for the rule, and how causality / a light cone survives it | this study | - | open | |
| C3 | Whether the rule acts on a quantum state (amplitudes) or on classical configurations | this study | E / C | open | Decides which entropy the rule can change |
| C4 | How a fixed volume is held fixed without a forbidden Lagrange multiplier | this study | - | open | See forbidden inputs |
| C5 | How geometry (metric, curvature) is read from the rule's output | this study | - | open | Needed for the Einstein-constraint check |
| C6 | Which Einstein constraint is the target (e.g. Hamiltonian constraint on a ball, full G_ab = 8πG T_ab) | this study | - | open | |

## D. Forbidden-input check

For each candidate rule, confirm none of these appears, directly or in disguise (see the plan):

- [ ] Einstein equation or any of its constraints
- [ ] Entropy maximisation / stationarity condition, or a fixed-volume variational condition on entanglement
- [ ] A multiplier, penalty or acceptance rule that imposes either of the above
- [ ] G or η put in by hand

## E. Entropy bookkeeping

Every entropy quantity introduced in this study is listed here with its kind (E or C) and definition. A step that
moves from one kind to the other must cite the derivation that connects them.

| Symbol | Kind | Definition | Where used |
|---|---|---|---|
| | | | |

## Change log

- 2026-12-19: skeleton created by Claude (no analysis done).
