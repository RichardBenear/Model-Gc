# Model Gc — a conserved-G reaction–diffusion model of particles with long-range gravity

**PI:** Richard Benear. **AI collaborators:** Claude, ChatGPT / Codex (roles per `RESEARCH_PROTOCOL.md`).
Branched on 2026-11-18 from the Model G hypergraph study ([RichardBenear/ModelG](https://github.com/RichardBenear/ModelG)).

## Start here
1. [`RESEARCH_ROADMAP.md`](RESEARCH_ROADMAP.md): one page on the goal, what is settled, what is ruled out, what is
   open and what was deferred.
2. [`RESEARCH_CATALOG.csv`](RESEARCH_CATALOG.csv): one row per study record (EX-GC01 to the latest), with question,
   finding, status, tags and links. Search it with `python tools/build_catalog.py --search <terms>`, or open it in
   Excel. It is generated from the notes; corrections go in `catalog/annotations.csv`.
3. [`CVM_research_status.md`](CVM_research_status.md): findings organised by scientific question.
4. [`AGENTS.md`](AGENTS.md): the rules every AI follows here, including the prior-work check before proposing a run.

## Why this programme exists
Paul LaViolette's Model G (Subquantum Kinetics) forms stable particle-like dissipative structures. But in the ModelG
study we found that, as written, a stationary Model G particle has **zero net G**: the ether makes and destroys G
everywhere (−qG + gX), and it rebalances the particle's consumption, so the identity (q − gp)∫φ_G = 0 holds and the G
field is screened (it falls off exponentially). That gives no long-range gravity (EX002–EX007, summaries in
`docs/lineage/`).

**Model Gc** ("c" for *conserved G*) is our own construction, not LaViolette's. It changes one thing structurally:
**G has no source or loss in the ether**. G is supplied only from far away (a fixed G∞ background) and is consumed only
inside particle cores. Conservation then forces an unscreened field G = G∞ − S/(4π D_G r), where S is the particle's
consumption rate (written M in the earlier notes). Particles drift toward lower G, so two particles attract with an inverse-square law.

## Model (Gc1, gravity only)
```
X_t = ∇²X + A − (1+B)X + X²Y + c_x·k·G·W
Y_t = 12∇²Y + B·X − X²Y + c_y·k·G·W
W_t = 0.1∇²W − W + Y·W² − W³            (core-only species: W = 0 is the ether state)
G_t = ∇²G − k·G·W,   G → G∞ far away       (no ether source or loss)
```
A = 140/9, B = 29, G∞ = 1. (c_x, c_y) = (1, 0) is "G feeds X"; (0, 1) is "G feeds Y". The X/Y pair is a Brusselator
(the same autocatalytic X–Y loop as Model G), and W marks the particle core. **Gc2** adds a conserved signed charge C
(EX010). The full definition is in `spec/MODEL_Gc.md`.

## Programme overview (lines of work)
The full account is the exploration history **[`paper/Exploration_History_v0.8.md`](paper/Exploration_History_v0.8.md)**
(draft through EX-GC121 plus the EX-GC122 design and Stage 1a, revised after Codex's
[review](review/Model_Gc_white_paper_v0.8_codex_review.md)). Earlier editions are kept in `archive/paper/`: v0.5 (frozen
2026-11-24, through EX-GC35O), v0.4 (frozen, through EX-GC26) and v0.3 (frozen, through EX-GC25); v0.6 and v0.7 are
drafts through GC69 and GC83. Everything except MG195 is EXPLORATORY and supports no claim on its own. Current state and next
steps are in `RESEARCH_ROADMAP.md`.

The exploration history was called the "white paper" up to 2026-12-06. All editions were renamed from
`paper/Model_Gc_white_paper_v0.x.md` to `paper/Exploration_History_v0.x.md`; review files in `review/` keep their
original names. A paper on the Counted-Vacuum Model (CVM) is planned in a separate repo, `cvm-induced-gravity`.

The goal throughout is the **mechanism** of gravity: what discrete rules make matter "curve spacetime". The work moved
from Model Gc's reaction–diffusion particles to lattice field configurations, a shared lattice geometry, gravity as
event counting, and most recently the **Counted-Vacuum Model (CVM)**, in which gravity's dynamics are induced by the
vacuum of counted lattice matter. All of these are our construction.

| Line of work | Studies | Where it stands |
|---|---|---|
| Gravitational sourcing | EX008–EX010, **MG195** (confirmatory, PI CLOSED), EX-GC09 | 1/r field and an inverse-square **drift** law (v ∝ 1/d²; P1, P2 SUPPORTED, P3 UNRESOLVED, C2 PASS). Survives as tokens on a 3D lattice. Not shown: acceleration (a ∝ 1/d²). |
| Equivalence principle | EX-GC01–04, EX-GC16 | Non-universal in Gc1 (type and binding). A recoil rule gives a universal response per unit of *imposed* inertia in the weak regime. |
| Spin-like topology | EX-GC05–15 | A degree-1 lattice knot is stable, keeps its degree, has the 360°/720° loop classes and the classical exchange signature, and can carry a Gc particle that sources 1/r. Not quantum spin. |
| Inertia and the rest frame | EX-GC17–25 | Absorbing G from a medium at rest gives drag, not inertia; net-absorption gravity defines a rest frame. Energy-coupled kinks fall alike and coast (1+1 D). |
| Self-gravitating knot (reference model) | EX-GC26A–F | Skyrmion with its own Nordström scalar gravity: inertial mass = rest energy, binding energy gravitates, two knots attract ~1/d² at 0.90–0.96 of Newtonian. Coupling chosen, scalar gravity does not bend light. |
| One shared lattice geometry | EX-GC27–35 | Lapse, shift and Regge edge lengths on one lattice: GR's static field exactly, γ = 1 from two stated rules, gravitomagnetism; staggered Y1 passes the linear benchmarks. Geometry and actions imposed. |
| Gravity as event counting | EX-GC36–83 | Clocks as one-site events and signals as two-site coincidences give light bending ×2.04; a declared Dirac-matter model recovers its input G; a momentum-sourced shift (λ = 4 imposed) gives near-GR moving-pair forces and spin precession within ~1%. |
| Counted vacuum (CVM) | EX-GC84–121 | With no gravity action put in, the vacuum of counted lattice matter gives an attractive lapse stiffness and kernel-forecast forces (two knots 1/d²). With spinor Pauli–Villars matter the two-derivative tensor coefficients are close to linearised GR (one G 0.245–0.250, derivative speeds 0.98–1.00), but a lattice uniform tensor term still dominates the raw response at small q. The induced 1/G matches the PV-weighted entanglement per area; the covariant Λ sits in the volume direction. The metric is still a prescribed field on a labelled lattice. |
| Rates from cell counts | EX-GC122 | Design: a local rate cannot be a free count (screened), so it must come from sums over unlabelled cell complexes; test in 2+1 D causal triangulations (mass = missing cells, deficit 8πGM). Stage 1a: the CDT engine passes its validity gates but does not yet reproduce the published benchmarks; a re-benchmark at the published settings comes next. |
| CVM tensor sector, constraints, dynamics | EX-GC123–135 | Ghost-free spin-2 below the regulator threshold; one G; light-speed waves at real frequency; growing constraint modes at finite spacing. |
| Random (Poisson–Delaunay) substrate | EX-GC133, 136–146 | No extensive graviton-mass term (GC133D/E, GC137), coordinate relabelling invariance (GC141), continuum one-loop response in 2+1D (GC140); everpresent Λ amplitude ~100× too large. |
| Scale and convergence | EX-GC147–158 | Earlier wrong-sign 4D responses were coarse fields plus an odd-in-mass artefact; resolved fields converge to the continuum. |
| Analytical programme and refinements | EX-GC159–163 | Mass, stress and entanglement screens (GC159, Codex); torsion shows no route to mass, paused (GC160); uniform-shear refinements (GC163). |

What comes next is in [`RESEARCH_ROADMAP.md`](RESEARCH_ROADMAP.md).

Studies EX008–EX010 and MG195 were run in the ModelG repository and copied here with their code and records (see
`docs/PROVENANCE.md`). Several studies were designed and run by ChatGPT / Codex and reviewed by Claude (for example
EX-GC22–24A, parts of EX-GC26, 34 and 35); the rest by Claude. Codex reviews are in `review/`. Some long runs used the
PI's PC.

## Layout
- `paper/`: the exploration history (current draft v0.8; earlier editions v0.1–v0.7 are in `archive/paper/`, v0.3–v0.5
  frozen). `paper/figures/`: all PNG figures.
- `spec/`: model definition, study plans and frozen specifications. `GATES.md`: registered criteria and outcomes.
- `RESEARCH_ROADMAP.md`: current state and priorities. `RESEARCH_CATALOG.csv` (built by `tools/build_catalog.py` from
  the notes plus `catalog/`): the searchable study index. `explore/LOG.md`: pre-run entries from 2026-12-22.
- `archive/`: frozen records kept for history: the handoff and exploratory log up to 2026-12-21 (no GC161-163 log rows), the stage log
  (through GC26), the 2026-11-19 status summary and superseded exploration-history drafts.
- `src/`: solvers and study scripts. `tests/`: regression tests. `results/`: committed records and a
  note per study. `review/`: reviews by the other AI (studies and white-paper editions).
- `docs/`: physics mapping, design notes (route 3, soliton particle, GC34–36 designs), `PROVENANCE.md` (what was
  copied from ModelG, with SHA-256), and `docs/lineage/`, notes from the ModelG studies that motivated Gc.
