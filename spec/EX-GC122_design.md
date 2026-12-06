# EX-GC122 design (paper) — what "local rates from cell counts" requires

2026-12-06 | EXPLORATORY, paper design, no compute | Claude | Richard: "close 121 and go ahead with what you think should be the next step" (00:42 UTC). CVM, our construction.

## Question

GC108–121 explain gravity's *dynamics* in the CVM:
- the counted matter vacuum induces Einstein's action with one G;
- that G equals the vacuum's entanglement per unit area;
- Λ drops out if each cell is a fixed unit of proper 4-volume (number = volume).

What they still assume is the field being curved: the local rate N(x) and the other metric components on a fixed, labelled hypercubic lattice. Step 3 asks whether the rates can instead be **read from counts of cells**, so that nothing is assumed beyond matter, cells and counting. This note works out what that requires before any engine is built.

## Finding 1 — a rate cannot be a free local count (it would be screened)

Suppose the local rate is a local count variable. An example is the fraction f of each cell's fixed 4-volume that is "timelike", or the local mix of two cell shapes, as with CDT's (4,1) and (3,2) simplices. Coarse-graining a sum over the cell choices then gives the collective rate a **local entropic potential**: −ln(number of microstates) is about n[f ln f + (1−f) ln(1−f)] for n cells. Its curvature is about 4 per cell at f = ½.

The vacuum supplies only a gradient stiffness K for the rate. That is K ≈ 5 per cell for a single Dirac–Kähler sea (GC90), and about 1e-4 for the PV-balanced designs (GC118–119). The rate therefore gets a mass m_N² of about 2/K to 4/K, depending on normalisation (with δN of the same order as δf). The screening length 1/m_N is then about 1–1.6 lattice spacings for K ≈ 5, and under 0.01 spacings for K ≈ 1e-4. **Gravity would be a contact force.**

Long-range gravity therefore requires the rate to be a **gauge (relabelling) direction**, not a physical local degree of freedom. That is exactly the status of the lapse in GR, where it is a constraint and not a dynamical field. On a counted substrate it means the sum must run over **unlabelled** configurations, as in CDT ("no coordinate redundancies") and causal sets. Then shifting which cells are called "time" changes nothing, and the would-be mass term is forbidden.

The CVM's fixed labelled lattice is a mild case of the same problem. Its non-covariant artefacts include the lattice TT graviton mass of GC119/121. It also matches GC37D, where independently chosen local coincidences pumped energy.

## Finding 2 — with number = volume and proper-time slicing, clocks don't slow locally; cells flow

CDT's slicing counts proper time, so the lapse is 1 everywhere by construction. Schwarzschild can be written in exactly that form, in Painlevé–Gullstrand (PG) coordinates:

ds² = −dt² + (dr + v dt)² + r² dΩ², with v = √(2GM/r).

- The lapse is 1 and the spatial slices are flat. In Cartesian coordinates det g = −1, so PG is **unimodular**, the number = volume gauge of GC121.
- All the gravity is in the shift: space "flows" toward the mass at the Newtonian escape speed (the "river" picture).
- A static observer's clock runs slow only because it must hold its position against that flow.

Read through counting: in a counts-only substrate with fixed cell volume, "mass slows clocks" becomes **"mass makes the cell order flow inward"**. That ties directly to Model Gc's starting picture of gravity as a sink flow (GC000a) and to the shift studies (GC52–55).

The flow is not a conserved sink: ∇·v ∝ r^(−3/2) ≠ 0. Cells would have to be re-ordered or re-identified throughout the region, not just absorbed at the mass. That is an open point, not a result.

## Finding 3 — the smallest decisive test: in 2+1 dimensions, mass is literally missing cells

In 2+1 gravity, a point mass M makes a conical deficit δ = 8πGM around its worldline. In an equilateral triangulation of the spatial slices, the deficit is 2π − (number of triangles meeting at the particle) × π/3. So "mass curves space" becomes "mass removes cells around itself", which is a pure count.

2+1 gravity has no Newtonian force and no gravitons, so this tests only the counting link (mass ↔ deficit, with the induced G). It is still the cleanest place to ask whether matter changes cell counts by the amount the induced G predicts.

**Stage 1 (engine and control).** 2+1 causal triangulations: standard moves, fixed total count (number = volume), periodic time. Weight: the 3D Regge action at a chosen G. Add a heavy particle worldline coupled through its proper length. Forecast ⟨deficit⟩ = 8πGM. This control validates the machinery. Coding about 1–2 sessions; compute well under 1 core-h.

**Stage 2 (the real test).** Same ensemble, but **no bare gravity action**. The weight is only the counted-matter vacuum: PV-balanced fermions on the simplicial complex (Dirac–Kähler cochains live natively on simplices), with weights from the STr conditions of GC118–119.
- First predict G from the flat-space stiffness of the same fermions on the same complex.
- Then forecast ⟨deficit⟩ = 8πG_ind M.

Pass: mass removes cells around itself by the induced-G amount, with no geometry assumed. This is the real cost: fermion determinants on configurations with a few thousand simplices need low-rank updates or a stochastic estimator. It is feasible on the PI's PC, but is a multi-day build. The budget will be estimated from Stage 1 timings.

**Risk.** Without a bare action, the ensemble may sit in a degenerate (crumpled or branched-polymer) phase, as Euclidean dynamical triangulations do. CDT's causal slicing is the known cure, and the PV matter's induced 1/G has to be large enough in lattice units to land in an extended phase. With the GC118–119 PV masses, 1/(16πG) ≈ 4e-4 per cell, which is very weak stiffness. It may need more species or PV masses nearer the cutoff. That is the Sakharov relation N_species·M_PV² ~ M_Planck². Stage 2 will measure this directly.

## Alternatives considered

- **Full 3+1 causal triangulations with counted matter.** This is the eventual goal, since it has Newtonian force, waves and the flow picture, but it is weeks of engineering. Do it after 2+1 shows the counting link works.
- **Rates as free local event-budget variables** (the GC37 idea). Finding 1 rules this out: screened at the lattice scale.
- **Consolidation first.** White paper v0.7 covers only through GC83, so GC84–121 (38 studies, including the GC119→121 correction) are not yet written up or reviewed externally. A v0.8 synthesis with a Codex review would protect the base before the new engine.

## Recommendation

1. Start Stage 1 (2+1 causal triangulations with a Regge control and a massive worldline) under the default 2 core-h cap. It needs a plan with frozen forecasts before any run.
2. In parallel, or just before, draft white paper v0.8 covering GC84–121 for Codex review.
