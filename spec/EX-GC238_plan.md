# EX-GC238 — Stationary action and responsive vacuum connections

2026-12-30 · Codex · EXPLORATORY · Richard requested GC238 · 1 core-hour serial cap.

## Prior-work check
- Question — Can conservative variation of existing link strengths or exchange of neighbors respond to localized energy in GC237?
- Searches run — python tools/build_catalog.py --search for graphity, dynamical graph, rewiring, least action, relational hopping, paired relaxation, edge weights and link dynamics. Also searched reports, docs, spec and archive for graphity, rewiring and least action.
- [GC32C](../results/EX-GC32C/EX-GC32C_note.md) found clustered vacuum minima. [GC33A](../results/EX-GC33A/EX-GC33A_note.md) showed positive free links can collapse. [GC186](../results/EX-GC186/EX-GC186_note.md) found counting insufficient. [GC188](../results/EX-GC188/EX-GC188_note.md) found flip rules blind to sources or sensitive to offsets. [GC159](../results/EX-GC159/relational_hopping_analysis.md) correlated graph and matter without general entropy stationarity. P13 found concentration under minimization. GC237 detected scattering on a fixed graph.
- New — real-time backreaction of GC237 fields on constrained continuous weights, matched energy preparations, and a discrete switching test using the same Hamiltonian. Existing data supply the generator but no adaptive trajectories. Discovery, run. Distinguish generic energy coupling from sensitivity to contact differences. Keep static topology preference distinct from dynamics.

## Before computation

Use the eight GC237 graphs and central sites. Take the canonical complex field action and add unit-inertia link coordinates q with momenta p, weights (1+q)/mean degree and Hooke potential K sum(q squared)/2. K=1 primary, .25 and 4 sensitivity. Compare fixed weighted degree at every site (unsigned incidence nullspace) with fixed total weight only and frozen weights. No initial displacement or link velocity. No forced source term or damping. Existing nonuniform site energies and g=8 retained. Check positive weights at all sampled steps. Study a transient around supplied wiring, not pregeometry.

Compare aligned control, GC237 one-site +1 radian, equal total excess energy on two adjacent sites as opposite phases and as opposite density changes (same total norm). Second site nearest geometric neighbor among contacts. Compare initial link force, source-minus-control RMS and maximum displacement at .35, 1.5 and 3, link energy, norm and total energy, reversibility and convergence. Determine whether the adjusted links change the instantaneous evolution of a separate weak localized probe via the off-diagonal generator column at the source. Subtract control link response. This is a local operator test, not a travel-time claim.

Enumerate valid degree-preserving two-edge switches incident on the disturbed site(s) at launch. Preserve simple connected graph, no new geometric preference. Compare frozen field energies without a switching penalty. Predict zero launch force under local budgets and no gain by switching for a single changed site. A two-site change may distinguish individual contacts even at identical energy. Test whether any preferred switch occurs. A static preference does not specify a switching rate.

Report graph ranges and medians. Require signals above numerical error and paired controls, compare halved step and time reversal on seed 0. If topology preference appears, report dependence on sign and placement. No claim of gravitational coupling from nonzero response alone.
