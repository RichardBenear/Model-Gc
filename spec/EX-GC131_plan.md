# EX-GC131 plan — does the frame-rotation cost vanish as masses shrink relative to the lattice?

2026-12-09 | EXPLORATORY | Claude | PI go-ahead 15:53 UTC ("go ahead and close 130 and continue to next step"); default exploratory cap **2 core-h**, cloud. Estimated **~0.6 core-h**. Forecasts frozen with this commit, before any run. CVM, our construction.

## Summary first

GC130 found that local rotations of a free frame *lower* the counted spinor vacuum's cost by 21–22% of a tensor wave. A post hoc check traced this to a mass term for the right-index ("taste") connection.

- Per flavour the term is about −0.04 per a². The Pauli–Villars (PV) sum cancels 99.7% of it.
- In the continuum, a local right-index rotation is an exact symmetry of the spinor-coupled operator, so the term must vanish there. It can survive on the lattice because the right index is built from cochain degrees, not a true internal index.
- **So the decisive question is whether the term shrinks relative to gravity as the masses shrink relative to the lattice** (the GC124 test for the graviton-mass artefact). If it does, the frame becomes free in the continuum limit. If it does not, the construction itself has to change.

**Why not link transporters first (GC130's suggested next step)?** On the Dirac–Kähler lattice the right index is not a lattice index. S = M^½ couples neighbouring cells, so the operator is not nearest-neighbour, and a local right-index rotation is not a lattice symmetry. A link transporter on that index is therefore not defined without a new fermion discretisation (explicit spinor index). That is a larger build. This scaling screen, which takes minutes, decides whether it is needed.

## Method

- **Cost.** We compute the uniform cost of a constant right-index connection: V = Cmat(w) with w[z] = a J in the zx and xy planes, placed as in GC129/130, on the flat vacuum. The connection is a = 0.01 s, and the cost uses a symmetric second difference ±a. Bloch momenta are on the mapped grid (a_map = 0.9) in all four directions, as in GC124, and this gives K_A per a².
- **Design.** GC118 design A with every mass multiplied by s, for s = 1, 1/√2, 1/2 and 1/4. Each s is run at two box sizes: L = 20/24, 24/28, 28/32 and 40/48.
- **Yardstick.** GC124's tensor stiffness F0(s) for the same design: 3.096e-4, 1.518e-4 and 7.527e-5. For s = 1/4 we use F0(1/2)/4; GC124 found F0/s² constant to 3%.
- **Readout.** ρ(s) = K_A(s)/F0(s), and r(s) = ρ(s)/ρ(1). The planar GC130 ratio then becomes R(s) ≈ R_130 × r(s).
- **Resolution.** An s value counts as resolved if K_A changes ≤ 2% between its two boxes.

## Forecasts (frozen)

| | Pass if | Confidence |
|---|---|---|
| F1 | **lattice term, shrinks:** at s = 1/2 (resolved), \|r\| ≤ 0.5 in both planes, i.e. a falloff of at least s¹ relative to gravity | moderate |
| F2 | sign stays negative at every resolved s | moderate |

- **Reasoning for F1.** With exact continuum symmetry, a mass term for the connection can carry no m² ln m² piece. After STr M⁰ = STr M² = STr M⁴ = 0, the leading survivor is O(m⁴ a² ln m), so K_A ∝ s⁴ and r ∝ s². GC124's graviton-mass artefact fell more slowly than naive counting (slope 0.54 instead of 1), so the bound is loose (slope ≥ 1).
- **Reported, not scored:** the slopes, r(1/4), the per-flavour K_A, and the s = 1, L 24 value against GC130's planar-grid post hoc value (−1.27e-4 zx, −1.34e-4 xy). That last comparison uses a different z grid, so only rough agreement is expected.

## Reading

- **F1 passes:** the frame-rotation cost is a lattice artefact that dies in the continuum limit, like the raw graviton mass (GC124). The free frame is then pure gauge in the limit, and GC130's "frame = cell shape up to rotation" reading holds there. The open item is a lattice construction where it holds at finite spacing.
- **F1 fails (r stays near 1):** the term survives relative to gravity, so this taste-from-cochains construction cannot carry a free frame. Next is an explicit-spinor lattice fermion with Spin(4) link transporters, which makes local frame rotations exact.

## Recompute

The eigenvalue route (W from the eigenvalues of iA) is run against the slogdet route for s = 1, L 20, and must agree to ≤ 1e-6 relative on the PV-summed K_A. The scoring is re-summed from the raw per-flavour records.

## Records

`src/exgc131.py` (driver and scorer, committed before the run), `results/EX-GC131/records/`, `EX-GC131_results.json`, `EX-GC131_recompute.json`, note `EX-GC131_note.md`.
