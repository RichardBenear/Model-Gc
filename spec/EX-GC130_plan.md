# EX-GC130 plan — where the frame comes from: a free frame and a free connection in the counted spinor vacuum

2026-12-09 | EXPLORATORY | Claude | **Plan only, not run.** Needs the PI's go-ahead and a compute cap (requested **5.5 core-h, cloud**, in-run stop 5.2). Forecasts below are frozen with this commit. Stage 0 (desk checks, seconds) is done and committed. CVM, our construction.

## Summary first

GC129 gave the ghost-free spinor vacuum a full nonlinear definition, but its frame (vierbein) is **computed** from an imposed cell metric, e = g^½. So the geometry is still put in by hand. This study makes the frame, and then the connection, **free variables on each cell with no stiffness of their own**, and asks what the counted vacuum alone does with them.

A cell frame has 16 numbers: 10 of them fix the metric g = eᵀe, and 6 are a local rotation. A connection has 24 numbers per point: the torsion-free (Levi-Civita) value plus 24 components of contorsion. There are two parts:

- **Part A, free frame (6 rotation directions).** Forecast: local rotations of the frame cost nothing (to lattice accuracy), at small and large amplitude and on a curved background. If so, the vacuum sees the frame only through g = eᵀe, and the frame needs no data beyond the cell's shape: a cell's own edge vectors give a frame up to rotation. That is the "metric comes from the frame" statement in testable form.
- **Part B, free connection (contorsion).** The coordinator's first forecast was that the vacuum selects the torsion-free connection. Stage 0 shows that is **only partly** possible: spinor-coupled fermions feel only the **axial** (totally antisymmetric) part of contorsion, 4 of 24 components. The other 20 drop out of the operator exactly (checked to 3e-16). So the vacuum can pin at most the axial part. Forecast: it does, with a positive, short-range (contact) cost, close to the continuum Pauli–Villars (PV) value K_T = 0.0287. The other 20 components are invisible to every field in this vacuum, so they carry no physics here.

If both parts pass, the substrate needs a frame per cell defined only up to rotation (equivalently, cell shapes) and no separate connection. That answers "where the frame comes from" as far as the vacuum can: from cell shape, with the rotational part and the invisible torsion left as pure bookkeeping.

## What Stage 0 established (committed, `src/exgc130_stage0.py`, `results/EX-GC130/EX-GC130_stage0.json`)

1. **Only axial torsion couples.** With the left (spinor) Clifford actions L^a of `exgc116.clifford`, a general contorsion term ¼ K_abc L^a L^b L^c has an anti-Hermitian part that depends only on the totally antisymmetric part of K. For 20 random K, the vector plus tensor parts give at most **3.3e-16**; the axial part gives O(1). So the counted operator (which is anti-Hermitian by construction, D = A − A† + m) contains contorsion only as b_d L^d L^5, with L^5 = L¹L²L³L⁴ (Hermitian, squares to 1, commutes with every right action R). This is the lattice form of the known continuum result that Dirac fields couple only to axial torsion.
2. **Continuum forecast for the axial-torsion cost.** For a uniform b, the spectrum is λ² = p∥² + (|p⊥| ± |b|)². Expanding to b² and summing design A's six flavours with their PV weights (STr M⁰ = STr M² = STr M⁴ = 0) gives a finite cost W = ½ K_T b² per unit volume:
   - K_T = 4 × Σ c_i m_i² ln m_i² / (2π²) = **0.02872** (4 tastes), from Σ c m² ln m² = +0.1417;
   - direct integration of the exact spectrum at b = 0.01 and 0.02 agrees to 2e-5 relative.
   - The sign is a partial cancellation: each flavour contributes terms of order ±3, and the sum is +0.14. The light physical flavours alone would give a negative cost, and the heavy PV partners make it positive. Lattice corrections at m up to 0.6 could therefore move it a lot.
3. **Range estimate.** The q² term from the vector-type vacuum polarisation, Σ c ln(1/m²)/(12π²) per Dirac, gives a torsion range of about **1.7 lattice units** and K_T(q)/K_T(0) − 1 ≈ **0.028** at q = 2π/64. So axial torsion should be a contact (algebraic) field, as in Einstein–Cartan theory, not a long-range one.

## Constructions

**Base.** Everything else is GC129 unchanged: the exact planar engine (metric and frame depend on z only, Lz = 64 real space, periodic; x, y and Euclidean t are Bloch momenta on the mapped grid, a = 0.9), design A at s = 1 (physical 0.1, 0.2, 0.3; PV 0.4, 0.5, 0.6 with weights −10.80, +11.09, −3.29), D_on = S d S⁻¹ − (S d S⁻¹)† + V_R + m, S = M^½ (Whitney Hodge mass matrix), V_R placed at the cell centre with GC126's interpolation P_c. Euclidean signature, so "local Lorentz" means local SO(4) rotations.

**Part A: a free frame.**

- Each cell carries a frame e_c (4 × 4, rows = frame index). The Hodge part uses only g_c = e_cᵀ e_c. Write e_c = Λ_c g_c^½ with Λ_c a rotation.
- The spin connection is the Levi-Civita one of the frame e: the GC129 formula with e and e⁻¹ in place of g^½ and g^−½ (centred differences of neighbouring cells, Christoffels from the metrics). For Λ = 1 it is GC129's code path exactly.
- **Frame bookkeeping.** The lattice field components are orthonormal in symmetric gauge (S = M^½). The spin term computed in frame e must be expressed in that basis: V_R(c) = P_c† U_c⁻¹ C[ω(e)](c) U_c P_c, where U_c is the action of Λ_c on the 16 form components (its exterior powers, k × k minors). This is the only definition under which a constant rotation is an exact symmetry, so it is the frozen one. In the continuum, any Λ(z) then leaves the determinant unchanged. On the lattice the site-form spin connection breaks local rotations at O(q²a²); that breaking is what Part A measures.
- **Families** (flat metric unless stated): Λ(z) = exp(θ(z) J), θ = A sin(2π(c + ½)/64), with J the rotation generator in plane
  - **zx** (normal–transverse; zt is the same by the x ↔ t symmetry of the transverse grid),
  - **xy** (transverse–transverse; xt, yt the same),
  - and **TT+xy**: GC129's TT wave metric at A = 0.05 with an xy rotation of the same profile on top.
- **Yardstick.** R_P(A) = ΔW_rot(A)/ΔW_TT(A), with ΔW_TT from GC129's Lt 14 records (cfg_tt, A 0.05 and 0.6, LNO). A rotation of angle A and a TT wave of amplitude A give spin connections of the same size, qA, so R is a fair comparison. On a flat metric LNO subtracts only the flat vacuum, so ΔW_rot = W(rot) − W(flat).

**Part B: a free connection.**

- To the GC129 operator on a flat metric add the contorsion term with the same placement, T(c) = P_c† b_d(c) L^d L^5 P_c (by Stage 0 only the axial part survives, so b_d is the general case).
- **Uniform b** (q = 0): momentum-space formula on the same mapped grid (Lz 64 × Lt³), b = 0.01 along z and along x; per-site cost per ½b².
- **Profile b** (q = 2π/64): b_z(z) = B sin(...) (longitudinal, b ∥ q) and b_x(z) = B sin(...) (transverse), B = 0.01, planar engine. B is small so the light flavour stays linear ((B/m)² = 1%).
- **No LNO for torsion.** LNO subtracts the vacuum of a uniform cell shape, because a uniform shape is a relabelling that a count-only substrate cannot see (GC128). A uniform axial torsion is not a relabelling; it is a physical field that spinors feel. So nothing is subtracted, and the cost is the full vacuum cost.

## Gates (development, before production)

| | Pass if |
|---|---|
| G1 | Λ = 1 path reproduces GC129's `W_planar` (small grid, Lz 16, Lt 4, TT A 0.6), ≤ 1e-13 relative |
| G2 | constant rotation (both planes, angle 0.6) on TT A 0.6: ΔW ≤ 1e-12 of \|W\| (exact covariance of the bookkeeping) |
| G3 | operator with rotations and with torsion anti-Hermitian to ≤ 1e-13 at the largest amplitudes |
| G4 | Part B: uniform-b momentum formula = planar engine with constant b (Lz 8, Lt 4), ≤ 1e-12 relative |
| G5 | any transverse symmetry reduction used for a family equals the full conjugate-paired sum (Lz 16, Lt 4, A 0.6), ≤ 1e-12 |

## Forecasts (frozen)

| | Pass if | Confidence |
|---|---|---|
| A1 | **local rotations nearly free (small):** \|R_zx(0.05)\| ≤ 0.05 and \|R_xy(0.05)\| ≤ 0.05 | moderate (GC129's coordinate shear gave 0.022) |
| A2 | **…and at large amplitude:** \|R_P(0.6) − R_P(0.05)\| ≤ 0.02 for both planes | moderate |
| A3 | **…and on a curved background:** \|ΔW(TT+xy) − ΔW_TT\| ≤ 0.05 ΔW_TT at A 0.05 | moderate |
| B1 | **the vacuum pins axial torsion:** K_T(0) > 0 for b along z and along x | moderate (sign is a partial cancellation, Stage 0 item 2) |
| B2 | **size:** K_T(0) within ±30% of the continuum PV value 0.02872 | low–moderate (masses up to 0.6 in lattice units) |
| B3 | **contact, not long-range:** \|K_T(q)/K_T(0) − 1\| ≤ 0.10 at q = 2π/64, both polarisations | moderate (estimate 0.03) |

**Reported, not scored:** R_zx(0.05) at Lt 12 (grid trend, compared with Lt 14); per-flavour costs; the anisotropy K_T(z)/K_T(x) at q = 0 (1 in the continuum); B3's implied torsion range in lattice units.

**Separate recompute** (committed before production): Part A re-summed from the raw records by independent code, and one rotation configuration (Lz 16, Lt 6) computed by the slogdet route instead of eigenvalues; Part B's uniform K_T(0) by both the momentum formula and a small planar run.

## Reading the outcomes

- **A and B pass.** The vacuum sees the frame only through its metric, and pins exactly the part of the connection that matter can feel. So the substrate needs a frame per cell up to rotation, which a cell's own edge vectors already supply, and no separate connection. "The metric comes from the frame" holds in the strong sense: the frame's extra 6 numbers per cell and the 20 invisible torsion components are bookkeeping.
- **A fails** (rotations cost more than the bound). The site-form spin connection makes the lattice prefer a frame (symmetric gauge relative to the lattice axes), so a frame would be real extra substrate data. Next: GC129's fallback, the spin connection as link transporters, which makes local rotations an exact lattice symmetry.
- **B1 fails** (negative K_T). A free connection would condense axial torsion in this vacuum. Then the connection cannot be an independent substrate variable; it must be built from the frame (torsion zero by construction), or the PV design must change. That is still a mechanism answer: stability decides what the substrate may carry.
- **B3 fails** (strong q dependence). Torsion would be a long-range field in the CVM, unlike Einstein–Cartan, and would need its own tests (a spin–spin force).
- **About Richard's earlier torsion idea** (GC52/53, non-symmetric or handed rewriting). Part A tests the non-symmetric part of the frame (the 6 rotations). Part B tests whether handed (axial) torsion survives as a long-range field. A pass in both would say the counted vacuum leaves no room for either at long range.

## Cost and run plan

Measured in GC129 on this container: a planar configuration with the full conjugate-paired transverse sum costs about 0.42 core-h at Lt 12 and about 0.67 core-h at Lt 14. Symmetry reductions (G5) may halve some jobs; the budget assumes none.

| Jobs | Count | core-h |
|---|---|---|
| Part A, Lt 14: zx 0.05, zx 0.6, xy 0.05, xy 0.6, TT+xy 0.05 | 5 | 3.35 |
| Part A grid check, Lt 12: zx 0.05 | 1 | 0.42 |
| Part B, Lt 12: b_z and b_x profiles | 2 | 0.84 |
| Part B uniform (momentum formula), gates, recompute | — | ~0.35 |
| **Total** | | **~5.0** |

Requested cap **5.5 core-h**, cloud, 4 workers, in-run stop 5.2. Order: gates, then Part B (cheap), then Part A. Part A uses GC129's Lt 14 TT and flat records as its yardstick, unchanged (SHA-256 listed in the note). Lt 14 because GC129 showed Lt 12 is too coarse for 2% bounds.

## What this study does not do

- **No dynamics.** Frames and connection are not given kinetic terms or evolved; we only measure what the vacuum charges for them.
- **No random substrate.** Regular lattice first, as advised after GC128: a fully random event substrate has no preferred local frames, so a frame cannot be read off the events there. If Part A passes, the natural next step is frames from simplex edge vectors on a random substrate.
- **Planar symmetry, one scale (s = 1), Euclidean, flat or weak backgrounds.** Rotations depend on z only; local boosts are tested as their Euclidean rotations.
- **Only spinor matter.** A scalar or Hodge-coupled field would feel other torsion components; the CVM's ghost-free design has none.

## Drift check

This is on the mechanism goal: it asks what geometric data the substrate itself must carry for the counted vacuum to give gravity, after GC129 showed the rest of the construction works once a frame is supplied.

## Records and protocol

Exploratory track. Plan and Stage 0 committed before any run; `explore/LOG.md` entry with this commit. Records `results/EX-GC130/records/`, scores `EX-GC130_results.json`, recompute `EX-GC130_recompute.json`, note `EX-GC130_note.md`. Driver, scorer and recompute committed before production. Platform in every record.
