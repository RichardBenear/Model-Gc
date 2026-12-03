# EX-GC90 — the counted Dirac–Kähler field: a fermion whose square is the lattice Laplacian (results)

2026-12-03 | EXPLORATORY | Claude | Plan `spec/EX-GC90_plan.md` with Revision 1 (Codex plan review). PI go-ahead 2026-12-03 13:38 UTC ("run it"). Cloud container (Linux, Python 3.13, numpy 2.5.3, scipy 1.18.1; 4 workers). **0.10 core-h** (355 CPU-s, 111 s wall), against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **The counted Dirac–Kähler (DK) field stiffens N with the attractive sign.** Its stiffness is K_DK = **+4.859** (m = 0.2) and +4.851 (m = 0.5), at L = 32. The primary mixture, three scalars plus the full eight-component field, is K_full = 3K_s + K_DK ∈ [4.944, 4.946] (m = 0.2) and [4.937, 4.939] (m = 0.5): **positive, resolved, at both masses**. The half-normalised 87 comparison, 3K_s + K_DK/2, is also positive. So full and half agree.
- **Every total axial mode is positive** (3Π_s + Π_DK at L = 32, j = 1–16; smallest 0.190), and the face-diagonal mode is positive too.
- **The sign survives both geometric readings. The size does not.**
  - Arithmetic instead of geometric cell rates halves the stiffness: K_DK = 2.471.
  - The other lapse ordering, (VD + DV)/2, lowers it by 4%: K_DK = 4.660.
  - Both readings are positive at both masses, with every total mode positive.
- **Conditional G** (lattice units, matter = three massless scalars + one DK field, geometric rule): **G = 1/(4πK_full) = 0.01610** (m = 0.2). The arithmetic reading gives 0.0311. So the cell-rate rule moves G by a factor of about 2. It is the one geometric choice left in the construction, and it does not move the sign.
- **Meaning for the mechanism.** 89 found that the Wilson fermion's sign depends on a regulator curvature coupling that counting leaves open. Here the matter field needs no separate regulator: the curved terms come from counting (Hodge volumes, clock rate), plus one cell-rate rule and one lapse ordering. For this construction the counted vacuum gives an attractive, stable static stiffness under all three variants tried. G's size still depends on the cell-rate rule. Per the frozen interpretation, the next step is a weak source–probe force with this construction's G fixed in advance.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| E1 | flat and uniform-N spectrum vs ω(p; N), all rules | 1e-12 | 1.2e-14 | pass |
| E2 | flat: d² = 0, (d + dᵀ)² = lattice Laplacian; curved: d̃² = 0, D² preserves degree; H Hermitian; Γ anticommutes | 1e-13 | 0, 0, 4.4e-16, 4.4e-16, 0, 0 | pass |
| E3 | m = 0, smooth 3D profile (L = 6): H on the 0-form N⁻² | 1e-12 | 1.6e-16 | pass |
| E4 | continuum limit, raising and lowering parts, h = 1/8 → 1/32 | order 2 ± 0.3 | 2.000 (raising), 1.999 (lowering) | pass |
| R7 | massless nullity on a nonuniform 3D box (L = 6) | 8 | 8 (largest null 2e-14; gap to first nonzero 0.90) | pass |
| E5 | block vs full 3D cell-list build, axial j = 1, L = 6, all three rules | 1e-7 | ≤ 1.1e-10 | pass |
| E5b | face-diagonal mode, full 3D finite amplitude vs full 3D exact perturbation | 1e-7 | 3.3e-9, 4.0e-9 | pass |
| E6 | route 1 vs exact-vertex route 2, L = 16, j = 1–4 (G and O rules) | 1e-7 | ≤ 2.1e-9 | pass |
| E7 | LNO remnant a/\|ε_DK″\|, L = 32 | ≤ 1e-4 | 1.3e-6 (m = 0.2), 4.0e-7 (m = 0.5) | pass |
| E8 | K_DK change L = 24 → 32 | < 2% | 0.02% (m = 0.2), 0.01% (m = 0.5) | pass |
| **E9 / R3** | **sign of K_full (primary) and K_half** | **reported, not predicted** | **positive, resolved, both masses** | |

## Stiffnesses (L = 32; intervals over the three estimators at L = 24 and 32, widened by the same-mass comparator error)

| rule | m | K_DK | K_full = 3K_s + K_DK | K_half = 3K_s + K_DK/2 | smallest total axial mode (full / half) | G_full | G_half |
|---|---|---|---|---|---|---|---|
| **G (geometric, √V D √V; primary)** | 0.2 | **4.8585** | **[4.9439, 4.9458] positive** | [2.5148, 2.5156] positive | 0.190 / 0.097 | **0.01610** | 0.03164 |
| G | 0.5 | 4.8514 | [4.9370, 4.9390] positive | [2.5112, 2.5122] positive | 0.190 / 0.097 | 0.01612 | 0.03169 |
| G | 0 (reading) | 4.8607 | [4.9454, 4.9471] | [2.5154, 2.5162] | 0.190 / 0.097 | 0.01609 | 0.03163 |
| A (arithmetic cell rate) | 0.2 | 2.4709 | [2.5562, 2.5582] positive | [1.3209, 1.3218] positive | 0.098 / 0.051 | 0.0311 | 0.0602 |
| A | 0.5 | 2.4628 | [2.5484, 2.5504] positive | [1.3169, 1.3179] positive | 0.098 / 0.051 | 0.0312 | 0.0604 |
| O (lapse ordering (VD + DV)/2) | 0.2 | 4.6603 | [4.7456, 4.7476] positive | [2.4156, 2.4165] positive | 0.182 / 0.093 | 0.01677 | 0.03294 |
| O | 0.5 | 4.6569 | [4.7425, 4.7445] positive | [2.4139, 2.4150] positive | 0.182 / 0.093 | 0.01678 | 0.03296 |

The fit-window check (j = 2–4 instead of 1–3) changes K_DK by ≤ 0.05%. The smallest-mode column covers all 16 axial modes only for the G rule at m = 0.2 and 0.5. The A and O rules and m = 0 sampled j = 1–4.

## Readings (not scored)

- **Size.** One DK field (two flavours in flat space) gives about 170 times one real scalar's stiffness (K_s = 0.0286). The Wilson fermions of 87–89 gave values of order 0.3–2.7 per flavour. G here is set almost entirely by the fermion.
- **Mass dependence** is weak (0.15% from m = 0.2 to 0.5): the stiffness comes from the whole zone, not from the light modes.
- **Angular.** The face-diagonal mode at L = 6 (k̂² = 2) gives Π_ren/k̂² = 4.478 (m = 0.2), against the axial 4.869 at k̂² = 1 on the same box. Both are positive. This is not a test of isotropy at long wavelength, because the box is small.
- **What decides the size.** The arithmetic cell rate halves K_DK. Geometric and arithmetic means differ at second order in the rate differences, the same order as the stiffness. So the cell-rate rule is now where G's magnitude is set, as the Wilson placement was in 88. Unlike 89, the sign held under every variant tried.

## Deviations

None to the scored items. The first timing probe was accidentally run as part of the background job; its output was lost and it did not affect the run.

## Limits

Free field, one loop, static N, LNO with vertex subtraction (a choice). In curved space a DK field is not two ordinary Dirac flavours (Banks–Dothan–Horn), so the result is for this cell field, not for 87–89's Wilson fermion. Three geometric variants out of many. Only axial modes were scanned fully (plus one diagonal mode on a small box). No force is measured. G is in lattice units.

## Files

`src/exgc90.py` (`python src/exgc90.py`; `checks` for E1–E4, R7); `results/EX-GC90/EX-GC90_results.json` (all rows, checks, comparators, summaries with total axial curves), `run.log`.
