# EX-GC104 — both tensor polarisations from one Hodge operator (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC104_plan.md) (with pre-production implementation notes and one disclosed deviation: Part B boxes L = 12 and 16 instead of 16, 24 and 32). PI go-ahead 15:27 UTC ("go ahead"), cap 2 core-h. Used about 1.5 core-h: 0.38 production, 0.19 checks, 0.83 recompute and about 0.1 development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 17:13 UTC.**

## Result in one paragraph

The machinery passes every check (C1), but the frozen Hodge construction does not give a healthy tensor sector, and all four physics predictions fail, as disclosed from development before production.

- **The shear polarisation × is a ghost-like mode along the lattice axes.**
  - In the space-only sea (Part A) its gradient stiffness is negative along [100] and [110], so its "speed²" is negative (C2 fails).
  - In the spacetime sea (Part B) both its stiffness and its inertia are negative along [100].
- **The space-only sea is superluminal and anisotropic (C3's direction).** The healthy speeds are 2.77 ([100]), 2.47 ([110]), 1.83 ([111]) and 2.43 ([123]), and only [111] has two real speeds. C3 fails only because the × mode has no real speed.
- **Counting time like space helps the speeds but does not fix them.**
  - Along the axis, the t ↔ x symmetry forces c = 1 exactly, as forecast.
  - Off the axis, the speeds are 0.95 and 0.99 ([110]), 0.88 ([111]), and 0.86 and 1.43–1.70 ([123]). So hypercubic symmetry does not make the induced tensor sector isotropic at O(k²) (C4 fails).
- **One G fails too.** The tensor/N stiffness ratio is 0.11 for + and slightly negative for ×, against GR's 0.25 (C5 fails).
- **Reading:** this is the frozen "C2 fails" reading. The shear coupling as frozen is unphysical, so the Hodge construction must be revisited before any speed is read as physics. The other numbers are recorded as the pattern this construction gives.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| C1 | machinery checks | flat M = 1 exactly; uniform + vs GC103 1.4e-15 relative; perturbation vs exact energy ≤ 8e-9; Hermiticity 0; t ↔ x 4e-16; ω-fit 2.6e-8; Bloch vs exact real space at finite q ≤ 5e-8 (3D), 2.5e-6 (4D); invariant shortcut 1.6e-15 | **pass** |
| C2 | Part A: κ(0), K and Π_ren positive definite in every direction | K×× < 0 along [100] (−0.0163, −0.0166) and [110] (−0.0138); K indefinite along [123]; κ(0) positive everywhere | **fail** |
| C3 | Part A: every speed > 1.5 and max/min > 1.05 (L = 32) | real speeds 1.83–2.82; × along [100], [110] and the slow [123] branch have c² < 0 | **fail** (only because of the missing real speeds) |
| C4 | Part B: all eight speeds 1.00 ± 0.05 (L = 16), L-change < 2% | [100] 1, 1 (exact; × has K = κ < 0); [110] 0.945, 0.990 / 0.945, 0.976; [111] 0.885 ×2; [123] 0.864, 1.425 / 0.865, 1.704; [123] changes 16% from L = 12 → 16 | **fail** |
| C5 | Part B: 2K/K_N = 0.25 ± 0.025, both polarisations along [100] | + 0.113 / 0.112; × −0.0052 / −0.0058 (m = 0.2 / 0.5) | **fail** |

**Separate recompute.** Part A [100], both polarisations, m = 0.2, L = 24, j = 0–3, by a different route: real space along x, transverse Bloch momenta, the exact Hodge mass matrix M(ε) for the cube-constant metric, exact matrix square roots, and a 5-point second difference in ε. It shares only the plan's Hodge definition, which it re-implements. Π agrees with the records to ≤ 1.1e-7, and K₊₊ = 0.20711 and K×× = −0.01622 agree with the scorer. The negative shear stiffness is therefore not an artefact of the Bloch phases or of the series expansion. `results/EX-GC104/EX-GC104_recompute.json`.

## Numbers

**Part A (space-only sea, continuous time, L = 32).** K and κ(0) are 2 × 2 in the (+, ×) basis.

| m | direction | K | κ(0) | speeds | 2K₊₊/K_N |
|---|---|---|---|---|---|
| 0.2 | [100] | diag(0.2070, −0.0163) | diag(0.0270, 0.0047) | 2.77; × c² = −3.46 | 0.085 |
| 0.2 | [110] | diag(0.1304, −0.0138) | diag(0.0215, 0.0047) | 2.47; × c² = −2.92 | 0.054 |
| 0.2 | [111] | 0.0409 · 1 | 0.0122 · 1 | 1.83, 1.83 | 0.017 |
| 0.2 | [123] | [[0.0497, 0.0614], [0.0614, 0.0653]] | [[0.0123, 0.0071], [0.0071, 0.0139]] | 2.43; c² = −0.73 | 0.020 |
| 0.5 | [100] | diag(0.2026, −0.0166) | diag(0.0255, 0.0042) | 2.82; × c² = −3.95 | 0.084 |
| 0.5 | [111] | 0.0397 · 1 | 0.0113 · 1 | 1.87, 1.87 | 0.016 |

- The tensor stiffness drops by a factor of 5 from [100] to [111]. The induced tensor sector of the counted sea is strongly anisotropic, not merely mis-scaled.
- L = 24 → 32 changes are below 1%.
- **Longitudinal (pure-gauge) reading**, Π_ren/(K₊₊|k|²) at j = 1:
  - [100] transverse-longitudinal: 0.004, nearly gauge-free;
  - longitudinal–longitudinal: 1.5 at [100] and 2.9–3.4 at [111] and [123], so static spatial gauge invariance is badly broken off the axis.
- **Pole reading** (+ along [100], j = 1, L = 32, full kernel):
  - m = 0.5: root 0.548, below the first coupled gap 1.037, with Z = 38, a real subthreshold superluminal mode as in GC103;
  - m = 0.2: root 0.4797, pinned just under the gap 0.4801, with small residue (Z = 0.18);
  - ×: Π_ren < 0, so there is no root.

**Part B (Euclidean 4D sea, time counted like space, L = 16).**

| m | direction | speeds (+, ×) | notes |
|---|---|---|---|
| 0.2 | [100] | 1, 1 | exact by t ↔ x; × has K = κ = −0.0124 |
| 0.2 | [110] | 0.945, 0.990 | × K = −0.0122, κ = −0.0124 (both negative) |
| 0.2 | [111] | 0.885, 0.885 | |
| 0.2 | [123] | 0.864, 1.425 | 16% change from L = 12 |
| 0.5 | [100] | 1, 1 | × K = κ = −0.0133 |
| 0.5 | [110] | 0.945, 0.976 | |
| 0.5 | [111] | 0.884, 0.884 | |
| 0.5 | [123] | 0.865, 1.704 | |

K_N^(4D) = 4.73 (m = 0.2) and 4.61 (m = 0.5). These are close to the space-only GC102 values (4.86), although the 4D sea has twice as many tastes.

## What it means

- **The cube-local Hodge quadrature is the problem to fix first.** Lumping same-orientation cells but averaging cross-orientation pairs within a cube is not a consistent discrete Hodge star. Its shear coupling gives the × polarisation negative stiffness along the axes, in both seas, by an exact calculation. A consistent choice is needed before the tensor sector can be read: for example, the Whitney-form (Galerkin) mass matrix, which is positive definite by construction, or a circumcentric dual on a simplicial or sheared complex. With Whitney forms the flat operator would no longer be GC90's diagonal one.
- **Counting time like space moves the speeds toward 1.** All off-axis speeds go from 1.8–2.8 down to 0.86–1.7, and the axis is exact. But hypercubic symmetry alone does not make the O(k²) tensor response isotropic. Even with a healthy shear vertex, isotropy would have to come from the vertex construction, not from the lattice symmetry. That is a concrete target for a revised Hodge operator.
- **G is still not shared.** The 4D tensor/N ratio, 0.11 for +, is closer to GR's 0.25 than the space-only 0.085, but still far from it.

## Possible next steps (not planned)

- Repeat Part A, and a cheaper Part B, with the Whitney (Galerkin) mass matrix for every k-form. Check first that the × stiffness becomes positive (C2), then speeds and isotropy.
- If no local Hodge choice on the cubic complex gives positive, isotropic O(k²) tensor stiffness, that is itself a result: the counted vacuum on a hypercubic complex cannot induce GR's waves, and the cell complex (simplicial or random) becomes part of the mechanism question.

## Files

- `src/exgc104.py`: engine, drivers, development; records in `records/`; `run.log`.
- `src/exgc104_checks.py` → `checks.json`.
- `src/exgc104_score.py` → `EX-GC104_results.json`.
- `src/exgc104_recompute.py` → `EX-GC104_recompute.json`.

## Codex review corrections (2026-12-04, [review](../../review/EX-GC104_codex_review.md))

Scores stand. Corrections to the reading:
- **Part A × is a real instability, not only a negative c².** The pole search above looked only at real frequencies. On the imaginary axis (ω = iγ), the full subtracted response along [100] at j = 1 has roots γ = 0.3675 (m = 0.2) and 0.3912 (m = 0.5), L = 32. These are exponentially growing solutions of the restricted continuous-time model, and Claude reproduced both from the archived transition weights. The + poles stand as reported. This concerns the tested tensor ansatz only; the full constraint system (lapse, shift) is not solved.
- **Part B's axial "c = 1" for × is not a propagating mode.** For × along [100], K = κ = −0.0124. Their ratio is +1 only because t ↔ x makes the two coefficients equal. Whether this is a physical ghost needs the constraint-reduced Lorentzian propagator.
- **Momentum-window sensitivity in Part B.**
  - [111]'s 0.876–0.884 is robust to the fit window, so the claim "hypercubic symmetry does not make the O(k²) tensor response isotropic" is supported by [111].
  - [123]'s split (0.865 and 1.704 in the three-point fit) is not settled. The window changes it to 0.895 and 1.046 (one point) or 0.711 and 0.943 (two points), and its j = 3 point lies past the Brillouin-zone boundary. The q → 0 size of the [123] split is unresolved; the C4 verdict is unchanged.
- **Scope of the diagnosis.** GC104 shows that one Hodge prescription fails. It does not show which part fails: the flat matter operator, the second-variation contact term, or the first-variation vertices.
