# EX-GC131 note — the frame-rotation cost is a lattice artefact: it shrinks as s^1.5 relative to gravity

2026-12-09 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC131_plan.md) (committed before the run) | PI go-ahead 15:53 UTC ("go ahead and close 130 and continue to next step"), default cap 2 core-h, cloud. Platform: Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CVM, our construction. **PI CLOSED 2026-12-09 17:32 UTC** (Richard: "close 130 and 131"); registered verdicts unchanged.

**Compute: about 1.85 core-h of 2.** The records take 1.32. On top of that, about 0.5 core-h was lost: the first s = 1/4, L 48 job was stopped by the session's background time limit, wrote no record, and was rerun alone.

## Result first

**Both forecasts pass.**

- GC130 found that rotating the frame locally lowers the vacuum cost. That cost is a mass term for the lattice's right-index connection, and it **falls faster than gravity** as all masses shrink relative to the lattice spacing.
- Relative to the tensor stiffness F0, it falls to **0.61** at s = 1/√2 and **0.34–0.35** at s = 1/2 (F1 bound: ≤ 0.5). That is a slope of **1.51–1.56** in s; the absolute term K_A falls about as s^3.5.
- Its sign stays negative at every scale (F2).
- Converted to GC130's planar ratio R, the frame-rotation cost would be about **−0.074 at s = 1/2** and about **−0.02 at s = 1/4**, compared with −0.21 at s = 1. The s = 1/4 value is not box-resolved: it changes by 12% between L 40 and 48.

**Reading.** As the regulator masses shrink relative to the lattice, the rotational part of a free frame becomes pure gauge, the way the raw graviton mass did in GC124 (and faster than it). In the continuum limit of this construction, the vacuum sees the frame only through its metric. So GC130's hoped-for statement, "the frame is the cell shape, defined up to rotation", holds in the limit. At finite spacing it does not, and the frame would twist.

## Scores (registered, not re-scored)

| | Forecast | Result | Verdict |
|---|---|---|---|
| F1 | s = 1/2 resolved and \|r\| ≤ 0.5 (both planes) | r = 0.350 (zx), 0.339 (xy); box change 0.10% / 0.24% | pass |
| F2 | sign negative at every resolved s | negative at s = 1, 1/√2, 1/2 (and 1/4) | pass |

## Numbers

| s | L (small/large) | K_A zx (large L) | K_A xy | r zx | r xy | R predicted (zx/xy) | box change (zx/xy) |
|---|---|---|---|---|---|---|---|
| 1 | 20/24 | −1.2454e-4 | −1.3114e-4 | 1 | 1 | −0.210 / −0.221 (GC130 measured) | 0.03% / 0.03% |
| 1/√2 | 24/28 | −3.7494e-5 | −3.8790e-5 | 0.614 | 0.603 | −0.129 / −0.134 | 0.01% / 0.01% |
| 1/2 | 28/32 | −1.0595e-5 | −1.0815e-5 | 0.350 | 0.339 | −0.074 / −0.075 | 0.10% / 0.24% |
| 1/4 | 40/48 | −6.50e-7 | −7.22e-7 | 0.086 | 0.091 | −0.018 / −0.020 | **12%** / 1.7% (unresolved) |

- F0 comes from GC124 for s = 1, 1/√2 and 1/2. For s = 1/4 it is F0(1/2)/4, as declared in the plan.
- The s = 1, L 24 value matches GC130's planar-grid post hoc value to 1.8%. That check used a different z grid, so only rough agreement was expected.

## Recompute

- The independent re-sum, with PV weights re-solved from the masses, reproduces every r to 4e-12.
- The eigenvalue route against the slogdet route at s = 1, L 20 agrees to **1.8e-5 (zx) and 6e-6 (xy)**. That **misses the plan's own ≤ 1e-6 recompute bound.** The cause is round-off in the eigenvalue route: per-flavour terms of about 0.04 cancel 300-fold in the PV sum. The miss is far below anything that affects F1 or F2.

## What this means for the mechanism goal

- **Combined with GC130, a free frame and a free connection behave as GR needs, in the continuum limit of this construction.**
  - Axial torsion is pinned by a positive contact cost (GC130, Part B).
  - The other 20 torsion components are invisible.
  - Local frame rotations cost nothing in the limit (this study).
- So the counted vacuum turns substrate frames into a metric (frame = cell shape up to rotation), and does not need a separate connection.
- **What is still open:**
  1. At finite spacing the rotation term is negative, so a lattice with dynamical frames would twist them. A construction where local rotations are exact at finite spacing would need an explicit spinor index (lattice fermions with Spin(4) link transporters). That is a new fermion discretisation, not a small change.
  2. The planar R at s = 1/2 (about −0.074) is a forecast from the uniform term, not a planar measurement. Measuring it would need Lz ≈ 128 and Lt ≈ 20, about 20× GC130's cost.

## Files

`src/exgc131.py` (driver and scorer), `src/exgc131_recompute.py`; `results/EX-GC131/records/` (8), `EX-GC131_results.json`, `EX-GC131_recompute.json`, `run.log`.
