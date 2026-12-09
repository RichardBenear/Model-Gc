# EX-GC130 note — the vacuum pins axial torsion as forecast, but local frame rotations lower its cost (the free frame is unstable in this construction)

2026-12-09 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC130_plan.md) (committed before the run), with pre-production details in `explore/LOG.md`. PI go-ahead on decision card at 14:34 UTC ("Run it, cap 5.5 core-h (cloud)").

**Compute: about 2.2 core-h of 5.5.** Production took 2.17, gates 0.01, the recompute's route checks 0.005 and the post hoc diagnostic 0.014. A first launch was also lost. It was started detached, and the container stopped it shortly after start without writing any records. Its CPU time was not measured; it was probably under 0.3 core-h.

Platform: cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. **PI CLOSED 2026-12-09 15:53 UTC** (Richard: "go ahead and close 130"); registered verdicts unchanged (A1, A3 fail). CVM, our construction.

## Result first

**Four of six registered forecasts pass. Both misses are in Part A, and they are not grid error.**

- **Torsion (Part B), all pass.**
  - Only the axial part of a free connection couples (Stage 0, exact).
  - The vacuum gives that part a **positive** cost, K_T = 0.0248 (b along z) and 0.0247 (b along x). This is 0.86 of the continuum Pauli–Villars (PV) forecast of 0.0287, and the two directions agree to 0.4%.
  - The cost is a **contact term**. It changes by only −0.1% (longitudinal) and −3.0% (transverse) at q = 2π/64, an implied range of 0.3 and 1.8 lattice units (forecast about 1.7).
  - So torsion is not a long-range field here. The vacuum sets the axial part to zero locally, as in Einstein–Cartan theory. The other 20 components never enter.
- **Free frame (Part A): A2 passes, A1 and A3 fail.**
  - A local rotation of the frame does not cost nothing. It **lowers** the vacuum cost by 21–22% of a tensor wave of the same amplitude: R = −0.210 (zx) and −0.221 (xy).
  - The ratio is the same at amplitude 0.6 (−0.213, −0.224, so A2 passes) and at Lt 12 (−0.214), so it is not grid error.
  - On a tensor-wave background, the rotation adds exactly the same −0.221 (A3 fails).
  - A negative cost means the symmetric-gauge frame is not the vacuum's minimum. A free frame would twist rather than stay put.
- **Post hoc (logged before running, seconds, not scored): what the rotation cost is.** A constant right-index ("taste") connection on the flat vacuum, with no rotation at all, reproduces it: predicted R = −0.214 (zx) and −0.226 (xy), against −0.210 and −0.221 measured.
  - So the rotation cost is a **mass term** for the right-index connection, not a derivative (q²) term.
  - In the continuum, a local right-index rotation is an exact symmetry of the spinor-coupled operator, so this term should vanish. On the lattice the right index is not a true internal index: it is built from the cochain degrees. That is consistent with this term being lattice symmetry breaking, but the run does not prove it.
  - Each flavour alone gives about −0.04 per a². The PV sum cancels 99.7% of it, leaving −1.3e-4.

## Scores (registered, not re-scored)

| | Forecast | Result | Verdict |
|---|---|---|---|
| G1–G5 | gates | 3e-16, exact (1e-16), 2e-16, 3e-16, reductions exact | pass |
| A1 | \|R_zx(0.05)\|, \|R_xy(0.05)\| ≤ 0.05 | −0.210, −0.221 | **FAIL** |
| A2 | \|R(0.6) − R(0.05)\| ≤ 0.02 | −0.0031, −0.0032 | pass |
| A3 | \|ΔW(TT+xy) − ΔW_TT\| ≤ 0.05 ΔW_TT | −0.221 | **FAIL** |
| B1 | K_T(0) > 0 (z, x) | 0.02476, 0.02467 | pass |
| B2 | K_T(0) within ±30% of 0.02872 | 0.862, 0.859 | pass |
| B3 | \|K_T(q)/K_T(0) − 1\| ≤ 0.10 | −0.0011, −0.0301 | pass |

**Reported:** R_zx(0.05) at Lt 12 is −0.2144 (Lt 14: −0.2102). The torsion anisotropy K_T(z)/K_T(x) is 1.0036. Our own TT configuration at Lt 14 equals GC129's record to 0 relative. The yardstick is GC129's Lt 14 TT LNO cost: 3.554e-9 at A 0.05 and 5.040e-7 at A 0.6 (record SHA-256 prefixes b02d841a2e8322c0, e092906fcc33f4a5).

**Separate recompute** (`src/exgc130_recompute.py`). It re-solves the PV weights from the masses and re-sums the raw records and GC129's yardstick in an independent loop. It agrees with the scorer to ≤ 5.5e-5 relative (≤ 1.2e-5 absolute on R). Route checks: the rotation cost by slogdet versus eigenvalues agrees to 6e-8, and K_T(0) by a planar run versus the momentum formula agrees to 4e-9. The shared dependencies are the engine and the raw records.

## Post hoc diagnostic (`src/exgc130_posthoc.py`, `posthoc_connection_mass.json`)

| | K_A (PV-summed, per a²) | R predicted from K_A | R measured |
|---|---|---|---|
| zx | −1.27e-4 | −0.214 | −0.210 |
| xy | −1.34e-4 | −0.226 | −0.221 |

- With all masses scaled by s = 1/2, K_A falls 3.8× to −3.3e-5. At s = 1/4 it rises again to −8.3e-5.
- At these scales the light flavours are far below the box scale: Lt × m = 0.6 and 0.3 on the transverse grid. So the scaling is **not interpretable**, and this note draws no conclusion from it.
- The size of K_A also depends on the PV design, as the torsion cost does.

## What this means for the mechanism goal

- **Torsion: the counted vacuum does what Einstein–Cartan theory needs.** A free connection's only physically visible part (axial torsion, the part spinor matter feels) is pinned to zero by a positive contact cost, of the size the continuum PV calculation forecasts. The rest of the connection is invisible to everything in the vacuum. So the substrate does not need a separate connection, and allowing one does no harm. The coordinator's forecast ("the vacuum selects the torsion-free connection") holds only for the axial part, as Stage 0 predicted before the run.
- **Frame: not yet.** In this construction (site-form spin connection, GC129), the 6 rotational components of a free frame are not free. They carry a negative mass-type cost, so the vacuum would twist the frame. That fits the plan's "A fails" reading: the site form breaks local frame rotations, and the lattice prefers some frame other than the symmetric one. So "the frame is just cell shape up to rotation" is **not established** here.
- **Next step (the plan's fallback).** Put the spin connection on links as Spin(4) transporters acting on the right index, which makes local frame rotations an exact lattice symmetry, then rerun Part A. A cheaper first check: the constant-connection uniform formula from the diagnostic (seconds per design) gives the mass term directly. It can screen the link form, or a PV condition that cancels the mass term, before any planar run.

## Caveats

- Planar symmetry, one wave number (q = 2π/64), one scale (s = 1), Euclidean, flat or weak backgrounds.
- Part B used Lt 12 (both K_T(0) and K_T(q) on the same grid); Part A used Lt 14.
- The reading that the rotation cost is lattice symmetry breaking is an inference, not shown by the s-scaling (box-limited).

## Files

- `src/exgc130.py` (engine, gates, driver), `src/exgc130_score.py`, `src/exgc130_recompute.py`, `src/exgc130_posthoc.py`, `src/exgc130_stage0.py`.
- `results/EX-GC130/`: `gates.json`, `records/` (14), `EX-GC130_results.json`, `EX-GC130_recompute.json`, `EX-GC130_stage0.json`, `posthoc_connection_mass.json`, `run.log`.
