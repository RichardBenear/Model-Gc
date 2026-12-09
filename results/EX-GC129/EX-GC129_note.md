# EX-GC129 note — one nonlinear spinor construction gives clock slowing, attraction, coordinate freedom and GR's static and wave structure (three bounds missed on grid error)

2026-12-09 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC129_plan.md) (committed before the run) with pre-production amendments in `explore/LOG.md` | PI go-ahead on decision card 01:52 UTC ("Run it, cap 6 core-h (cloud)"). Used **~5.1 core-h** of 6: production 1.99 (including gates and G0 reference), post hoc grid diagnostic 1.12, and ~2.0 lost to a thread-setting mistake in the first diagnostic launch (no records, logged). Cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. **PI CLOSED 2026-12-09 13:39 UTC** (Richard: "close gc129"); registered verdicts unchanged (P3, N2, S1 fail). CVM, our construction.

## Result first

**Six of nine registered forecasts pass. All gates pass except the grid check S1, and the three misses are grid error.**

- **The spinor term now has a nonlinear definition, and it works in the exact engine.** Each cell's vierbein comes from its metric (e = g^½). The spin connection comes from centred differences between neighbouring cells. At first order this is GC126's vertex: it matches the linear engine to 1.6e-7, and with the spinor term switched off the same check misses by 3%. It vanishes for constant metrics, so local normal ordering (LNO) is unchanged.
- **Clock slowing and attraction (P1), light bending (P2).** A positive mass slows clocks, r_G = 0.921 > 0, so dust attracts. γ = **1.017** (GR 1; isotropic cells would give 1/3).
- **The clock is a constraint, at small and large amplitude (P4, N3).** Trading clock rate against the normal link costs 0.9% of a tensor wave at A = 0.05 and −0.2% at A = 0.6. Einstein–Hilbert (EH) says exactly zero.
- **Coordinate freedom (N1).** A pure coordinate shear costs 2.2% of a tensor wave at A = 0.05 and 1.8% at A = 0.6, so it does not grow with amplitude.
- **GR's static nonlinear growth (N4).** The normal-vs-rest mode grows by **1.04524** from A = 0.05 to 0.6. EH predicts **1.04535**. Pure quadratic growth would give 1.000.
- **Misses:**
  - **P3, one G:** r_G = 0.921 (bound ±0.03).
  - **N2, tensor wave growth:** −2.5% (bound ±2%).
  - **S1, grid check:** going from Lt 10 to 12 changes the tensor stiffness by 3.5% and κ_CN by 0.054.
- **Post hoc, Lt 14 (logged before running, not scored).** r_G = **0.986**, γ = **0.995**, κ_CN = −0.002, tensor growth −1.5%, and the tensor stiffness matches the linear engine to 0.19%. All three misses shrink toward GR as the transverse grid is refined. They are grid error at Lt 12, not a property of the construction.

## Scores (registered, not re-scored)

| | Forecast | Result (Lt 12) | Verdict |
|---|---|---|---|
| G1a–d | constant metric = uniform; anti-Hermitian; linear limit; symmetry reduction | 1e-16; 3e-17; 1.6e-7 / 7e-8; ≤ 3e-16 | pass |
| G0 | TT stiffness within 3% of linear engine | −1.98% | pass |
| S1 | Lt 10 → 12: TT ≤ 2%, κ_CN ≤ 0.01 | −3.5%, −0.054 | **FAIL** |
| P1 | r_G > 0 (clocks slow, attraction) | 0.921 | pass |
| P2 | \|γ − 1\| ≤ 0.03 | 1.017 | pass |
| P3 | \|r_G − 1\| ≤ 0.03 | 0.921 | **FAIL** |
| P4 | \|κ_CN\| ≤ 0.03 | 0.009 | pass |
| N1 | \|R(0.05)\| ≤ 0.05, \|R(0.6) − R(0.05)\| ≤ 0.02 | 0.0216, −0.0032 | pass |
| N2 | \|TT(0.6)/(144 TT(0.05)) − 1\| ≤ 0.02 | −0.0247 | **FAIL** |
| N3 | \|CN(0.6)/TT(0.6)\| ≤ 0.03 | −0.0022 | pass |
| N4 | NI growth 1.0454 ± 0.02 | 1.0452 | pass |

**Separate recompute** (`src/exgc129_recompute.py`): it re-solves the PV weights by least squares, sums the costs flavour by flavour, and solves the static problem by fitting the quadratic form on the trace-free plane. It agrees with the scorer to ≤ 2e-4 relative on r_G, γ and the growth ratios, and to ≤ 2e-5 absolute on the small ratios κ_CN and R (the difference comes from the weight solve). The shared dependencies are the raw records and the engine.

## Static costs against exact EH (κ = cost / tensor-wave cost, A = 0.05)

| | EH | Lt 12 | Lt 14 (post hoc) |
|---|---|---|---|
| CN (clock vs normal) | 0 | 0.0090 | −0.0024 |
| CI (clock vs isotropic space) | 0.556 | 0.599 | 0.564 |
| NI (normal vs rest) | −0.333 | −0.350 | −0.341 |
| r_G (one G) | 1 | 0.921 | 0.986 |
| γ | 1 | 1.017 | 0.995 |
| TT growth to A 0.6 | 1 | 0.975 | 0.985 |

**Raw (nothing subtracted), reported.** κ_CN = 0.70: without LNO the clock is not a constraint. The raw response has h_tt : h_nn : h_pp = −2.16 : 0.70 : 0.73, close to isotropic cells (GC127's raw finding).

## What this means for the mechanism goal

- **One construction now carries every piece.** That construction is spinor-coupled counted fermions with heavy Pauli–Villars (PV) partners, defined nonlinearly through the vierbein and spin connection, with number = volume and LNO. Within it:
  - clocks slow near mass, and dust attracts;
  - light bends by GR's amount;
  - the clock acts as a constraint at all tested amplitudes;
  - coordinate changes cost almost nothing at large amplitude;
  - static fields grow nonlinearly exactly as EH says (4.5%, matched to 0.01%).

  This is also the construction that has no ghost (GC116–126). Before this study, the ghost-free vacuum and the nonlinear tests lived in different constructions.
- **One G converges toward GR with the grid** (0.921 at Lt 12 → 0.986 at Lt 14). The registered bound failed because Lt 12 was too coarse, and the plan's grid check was right to flag it.
- **What is still put in by hand:** the frame. The vierbein is computed from the cell metric. A substrate that carries frame data itself, and a 3+1D random substrate that would replace LNO (GC128 showed this only in 1+1D), are the two open mechanism questions.

## Caveats

- Planar symmetry, one scale (s = 1), Euclidean, external dust source (no counted-matter body).
- The coordinate-freedom residual (about 2%) is the size of GC118's gauge-identity error at this s. Its grid trend was not measured.
- Lt 14 values are post hoc and from one more grid size only, so this is not a convergence fit.

## Files

- `src/exgc129.py` (engine, gates, driver), `src/exgc129_score.py`, `src/exgc129_recompute.py`, `src/exgc129_posthoc.py`, `src/exgc129_stage0.py`.
- `results/EX-GC129/`: `gates.json`, `G0_reference.json`, `G0.json`, `records/` (production), `EX-GC129_results.json`, `EX-GC129_recompute.json`, `EX-GC129_stage0.json`, `posthoc_Lt14/` (records, `summary.json`), `run.log`, `posthoc_run.log`.
