# EX-GC96 — equivalence principle for bound knots (results)

2026-12-03/04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC96_plan.md) (with pre-production implementation notes). PI go-ahead 2026-12-03 22:19 UTC ("run 96"), cap 2 core-h. **PI CLOSED 2026-12-04 02:27 UTC** (Richard: "close 96 and 97"). About 1.5 core-h used (records 1.32; equal-energy bisection in the main process about 0.13; development run, OOM-killed workers and a failed pair start about 0.05). Cloud, Linux, Python 3.13, numpy 2.x (versions in each record). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Result in one paragraph

All six scored predictions pass. For relaxed, squeezed and stretched B = 1 knots, the passive charge (response to a lapse gradient) converges to the active charge (∂H/∂N), and the gap falls as h^2.1–2.2. Stress is felt in proportion to how strongly it sources the field: the stress response ratio Σ rises 0.866 → 0.930 → 0.957 → 0.970 as h falls from 0.2 to 0.1, again ~h². The inertial mass from a boost equals Laue's E + ∫T_xx to 0.1% at h = 0.1, with the gap again ~h². The third law between *different* bodies: a squeezed and a stretched knot pull on each other unequally (F_l/F_u = 0.9811 at h = 0.2, 0.9897 at h = 0.15). The ratio forecast frozen from the single-body charges before the pair runs matched it to 1.3e-4 and 1.7e-4. The imbalance shrinks as h². So in this mechanism, active, passive and inertial mass agree for relaxed and stressed bodies as the lattice is refined, with GR's stress terms. GC95's 4.4% amplitude gap was this lattice active/passive effect.

**Caveat on the extrapolations (design weakness, disclosed).** The plan's fit rule for one-signed δ is a pure power law A h^p. Its h → 0 limit is 0 by construction, so P2's "extrapolation within ±0.005" and P3/P4's "extrapolates to 1" are automatic once the four points are monotonic and one-signed. The content is in the exponent and in alternative extrapolations, reported as readings:
- intercepts of a linear fit in h²: −0.0018 (P2), −0.0068 (P3), −0.0003/−0.0004/−0.0002 (P4);
- three-parameter fits c + A h^p (separate path): c = 0.0014 (P2), 0.0052 (P3), ≤ 3e-4 (P4);
- successive-pair exponents fall towards 2: P2 2.22 → 2.11 → 2.07; P3 2.27 → 2.14 → 2.09.

All of these are inside the bands the plan set (±0.005 for P2 and P4, ±0.05 for P3).

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| P1 | Q_a FD ≤ 1e-6; Q_p g-linear ≤ 1e-6, δt-stable ≤ 1e-5; relaxed h = 0.2 Q_p/Q_a = 0.957523 ± 1e-3 | FD 4.1e-11 max; linearity 2.7e-12; δt 4.9e-7; 0.957582 (Δ 5.9e-5) | **pass** |
| P2 | δ_ap = 1 − Q_p/Q_a ∝ h^p, p = 2.0 ± 0.4, limit within ±0.005 | δ = 0.0424, 0.0224, 0.0140, 0.0096; p = 2.14 | **pass** (limit automatic, see caveat) |
| P3 | Σ = ΔQ_p/ΔQ_a (squeezed − stretched) → 1.00 ± 0.05 | Σ = 0.866, 0.930, 0.957, 0.970; 1 − Σ ∝ h^2.18 | **pass** (same caveat) |
| P4 | M_i/[E + (Q_a − E)/3] → 1.000 ± 0.005, all bodies | relaxed 0.9943 → 0.9988; squeezed 0.9932 → 0.9985; stretched 0.9953 → 0.9990; p = 2.18–2.20 | **pass** (same caveat) |
| P5 | pair F_l/F_u within 0.5% of the frozen forecast, both h | h = 0.2: 0.981096 vs 0.981224 (−0.013%); h = 0.15: 0.989735 vs 0.989908 (−0.017%) | **pass** |
| P6 | \|F_l/F_u − 1\| shrinks by (0.75)^(p ± 0.4) from h 0.2 → 0.15 | 0.01890 → 0.01027, ratio 0.543; window [0.481, 0.605] | **pass** |

Pair checks: δt (0.01 vs 0.005) changes the ratio by 2e-6; solve tolerance 1e-10 vs 1e-12 changes it by < 1e-12; solve residuals ≤ 8.4e-11; overlap of the two knots' charges ≤ 1.6e-5 relative. The frozen forecast (`EX-GC96_forecast.json`) was committed (7b25942) before the pair runs.

## Per-body numbers (h = 0.2 → 0.1)

| body | s | Q_a/E | Q_p/Q_a | M_i/E | M_i/Laue | E₂/E₄ |
|---|---|---|---|---|---|---|
| relaxed | 1 | 1.0634 → 1.0184 | 0.9576 → 0.9904 | 1.0154 → 1.0049 | 0.9943 → 0.9988 | 0.881 → 0.964 |
| squeezed | 0.90 | 1.1629 → 1.1221 | 0.9480 → 0.9881 | 1.0471 → 1.0392 | 0.9932 → 0.9985 | 0.720 → 0.782 |
| stretched | 1.122–1.124 | 0.9526 → 0.9023 | 0.9661 → 0.9924 | 0.9796 → 0.9664 | 0.9953 → 0.9990 | 1.100 → 1.217 |

The relaxed knot approaches the virial state (Q_a/E → 1, M_i/E → 1, E₂/E₄ → 1) as h → 0, as the continuum requires.

## Readings (not scored)

- **Instantaneous free-fall rate** Q_p/M_i at h = 0.1: relaxed 1.0037, squeezed 1.0670, stretched 0.9266. The GR instantaneous values Q_a/M_i are 1.0134, 1.0798 and 0.9336. Stressed bodies of equal energy fall at rates 14% apart at t = 0, as GR predicts for a body that is not in equilibrium. Universality of free fall in GR is a time-averaged statement for breathing bodies, and that is not tested here.
- **Free-fall cross-check** (relaxed, h = 0.2, g = ±1e-3, to t = 1):
  - The momentum grows exactly as the t = 0 estimator says: P_y/(g t) = −1.2242 at t = 0.05 and −1.2285 at t = 1, against Q_p = 1.2242.
  - The energy centroid (N = 1 density) lags behind it. The ratio of its displacement to −(Q_p/M_i) g t²/2 is 0.42 at t = 0.05, 0.87 at t = 0.5 and 0.93 at t = 1.
  - The scorer's fit over t ≤ 1 gives a/g = −0.862 against −1.003 predicted. A quadratic fit over t ≤ 0.5 (separate path) gives −0.993.
  - So the momentum estimator describes the momentum, but t = 1 is too short to show the centroid following it. Unresolved; the lag looks like an initial internal transient, plus the choice of centroid density in a gradient.
- **Pair absolute forces vs GC95's active–active machinery** (isolated actual-strength charges, same Green function):
  - h = 0.2: F_l/F_aa = 0.9457 and F_u/F_aa = 0.9639. These match each body's Q_p/Q_a (0.9480 and 0.9661) to 0.25%.
  - h = 0.15: 0.9699 and 0.9800, against Q_p/Q_a of 0.9723 and 0.9823.

## Deviations and operational notes

- **Q_a FD check method changed before production.** It now uses a local 5³ window sum, step 1e-3, and random sites with |q| ≥ 1e-3 max. The development run's 1.5e-6 was round-off. Disclosed in the implementation notes before the production run.
- **Out of memory with 2 workers at h = 0.1.** Each h = 0.1 job peaks at about 7.5–9 GB, so two at once exceeded the 15 GB container. Two jobs (relaxed and squeezed at h = 0.1) were killed and the pool hung. Those jobs were re-run one at a time with identical code. The killed jobs left no records.
- **Pair Green table extended from offsets ≤ 180 to ≤ 200** for the h = 0.15 pair box (n = 195). The first pair start failed on the index. The same Bessel integral is used, entries ≤ 180 are identical, and the remainder octant is 0..200 of the same 512³ grid.
- **The in-run stop counter in the driver double-counted cached records.** It printed 1.72 core-h when the records held 1.16. This made the stop more conservative, not less; the true use is stated above.
- **M_i is the momentum of the boosted t = 0 snapshot,** taken as if it were static. That is the quantity Laue's E + ∫T_xx describes. The momentum of a true boosted solution of a free, breathing body is a separate question.

## Interpretation (frozen branch: P2–P5 pass)

In this mechanism (counted lapse, 75's coupling weights, Skyrme knots as bodies), active, passive and inertial mass agree for relaxed and stressed bodies as the lattice is refined, with GR's stress terms. GC95's amplitude gap is a discretisation effect that vanishes as h². Third-law imbalances between different bodies are predicted by single-body charges to < 0.02% and also vanish as h → 0. This closes the static (t = 0) equivalence-principle question for this matter model.

Still open:
- time-averaged free fall of breathing bodies (long runs);
- the free-fall centroid transient;
- moving sources;
- B = 2 bodies.

## Files

- Code: `src/exgc96.py`, `src/exgc96_score.py`, `src/exgc96_recompute.py` (separate path: from raw rates and boost momenta, successive-pair exponents and three-parameter fits; it shares only the records).
- Records: `results/EX-GC96/records/` (12 single, 2 free-fall, 2 pair). States: `results/EX-GC96/states/`.
- Outputs: `EX-GC96_forecast.json` (frozen), `EX-GC96_results.json`, `EX-GC96_recompute.json`.
- Logs: `single_part1.log` (the hung 2-worker run), `single.log`, `pair_fail1.log`, `pair.log`.
