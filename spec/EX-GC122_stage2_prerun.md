# EX-GC122 Stage 2 pre-run note (code frozen before production)

2026-12-07 | EXPLORATORY | Claude | CVM, our construction. PI go-ahead on decision card 01:31 UTC ("Run all of Stage 2, cap 40"): PI PC, cap 40 core-h, in-run stop 38. Plan: `spec/EX-GC122_stage2_plan.md` (forecasts frozen there; nothing below changes them).

## Code (committed with this note)

- `src/exgc122s2_run.py`: driver.
  - **Jobs.** E (k₀ = 0, 6 replicas × 2 M), R (k₀ = 4, 4 × 2), UV (300 single moves), F (k₀ = 0 + N_f flavours, 6 × 2). Every job prepares its own base state from its own seed.
  - **Scheduler.** One subprocess per job, with no multiprocessing Pool.
  - **In-run stop.** At 38 busy core-h. "Busy" counts finished records, plus running heartbeats, plus records of crashed jobs.
  - **Delayed acceptance.** `da_block`: B = 50 sweeps of the reversible base kernel, then accept with min(1, e^(N_f ΔSTr F)), restoring a snapshot on rejection.
- `src/exgc122s2_dk.py`: the counted Dirac–Kähler operators.
- `src/exgc122s2_calib.py`: the calibration and the frozen N_f rule.
- `src/exgc122s2_score.py`: the scorer.
- `src/exgc122s2_recompute.py`: a separate analysis path (bootstrap over replicas, pooled within-replica covariance for 1/Γ, per-replica c_K, move-type means for k₀_ind).
- `src/exgc122s2_gates.py`: gates D1 and D2.

**Schedule as frozen.**
- **Base preparation.** Seeded blob, then 2,000 sweeps at k₀ = 3 with k₃ tuning, then 5,000 at the arm's k₀ with tuning, then 13,000 at fixed k₃, then the worldline is placed.
- **E/R jobs.** 10⁴ equilibration sweeps, then 5×10⁴ measurement sweeps, with a geometry sample every 20 sweeps and a fermion sample (F at the 3 masses, K, N₀, N₃) every 200.
- **F jobs.** 10⁴ + 5×10⁴ sweeps of the composite chain, sampled at every block end.
- **F-arm in-run gate.** If equilibration block acceptance is below 15%, the job writes a record flagged `low_acceptance` and the scorer drops it.
- **Phase 2 conditions.** Phase 2 starts only if A2 is resolved (`calib.json`) *and* gate D2 has passed (`gates.json`). If D2 is not yet in place when the calibration finishes, Phase 1 continues, and the driver is restarted for Phase 2 (it is resumable at job level).

## Gates (cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1)

**D1, pass.** On an 8k, k₀ = 0 configuration:
- d₁d₀ = d₂d₁ = 0 exactly;
- Σq_e = 6N₃ and Σn_v = 4N₃;
- symmetry error 8.9e-16;
- the Dirac–Kähler reduction ½Σ_p ln det = ln det L₁ + ln det L₃ has relative error 0 at all three masses.

**D2, delayed acceptance against reweighting** (T = 8, N₃ ≈ 400, N_f = 25).
- **First version: a design bug, not the gate of record.** The two chains were prepared separately, so each had its own tuned k₃, which means a different target. It failed (z(N₀) = 19).
- **Fixed version.** The DA chain continues from the reweighted chain's final state. Run 1 (12,000 samples): reweighting shifts N₀ by −5.1σ and STr F by +15σ, so the gate has power. The DA chain agrees with the reweighted one for STr F (z = 1.25) and N31max (−0.95), but **N₀ misses narrowly (z = −2.01 against the bound 2)**.
- **Change made after seeing run 1, disclosed.** The D2 of record pools run 1 with two further independent runs (seeds 191 and 291, 16,000 samples each), by inverse-variance pooling of the DA − reweighted differences. Pass requires |z| ≤ 2 for all three observables, and a pooled shift of at least 3σ.
- **Why this is acceptable.** D2 is a sampler check, not a forecast, and Stage 1b showed that single-run batch-mean errors in this engine are too small by up to 2×.
- **If the pooled D2 fails,** Phase 2 does not run.

**Smoke tests (cloud, scratch, not recorded).**
- Every job type ran with a tiny schedule.
- The scheduler ran a full Phase 1 with 3 workers.
- The calibration rule ran and correctly blocked Phase 2 when A2 was unresolved.
- The scorer and recompute ran end-to-end on dummy F records.

## Platform and resources

- **Platform.** PI PC: Windows, Python 3.13.2, numpy 2.2.4, scipy 1.16.1, numba 0.68.0, 8 workers.
- **Threads.** BLAS threads are set to 1 per job.
- **RAM.** Under 0.5 GB per job.
- **Outputs.** Records `results/EX-GC122/stage2/run_*.json` (about 0.5 MB each), `calib.json`, `ledger.json`, `run.log`. No state files are written.

## Usage

```
cd C:\Users\rbene\Documents\GravityStudy\Model-Gc
git pull
set MODELG_WORKERS=8 && python src\exgc122s2_run.py
python src\exgc122s2_score.py
python src\exgc122s2_recompute.py
```
