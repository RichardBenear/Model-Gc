# EX-GC122 Stage 1b: pre-run note (implementation, gates, frozen definitions)

2026-12-06 | EXPLORATORY | Claude | Richard chose "Both: paper design, then 1b run" on the decision card (13:58 UTC). CVM, our construction. Plan: `spec/EX-GC122_stage1b_plan.md`. This note fixes everything the plan left open, and lists every departure from it, before any production run.

## Code

- **Engine** `src/exgc122b_nb.py` is a copy of the Stage 1a engine `exgc122_nb.py`, which stays unchanged. It adds four things:
  - **Marked worldline.** It is stored as `wl[t]`, one vertex per slice.
    - (6,2) is rejected on a worldline vertex.
    - (3,2) is rejected on a worldline edge (wl[t], wl[t+1]).
  - **Particle move.** It is a sixth move type, chosen with probability 1/6.
  - **Counted weight.** The weight is e^(−Mc X), with X = Σ_t n(wl[t]). Every move adds Mc·ΔX to its action change.
  - **Dry-run mode.** Every move has a mode that returns ΔX without changing anything. It is used for exact enumeration.
- **Driver** `src/exgc122b_run.py`, **scorer** `src/exgc122b_score.py`, **G_eff** `src/exgc122b_geff.py`. All three are committed with this note.

## Departures from the plan (disclosed)

1. **(4,4) restriction dropped.** The plan said (4,4) moves "on a worldline spatial edge" should be rejected. A (4,4) move deletes only a spatial edge, and the worldline has no spatial edges, so no restriction is needed. (2,3) and (2,6) delete no vertex and no timelike edge either.
2. **Particle proposals are not symmetric.** The plan said "symmetric proposals". The proposal picks a slice s uniformly, then one of the deg(v) same-slice neighbours of v = wl[s] uniformly. That is not symmetric, so the acceptance carries the Hastings factor deg(v)/deg(w) · e^(−Mc ΔX). Gate C2p verifies it exactly.
3. **Coupling (i) is run as Mc = 0.** Its weight e^(−M T) is a constant, so its runs use the same code path as M = 0 with a different seed. B0 therefore checks only that two seeds agree statistically and that the marked-worldline machinery is consistent. It is not an independent code path.
4. **Normaliser n̄.** The runs use Mc = M / 10.75. Here 10.75 = 2⟨N3/N0⟩ from the Stage 1a4 k0 = 4, 16k records; this is the exact all-vertex mean of n. The plan defines n̄ as the mean of n(v_t) at M = 0. So the scorer converts each run to the plan's M = Mc · ⟨X/T⟩ measured at M = 0. All slopes are quoted in that M.
5. **Run length.** The plan's figure of 0.6 core-h for a job of 10⁵ + 10⁵ sweeps was wrong: Stage 1a4 took 1.16 core-h per 2×10⁵ sweeps at 16k. To stay inside the 10 core-h cap:
   - **Base state, once per seed.** Each seed has the Stage 1a4 preparation run once: 2000 sweeps at k0 = 3, 5000 tuning sweeps at k0 = 4, and 95,000 frozen sweeps, about 1.0×10⁵ in all.
   - **Worldline placed and state saved.** A worldline is then placed through it and the state is saved.
   - **M jobs branch from that state.** Every M job starts from the saved state with 20,000 equilibration sweeps at its own M, then 50,000 measurement sweeps with a sample every 10 sweeps (5000 samples).
   - **Correlation between jobs.** The M jobs of one seed share the base geometry, so they are correlated. The seed spread enters the error (see Scoring).
6. **The worldline reweights the M = 0 ensemble.** Even at M = 0, a triangulation is weighted by the number of worldlines it carries. All comparisons are against M = 0 *with* the worldline, so this is part of the reference, not a bias.

## Frozen definitions

- **A sweep** is 16,000 attempted moves of all six types.
- **Samples kept:** N3 within 2% of 16,000.
- **Deficit observables.**
  - A_r is the number of spatial triangles in slice t that touch the slice-graph ball of radius r − 1 around v_t, for r = 1, 2, 3. So A_1 = q(v_t).
  - Each A_r is averaged over the 64 slices in every sample.
  - δ_r = 2π(1 − A_r(M)/A_r(0)), where A_r(0) is the M = 0 coupling-(ii) mean over both seeds.
  - The local δ = 2π − qπ/3 is also reported.
- **G_eff** (`exgc122b_geff.py`, method note in its docstring):
  - **Effective action.** S = (1/Γ) Σ (ΔN2)²/(N2 + N2′) is matched to (1/32πG) ∫ Ȧ²/A dt, with A = (√3/4) N2.
  - **Slice spacing** dt comes from V3 = N3/(6√2) = dt · (√3/4) Σ N2.
  - **Γ** comes from the precision matrix of the aligned N2 profiles over the bulk slices (mean ≥ 5% of the peak), with the total-volume mode projected out.
  - **GR forecast:** dδ/dM = 8πG_eff/dt = Γ(√3/4)/(2 dt²).
  - **First attempt had the wrong sign.** The first version did not project out the total-volume mode and gave the wrong sign on the 1a4 records. The fixed-volume constraint makes that mode stiff. Fixed before any 1b run.
  - **Calibration on the Stage 1a4 records** (k0 = 4, 16k, no worldline): 1/Γ = 0.0542 ± 0.0019, Γ = 18.4, dt = 0.764, 8πG_eff = 5.22, GR slope **6.84 rad per unit M** (±3.4%). The near-neighbour structure is clean: 1/Γ_t is flat across the blob, the next-nearest terms are about 0, and the diagonal is about 2/Γ. The score uses the Stage 1b M = 0 runs, as the plan says.
- **Scoring** (`exgc122b_score.py`, frozen):
  - **Errors.** Each run's error comes from 10 batch means. The two seeds are combined with error max(√(e_A² + e_B²)/2, |m_A − m_B|/2).
  - **B0.** For A1, A2, A3, X/T and N0/N3: every |z| ≤ 2.
  - **B1.** A weighted linear fit of δ₂ against M over M = 0, 0.05, 0.1 is compared with the fluctuation–dissipation value −Cov(δ₂, X/n̄) at M = 0. Pass if they agree within 2σ combined.
  - **B2.** δ₂ must increase strictly over all five M values, and every residual of a linear fit over M ≤ 0.2 must be within 2σ.
  - **B3.** Pass if slope / GR slope is outside [0.5, 2].
  - **C1.** No failure in any record.

## Gates (run 2026-12-06, cloud)

- **C2x, weight bookkeeping (deterministic).**
  - Test: for random proposals of all six move types, the dry-run ΔX is compared with the actual change in X after acceptance, together with ΔN0, ΔN3 and worldline integrity.
  - Size: about 90,000 accepted moves at T = 3, 8 and 16.
  - Result: **0 mismatches.** `results/EX-GC122/stage1b/gate_dx.json`.
- **C2p, particle move (deterministic).**
  - Setup: on 6 frozen triangulations (T = 3 and 4, Mc = 0 to 1), all valid worldlines are enumerated. The exact transition matrix is then built from the engine's own acceptance code.
  - **Result: detailed balance holds to ≤ 4×10⁻¹⁵,** every move has a reverse, and every row sums to ≤ 1. The worldline graph is connected (checked at T = 4, Mc = 0.6).
  - Secondary sampling check: the histogram χ² passes in 5 of 6 cases. The one exception (T = 4, Mc = 0.6, acceptance 2.5%) has χ² − dof of 45, then 48 at 4× the statistics, so it does not grow with sampling and is not a bias. `gate_p.json`.
- **C2b, joint target (statistical).**
  - Setup: T = 3, Mc = 0.3, macrostates (N0, N3, X). There are four relation families: 26/62, 23/32, 44 and particle. Each family has 800 to 2900 relations, so this is far more sensitive than Stage 1a's 150.
  - **Result: no family shows a bias** (mean z between −0.01 and +0.03, all within 1.8σ of 0). But χ²/dof is 1.0 to 1.13, and in each of three runs one family exceeds the bound dof + 2√(2 dof) narrowly. It is a different family each time:

  | run | 26/62 | 23/32 | 44 | particle |
  |---|---|---|---|---|
  | 40 chains, burn 2×10⁴ (pilot thresholds) | 1.02 ✓ | 1.05 ✓ | 0.97 ✓ | 1.07 ✗ |
  | 80 chains, burn 2×10⁴ (gate of record) | 1.08 ✓ | 1.13 ✗ | 1.05 ✓ | 1.03 ✓ |
  | 80 chains, burn 2×10⁵ (start-transient test) | 1.05 ✓ | 0.99 ✓ | 1.13 ✗ | 1.03 ✓ |

  **Reading.**
  - The bound treats the relations as independent. They are not: relations share states and enumerations. So the true scatter of χ² is wider than the bound assumes, and a narrow miss that moves between families is what that predicts.
  - A real error in one move type would stay in that family and grow with statistics.
  - Together with the exact C2x and C2p, I judge the engine correct. This is recorded as **C2b: narrow statistical miss, not localised (disclosed)**.
  - Thresholds for using a relation: both states need ≥ 2000 samples and ≥ 200 enumerations, and the summed move counts on each side must be ≥ 200. They were set after a 20-chain pilot in which states with about 4 enumerations gave biased logs of small counts.
- **Final engine.** The gate of record was rerun on the final engine, after the faster particle move. It gave identical χ² values in every family. `gates.json`; the pilot and the burn-in test are in `gates_40chain_pilot.json` and `gates_burn200k.json`.
- **C1b.** check_nb, check_manifold and worldline integrity pass at the end of every gate chain and along a T = 8 run with Mc = 0.3 (30 checks over 3×10⁶ moves).

## Budget

- **Speed test** (cloud, one core, `bench.json`): 0.0258 s per sweep without the worldline, 0.0316 s with it, and 0.020 s per measurement. A first particle move cost twice that; it was rewritten to use two vertex stars instead of about six, giving identical results on the same random stream.
- **Estimate:** 2 base jobs × 0.73 core-h + 12 M jobs × 0.64 core-h = **9.2 core-h on cloud timing.** Stage 1a4 ran at 0.8–0.9× cloud time per sweep on the PC with 5 workers, so about **8 core-h** is expected on the PC with 8 workers.
- **Cap and stop.** Cap 10 core-h (the plan's request). The in-run stop is at 9.5 core-h of summed busy-job time: completed jobs plus running heartbeats, never wall time × workers.
- **Job order.** Coupling (ii) runs go first, in the order M = 0, 0.05, 0.1, 0.2, 0.4, both seeds. The coupling (i) runs go last.
- **Records.** Records checkpoint every 10,000 measurement sweeps. Base states (.npz, about 2 MB each) stay out of git; their SHA-256 is in the base records.
