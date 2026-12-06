# EX-GC122 Stage 1b: result note (heavy test particle on a marked worldline)

2026-12-06 | EXPLORATORY | Claude | CVM, our construction. **PI CLOSED 2026-12-06 20:12 UTC** (Richard: "close 122 1b").
- **Specs, committed before the run:** plan `spec/EX-GC122_stage1b_plan.md`; pre-run note `spec/EX-GC122_stage1b_prerun.md`; scorer `src/exgc122b_score.py`; recompute `src/exgc122b_recompute.py`.
- **Run:** on the PI's PC with 8 workers, from 07:34 to 09:32 local.
- **Compute:** **9.25 core-h** of summed job time against a cap of 12. The PI raised the cap from 10 at 16:16 UTC.
- **Cloud work beforehand:** gates and the speed test, about 0.5 core-h.

## Result

**A counted mass weight does make cells go missing around the particle, but at about 0.25–0.4 of 2+1 GR's amount, and all of it is linear response.**
- **Linear in M.** The coarse-grained deficit δ₂ grows smoothly and monotonically with M.
- **Matches fluctuation–dissipation.** Its small-M slope equals the value predicted from M = 0 fluctuations alone: 2.66 against 2.67.
- **Compared with GR.** The slope is 0.39 of the slope 8πG_eff/dt that 2+1 GR predicts with G_eff calibrated from the same ensemble.
- **Scoring.** B1, B2, B3 and C1 pass as scored.
- **B0 fails.** The B0 control compares two runs that use identical code and differ only in seed. They disagree by up to 2.8σ, so the quoted error bars are about 2× too small. With realistic errors, B3's margin is narrow: the ratio is 0.39 ± about 0.15 against the 0.5 boundary.

| | Forecast | Measured (scorer) | |
|---|---|---|---|
| B0 | Coupling (i) M = 0.4 agrees with M = 0, \|z\| ≤ 2 for A1, A2, A3, X/T, N0/N3 | z = 2.81, 2.66, 1.90, 2.73, 0.09 | **fail** |
| B1 | Small-M slope of δ₂ = FDT value within 2σ | 2.66 ± 0.51 against 2.67 ± 0.12 | **pass** |
| B2 | δ₂ increases strictly; linear within 2σ for M ≤ 0.2 | 0, 0.28, 0.47, 0.66, 1.54; residuals ≤ 1.5σ | **pass** |
| B3 | Slope differs from 8πG_eff/dt by more than a factor of 2 | 2.66 against 6.83: ratio **0.39** | **pass (narrow; see B0)** |
| C1 | Valid manifold and worldline throughout | 0 failures, 12 runs and 2 bases | **pass** |

The M values are the plan's M, M_plan = Mc · ⟨n(v_t)⟩ at M = 0, giving 0, 0.090, 0.180, 0.360 and 0.719. The nominal values were 0, 0.05, 0.1, 0.2 and 0.4; see Finding 2.

**Recompute** (`recompute.json`; separate errors, fit, reweighting and linear algebra):
- unweighted slope 2.30;
- FDT by covariance 2.67, and by direct reweighting of the M = 0 samples 2.60 at M = 0.05 and 2.53 at M = 0.1;
- GR slope 6.77 (median 1/Γ);
- ratio 0.34;
- B0 z values 2.4–3.3 with τ_int errors, so the same verdicts.

## Findings

1. **The response is entropic linear response.**
   - The FDT check (B1) is an identity of the ensemble, so B1 passing only shows that the runs sample the reweighted ensemble correctly.
   - What has content is the size. The fluctuation covariance of a vertex's local area with its cell count sets the slope.
   - Every deficit measure gives 0.23–0.39 of the GR slope:

     | Measure | Small-M slope (ratio to GR) | All-M slope (ratio to GR) |
     |---|---|---|
     | δ₁ | 2.37 (0.35) | 1.74 (0.25) |
     | δ₂ | 2.63 (0.39) | 2.04 (0.30) |
     | δ₃ | 1.83 (0.27) | 1.56 (0.23) |

   - **Reading:** same order as GR, but not equal; the plan forecast a factor of more than 2. Both quantities are fluctuation quantities of the same lattice. So the closeness may be generic, and not a sign that the counted weight carries G.
2. **The worldline sits on high-coordination vertices.**
   - ⟨n(v_t)⟩ at M = 0 is 19.33. The all-vertex mean 2N3/N0 is 10.75.
   - A worldline needs timelike links up and down, so the number of worldlines through a vertex grows with its coordination. That weights high-degree vertices.
   - So the M = 0 reference particle already sits at an angle excess: local δ = 2π − qπ/3 = −1.39, with q = 7.3.
   - Mass pushes it toward lower-coordination vertices: q = 5.8 and δ = +0.18 at M_plan = 0.72.
   - Relative to a typical vertex (q ≈ 6), most of the measured "deficit" undoes this entropic excess. The plan's δ_r is relative to the M = 0 particle, as frozen.
   - This also means the normaliser 10.75 frozen in the pre-run note was 1.8× too small. The scorer's conversion to M_plan handles that, as planned.
3. **It is not yet separated whether the particle selects existing low-coordination spots or the geometry deforms around it.**
   - X/T falls from 19.3 to 13.9 at M_plan = 0.72, while the global N0/N3 is unchanged.
   - Telling selection (the particle hopping to existing low-coordination vertices) from geometry response (cells actually removed) needs a run with particle moves frozen. That run is not done.
4. **The error bars are about 2× too small.**
   - The four runs of the M = 0 ensemble (coupling (ii) M = 0 and coupling (i) M = 0.4, two seeds each) scatter about 2× more than their batch-mean errors in every observable.
   - The two coupling (i) runs both sit high: A2 is 29.8 and 29.3, against 28.6 and 28.6.
   - The cause is slow geometry correlations (blob shape and position) beyond the 5000-sweep batches, compounded by the M jobs of a seed sharing one base state. B0 detects exactly this.
   - Doubling the errors leaves B1 and B2 passing and makes B3's margin about 1σ.
5. **G_eff.** The Stage 1b M = 0 runs give 1/Γ = 0.0541 ± 0.0025, Γ = 18.5, dt = 0.765 and 8πG_eff = 5.23, so the GR slope is 6.83 ± 0.32 rad per unit M. That is the same as the Stage 1a4 calibration (6.84), so the worldline does not change the volume-profile fluctuations.

## Reading (against the frozen readings)

- **Frozen reading for "B1 and B2 pass, B3 passes".** A counted matter weight makes mass remove cells, but the amount is set by lattice entropy, not by G.
- **The data support the first half.**
  - Cells are removed.
  - The amount follows from M = 0 fluctuations.
- **They support the second half only weakly.**
  - The amount is 0.25–0.4 of GR's, a factor of 2.5–4 below.
  - With realistic errors that is about 1σ from the plan's factor-2 boundary.
  - It is not shown that the counted coupling reproduces δ = 8πGM, so the paper argument (no static source without the constraint) is not contradicted.
  - Nor is it shown that the counted coupling misses GR by a large factor.
- **For the programme.** Mass removing cells is achievable with a counted weight, but here it is an entropic preference of the particle for low-coordination vertices, of the same order as GR. Whether that order-of-magnitude agreement is more than coincidence is the open question.

## Deviations (disclosed)

- **B0 failed.** The error estimates are too small (Finding 4). Nothing is re-scored; the realistic-error discussion above is post hoc.
- **Driver stopped by hand.** The driver's hard-coded stop (9.5 core-h) would have terminated the four M = 0.4 jobs, which cannot resume. After the PI's pre-approval of 2 more core-h, the driver process alone was stopped at 09:17 local, before 9.5. The four busy workers finished their jobs and wrote complete records. `run.err` holds four BrokenPipeError tracebacks from the orphaned workers trying to report to the stopped driver after writing their records. The ledger was written from the records.
- **Normaliser.** n̄ was frozen at 10.75, against a measured 19.33 (Finding 2). The plan's M is recovered as planned.
- **C2b gate.** The joint statistical gate had a narrow, non-localised χ² miss (pre-run note).

## Next steps (suggested, not started)

1. **Selection or deformation (about 2 core-h).** Rerun M_plan = 0.36 and 0.72 with the particle frozen at the worldline position after equilibration at that M, and see whether the geometry around a fixed worldline keeps its deficit.
2. **Better errors.** Use independent base states per job, or longer runs, before any physics claim on the ratio.
3. **Constraint design (`spec/EX-GC122_constraint_design.md`).** Locally causal triangulations remain the route to imposing the local constraint. With the ratio of the same order as GR, it is worth asking whether summing over the local lapse moves the ratio toward 1.
