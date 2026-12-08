# EX-GC126 note — with a consistent spinor vertex, the TT spectral weight is positive (one gate clause fails on a too-strict floor)

2026-12-08 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC126_plan.md) (committed before the run) | PI go-ahead 19:16 UTC ("close gc125 then go ahead with the suggested next step"), default cap 2 core-h. Used **0.70 core-h** (99 records + one zone-edge evaluation), plus about 0.02 of development. Cloud, Linux, Python 3.13, numpy 2.x. PI CLOSED 2026-12-08 19:37 UTC ("close 126. I accept the results"); the PI accepted the reading despite the G0 floor clause. CVM, our construction.

## Result first

**P2 and P3 pass. G0 fails on one clause, so under the frozen rule the study is formally unresolved.**

- **The fix works.** With V_R written as the centred difference of the centre-placed metric perturbation, the zone-edge jump is −5.6e-17 (GC125: −0.0126).
  - The mass-independent tail is gone. The spinor correlators now fall by 5 to 9 orders of magnitude between τ = 4 and 32, instead of flattening at 1e-4.
  - The tail is now made of fermion pairs: effective energy at τ = 16 is 0.373 (m 0.1, ×), 0.344 (m 0.1, +) and 0.578 (m 0.2, ×), above 0.9 × 2m in all three (P3).
- **Positive spectral weight (P2).** All three spinor series keep one sign for every even τ in 4–30, and every Hankel window is positive semidefinite (min/max +1.5e-7 to +1.3e-6). The separate recompute gives the same with leading minors and Cholesky factorisation.
- **G0 fails on its resolution clause only.** For m 0.2 the correlator drops below 1e-10 × C(0) at τ ≥ 24 (C(32) = −1.2e-12). I set that floor in the plan as a resolution guard.
  - These values are still about four orders above double-precision round-off, and two independent summations (inverse FFT, direct cosine sums) agree on them.
  - The periodicity and imaginary-part clauses pass (edge jump 6e-17, imaginary parts ≤ 6e-18).
  - The registered verdict stands. Where the floor holds, P2 holds too: m 0.1 in both polarisations passes every clause, and m 0.2 passes on τ ≤ 22 (Hankel windows τ₀ = 4–10 are all positive, min/max ≥ 1.5e-7).

**Reading (mine, beyond the frozen rule).** The spinor-coupled counted fermion has positive TT spectral weight, so its norm is positive. The Hodge control (GC125) shows negative weight on the same exact lattice, so the test discriminates.
- Below the first Pauli–Villars (PV) threshold only these physical fermions contribute. Together with GC124 B3 (normal-residue graviton on the light cone in both polarisations at nonzero momentum, no other zero below 1.8μ), this is the evidence the paper's ghost check lacked.
- Formally the study is unresolved because of the G0 clause. Whether to accept the reading is the PI's call.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G0 | \|C(τ)\| ≥ 1e-10 \|C(0)\| for even τ ≤ 32; imaginary parts ≤ 1e-12; edge jump ≤ 1e-12 | m 0.2 below the floor at τ 24–32 (down to 2.4e-12 relative); imag ≤ 6e-18; jump −5.6e-17 | **FAIL** (floor clause) |
| P2 | each spinor series one sign for even τ 4–30, Hankel windows ≥ −1e-8 | one sign in all three; min/max +1.3e-6, +2.9e-7, +1.5e-7 | pass |
| P3 | E_eff(16) ≥ 0.9 × 2m | 0.373, 0.344 (≥ 0.18); 0.578 (≥ 0.36) | pass |

## Correlators

| series | C(0) | C(4) | C(8) | C(16) | C(24) | C(32) |
|---|---|---|---|---|---|---|
| spinor m 0.1 × | −0.508 | −9.6e-5 | −7.3e-7 | −1.2e-8 | −8.5e-10 | −2.0e-10 |
| spinor m 0.1 + | −0.995 | −1.4e-4 | −3.6e-7 | −6.5e-9 | −5.0e-10 | −1.0e-10 |
| spinor m 0.2 × | −0.508 | −9.2e-5 | −3.8e-7 | −1.7e-9 | −2.3e-11 | −1.2e-12 |
| (GC125, old vertex, m 0.1 ×) | −0.493 | −1.5e-3 | −3.4e-4 | −9.9e-5 | −5.8e-5 | −4.9e-5 |

## Correction to GC125's diagnosis

GC125 said "V_R is not 2π-periodic". More precisely:
- the Hodge vertex puts h at cell centres, which flips sign under t → t + 2π;
- GC116's V_R differenced h between integer sites, which does not flip;
- so each vertex alone gave a periodic response, but their cross term did not.

The consistent vertex, i sin(t_b) e^{iΣt/2}, agrees with GC116's to O(t²). The difference is t²/8 of the V_R block, about 3e-4 at t = 0.05. All GC116–124 numbers come from small external momenta (q ≤ 0.15), so they change at most at the 10⁻³ level of the V_R part. They are not recomputed here.

## What this means

The question was whether the CVM's tensor sector has a negative-norm (ghost) graviton partner below its regulator.
- Spinor-coupled counted fermions have positive spectral weight on an exact lattice, and the Hodge-coupled ones do not.
- The graviton itself has a normal residue on the light cone (GC124).
- Negative norm sits only in the PV regulator fields, at 2M ≥ 8μ, by construction.

This is consolidation of the paper's tensor sector, not a mechanism step. If you accept the reading, the paper can replace "the ghost check is narrow" with this result, and state the consistent vertex.

## Files

`spec/EX-GC126_plan.md`, `src/exgc126.py` (`VRp`, `respTp`), `src/exgc126_score.py`, `src/exgc126_recompute.py`, `results/EX-GC126/records/` (99), `edge.json`, `EX-GC126_results.json`, `EX-GC126_recompute.json`, `run.log`.
