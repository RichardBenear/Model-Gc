# EX-GC98 — can light be counted by the same rule as matter? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC98_plan.md) (with pre-production implementation notes). PI go-ahead 02:32 UTC ("ok go ahead"), cap 0.5 core-h. **PI CLOSED 2026-12-04 02:47 UTC** (Richard: "close 98"). Used 0.025 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory.

## Result in one paragraph

All scored predictions pass. The site-count rule R1, which counted matter correctly in GC97, gets light wrong. It weights the magnetic (plaquette) energy N⁴, so light travels as N³ and bends by a factor of 3:
- measured speed exponent 3.008;
- bending ratio 2.99–3.12 against the k = 1 eikonal.

The two-cell-coincidence rule R2 gives light exactly GR's behaviour:
- speed exponent 2.005;
- bending 1.98–2.06;
- R2 is the covariant weighting in 3D, and in 2D it is the covariant weighting up to a canonical rescaling.

The R1/C bending ratio is 1.513–1.515 at every impact parameter, which is the forecast 3/2. The R2/C ratio is 0.998–1.000. So matter's hops and masses are counted by the sites they touch, while light's energy is counted as two-cell coincidences. The two rules agree for hops and disagree for one-site masses and multi-site terms. There is no single counting rule for matter and light yet.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| A1 | covariant Maxwell weights E² N^(d−1), B² N^(5−d), speed² N⁴; R1 speed N³ (bending 3); R2 speed N² (2); R2 = C in 3D, and in 2D up to a canonical rescaling E → N^½E | derived (sympy): exactly as forecast | **pass** |
| B1 | flat energy ≤ 1e-6; ∇·E preserved ≤ 1e-12; deflection changes ≤ 5% from h = 0.25 to 0.125 | 3.8e-16; ≤ 2.3e-14 (interior); 3.8–4.1% | **pass** |
| B2 | speed exponent C 2.00, R1 3.00, R2 2.00 (± 0.05, h = 0.125) | 2.005, 3.008, 2.005 | **pass** |
| B3 | bending ratio C, R2 2.0 ± 0.1; R1 3.0 ± 0.15 at b = 6, 8, 10 (h = 0.125) | C 1.979, 2.016, 2.062; R2 1.976, 2.013, 2.061; R1 2.994, 3.051, 3.124 | **pass** |

The ratios rise slightly with b in the same way for every rule (+4% from b = 6 to 10). That is a wave-optics or profile-averaging effect common to all three, not a rule difference: R1/C = 1.513, 1.514, 1.515, and R2/C = 0.998, 0.999, 1.000. The separate recompute uses a different window and endpoint slopes, with θ_Newton by quadrature on the analytic well. It gives ratios within 0.003 and speed exponents within 0.009 at h = 0.125. The quadrature and gridded θ_Newton agree to 1e-5 relative.

## What this means for the mechanism

1. **Light fixes the counting of field energy.** 37B's light-speed rule (N²) is reproduced only if each field-energy term counts as a coincidence of two cell events, with a cell ticking at the geometric mean of its corners: a link coinciding with itself, and a plaquette with itself. Counting every site touched (R1) would make light bend 1.5 times too much.
2. **Matter and light currently need different counting.**
   - GC97: a fermion mass is a one-site event (N), and a hop is a two-site event (N_xN_y). R2 agrees for hops but would give a mass N².
   - Light's plaquette must be a two-cell event, not a four-site one.
   - A unified rule must produce: mass → N, hop → N², link energy → N², plaquette energy → N² (3D), and a four-fermion contact → N⁴ (3D).
   - One candidate pattern: every term's weight is N^(number of elementary two-site coincidences it contains). A mass has "half" a coincidence (one site), and a plaquette's energy is one coincidence between two links. That is a guess, not tested here.
3. **For a gauge-bound body** (GC97's suggestion), the gauge field's energy should be counted with R2, which is covariant in 3D. Its fermion terms are counted with R1 (hops and masses), which is also covariant. So a 3D gauge-bound body built that way would fall universally by construction. The open question is no longer the weights but whether one rule produces them all.

## Deviations and notes

- **Speed test geometry:** the whole box has uniform N, instead of an adiabatic step into a uniform region (implementation notes, before production).
- **Gauss check:** on interior nodes outside the sponge, because the sponge's scalar damping does not preserve ∇·E (implementation notes).

## Files

- Code: `src/exgc98_stageA.py`, `src/exgc98.py`, `src/exgc98_score.py`, `src/exgc98_recompute.py` (separate path).
- Records: `results/EX-GC98/records/` (2 flat, 6 speed, 18 bending).
- Outputs: `EX-GC98_stageA.json`, `EX-GC98_results.json`, `EX-GC98_recompute.json`, `run.log`.
