# EX-GC101 — what does the gauge field count? A gauge-bound quantum meson (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC101_plan.md) (with pre-production implementation notes). PI go-ahead 03:23 UTC ("go ahead"), cap 1 core-h. Used 0.144 core-h in production plus about 0.03 in development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 13:24 UTC (Richard: "close gc101 and run 102").**

## Result in one paragraph

Mixed. Stage A passes: a geometric form of the counting rule, where every lattice variable is a count on a cell (fermion number on a site, electric flux through a face, magnetic circulation around a plaquette) and weights come only from the lapse and proper cell sizes, gives the covariant (GR) weight of every term in 1D, 2D and 3D, with no rescale. That removes GC99's caveat. Stage B, a quantum meson bound by a flux string (1D lattice Schwinger model, exact diagonalisation up to 22 sites), cleanly rules out GC99's literal flux weight N²: it would make the meson's gravitating charge 20–76% larger than its energy (Q₂/M = 1.20, 1.51, 1.76), and the frozen Eötvös test passes (B4). Universal fall for the geometric weight N⁰ is supported but not established at these sizes. The light and medium mesons give Q₀/M = 1.011 and 0.997 (within 2%), but the heavy meson gives 0.958, and lattice-spacing errors are 2–9%, so B2 and B3 fail as frozen. The B2 failure was disclosed as likely before production.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| A1 | U-geometric = covariant for mass, hop, contacts, E² (flux), B² (holonomy), d = 1–3, no rescale | sympy: all match (E² N^(d−1), B² N^(5−d)) | **pass** |
| A2 | geometric and GC99-literal E² weights differ in 1D and 2D, agree in 3D | 0 vs 2 (1D), 1 vs 2 (2D), 2 = 2 (3D) | **pass** |
| B1 | eigen residual ≤ 1e-9; Hellmann–Feynman vs N finite difference ≤ 1e-7; exact scaling identity ≤ 1e-6 | 1.2e-12; 9.3e-10; 5.1e-9 | **pass** |
| B2 | \|Q₀ − (E − L∂E/∂L)\| = \|a ∂E/∂a\| < 1% of E at the finest spacing, decreasing | decreasing everywhere, but 1.8–9.2% at Ns = 22 | **FAIL** (risk disclosed before production) |
| B3 | \|Q₀/M_∞ − 1\| ≤ 2% (continuum, infinite box) | m = 0.1: 1.011; m = 0.3: 0.997; m = 1.0: 0.958 | **FAIL** (heavy meson) |
| B4 | Q₂ − Q₀ = 2W exactly; W/E ≥ 0.1; \|η(c = 2)\| ≥ 10 × \|η(c = 0)\| | identity 2e-16; W/E 0.38, 0.25, 0.12; η 0.558 vs 0.053 (10.4×) | **pass** |

## Readings

- **Box kinetic energy gravitates as forecast.** For m = 0.1 and 0.3, Q₀ − E at L = 6, 8, 10 matches twice the box kinetic energy 2(E(L) − M_∞): 0.272/0.288, 0.164/0.165, 0.104/0.106 (m = 0.1, recompute). κ_Q/3κ_E = 0.958 and 0.996 (scorer). That is the E(1 + v²) of GC86, now for a quantum bound state.
- **The heavy meson (m = 1) is the problem.** Its continuum E(L) is not monotone in L (2.496, 2.478, 2.479), the 1/L² box fit has residual 4e-3, and its Q₀ extrapolation is unstable: 0.958 (scorer), 0.952 and 0.998 (two recompute variants). Its box kinetic energy is small, so other finite-size effects (open boundaries, string near walls) dominate. Unresolved.
- **The continuum energy itself is robust:** the plain and improved-mass (m − g²a/8) lattices agree within 0.1–0.3% after extrapolation. The fragile quantity is Q₀ = E − a∂E/∂a, whose continuum limit carries the derivative.
- **The size of the rejected alternative dwarfs the uncertainty.** Across all methods Q₀/M lies in 0.95–1.03, while the N² weight gives 1.20–1.76 and the c = 1 control 1.08–1.38.

## Separate recompute

`src/exgc101_recompute.py`: continuum from the improved-mass runs (quadratic over Ns = 18–22) and from the plain runs (linear over Ns = 20–22), Q rebuilt from stored pieces, infinite box from L = 8 and 10 only. Q₀/M = 0.994 / 1.025 (m = 0.1), 0.982 / 1.004 (m = 0.3), 0.952 / 0.998 (m = 1.0). The spread, about ±3%, is the honest uncertainty on universal fall here.

## What this means for the mechanism

1. **The counting rule now has a clean statement:** every lattice variable is a count on a cell of definite dimension, and its energy weight is the lapse times proper geometry. This gives GR's weights for fermions, contacts, electric flux and magnetic circulation in every dimension, with nothing fitted and no rescale. Second-order scalars are not counts and stay excluded (GC99).
2. **The gauge field counts flux.** A body bound by a gauge string gravitates with its energy (to about ±3% here) when flux energy is counted geometrically, and would gravitate 20–76% too strongly under GC99's literal reading. In 3D the two readings coincide, so GC98's light results are unchanged.
3. **A quantum bound state's internal and centre-of-mass kinetic energy gravitate together as E(1 + v²)**, consistent with GC86.

## Caveats

- Exact diagonalisation limits the lattice to 22 sites; lattice-spacing errors are several percent, and the infinite-box limit for the heavy meson is not settled. Larger sizes (DMRG or tensor networks) would settle B2 and B3.
- Active charge only; passive and inertial mass were not measured for this body.
- The vacuum's own N-dependence is subtracted, not explained.
- Stage A's fermion entries share their scaling count with the rule (as in GC99); the gauge entries are derived from the action.

## Files

- Code: `src/exgc101_stageA.py`, `src/exgc101.py`, `src/exgc101_score.py`, `src/exgc101_recompute.py`.
- Records: `results/EX-GC101/records/chain_Ns{12..22}.json` (plain and improved-mass cases).
- Outputs: `EX-GC101_stageA.json`, `EX-GC101_results.json`, `EX-GC101_recompute.json`, `run.log`.
