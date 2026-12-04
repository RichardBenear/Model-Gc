# EX-GC102 — does the counted vacuum make N a field in time? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC102_plan.md) (with pre-production implementation notes). PI go-ahead 13:24 UTC ("close gc101 and run 102"), cap 0.5 core-h. Used 0.042 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 14:05 UTC (Richard: "go ahead with GC103 and close gc102").**

## Result in one paragraph

All scored predictions pass. The counted Dirac–Kähler vacuum gives N a time stiffness κ_t of the normal sign at every wavelength and mass tested, unlike GR, where the same mode's time term has the opposite sign (Einstein–Hilbert on the counted metric: −6ḟ² − 2(∇f)²). A uniform change of N creates matter pairs only through the mass term, so κ_t(0) ≈ 0.1–0.18 m² and vanishes as m → 0, while the spatial stiffness K = 4.85–4.86 barely moves. The formal long-wave speed c_N = √(K/κ_t(0)) is therefore far above light speed: 14, 28 and 52 (lattice units) at m = 0.5, 0.2 and 0.1. But the frequency this would give an N-wave, ω_N ≈ 3–16, lies far above the matter's pair threshold (0.2–1.2) at every wavelength. So N has no propagating mode below the threshold. On matter's time scales it adjusts to its sources adiabatically, which is effectively instantly, the way GR's constrained scalar sector does, although here it is a very stiff field rather than a constraint. This was disclosed from the development run before production.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | EH on the counted family: −6ḟ² − 2(∇f)² | exactly (24 f f̈ integrated by parts, no remainder) | **pass** |
| S2 | static K reproduces GC90 (4.859, 4.851 at L = 32) within 1e-3 | 4.8585, 4.8514 | **pass** |
| S3 | κ_t > 0 for every (m, L, j); ω-fit path within 1e-4 | min κ_t 1.7e-3 > 0; fit agrees to 5.8e-7 | **pass** |
| S4 | κ_t(0; m = 0.1)/κ_t(0; m = 0.5) < 0.2 | 0.072 (pure m²: 0.04; κ_t(0)/m² = 0.18, 0.15, 0.10) | **pass** |
| S5 | c_N(0.2) > 1; c_N(0.1) > c_N(0.2) > c_N(0.5); L = 24 → 32 change < 2% | 51.8, 28.3, 13.9; change 1.9%, 0.4%, 0.006% | **pass** |

**Separate recompute.** κ_t(0) rebuilt from scratch with the 8 × 8 Dirac–Kähler Bloch Hamiltonian over the full 3D momentum grid, using only the mass operator as the pair-creating part (dH/dN = 2H − mΓ for a uniform N). It agrees with the block route to 2e-14 at every (m, L), which also confirms that the mass term is the only source of κ_t(0).

## Per-mode numbers (L = 32)

| m | K | κ_t(0) | c_N | ω_N at j = 1, 2, 4, 8 | smallest pair gap |
|---|---|---|---|---|---|
| 0.1 | 4.860 | 0.00181 | 51.8 | 6.95, 9.62, 12.3, 16.1 | 0.32–0.65 |
| 0.2 | 4.859 | 0.00606 | 28.3 | 4.95, 8.02, 11.4, 15.7 | 0.40–0.48 |
| 0.5 | 4.851 | 0.02505 | 13.9 | 2.68, 5.08, 8.84, 14.0 | 1.04–1.17 |

κ_t(k) grows with k (from 0.004 to 0.04 at m = 0.1), so the formal dispersion bends over; ω_N rises roughly like √k̂ at larger k. Π_ren(k = 0) = 0 to 1e-14, as local normal ordering requires.

## What this means for the mechanism

1. **N is not GR's opposite-sign mode.** A counted lattice vacuum cannot produce the Einstein–Hilbert sign for N's time term, because N enters the Hamiltonian without time derivatives and the induced inertia is a sum of positive terms. So the counted theory is not GR in the scalar sector at the level of the action.
2. **But it behaves like GR's scalar sector where it matters.** N's response is so stiff that any N-wave would sit far above the matter's own excitation energies. Below that threshold N follows its sources instantly, which is what GR's constrained Newtonian potential does. The lighter the matter compared with the lattice cutoff, the more extreme this becomes (c_N ∝ roughly 1/m), so in the physical limit, matter far lighter than the cutoff, N is effectively instantaneous.
3. **So N carries no gravitational radiation of its own below the threshold.** GR's waves are tensor modes, which this N-only model does not contain; GC52–GC58 already showed that dynamics needs more than N (the shift, and beyond). This study supports keeping N as the instantaneous "potential" part and looking for the radiative part elsewhere.
4. **The superluminal c_N is not a signal speed.** It is the slope of a low-frequency expansion that does not describe a real wave here. Whether anything travels faster than light would need the full response above the pair threshold, which is absorptive (pair creation), and is not computed.

## Caveats

- One vacuum (counted DK sea, rule G). The scalars of GC90's mixture are excluded (GC99).
- Linear response; the regime above the pair threshold is not followed.
- Lattice units: c_N depends on m in lattice units, and the cell-rate rule changes K by about a factor of 2 (GC90), which would change c_N by about √2.
- κ_t from the sea alone; no Ṅ terms exist for count variables (assumed in the plan, consistent with the half-density construction).

## Next

The radiative part of gravity: what in the counted construction propagates at light speed and carries energy away (the shift and transverse tensor sector), building on GC52–GC58.

## Files

- Code: `src/exgc102_stageA.py`, `src/exgc102.py`, `src/exgc102_score.py`, `src/exgc102_recompute.py` (separate path).
- Records: `results/EX-GC102/records/` (36 jobs).
- Outputs: `EX-GC102_stageA.json`, `EX-GC102_results.json`, `EX-GC102_recompute.json`, `run.log`.

## Codex review correction (2026-12-04, [review](../../review/EX-GC95-103_codex_review.md))

Scores stand. The reading "no N-wave below the pair threshold" holds only at the sampled momenta. If the subtracted lapse-only response is treated as an unconstrained inverse propagator at fixed m > 0, K_N k² − κ_t(0) ω² implies a branch below the finite pair gap at small enough k: with c_N = 28 and 2m = 0.4 at m = 0.2, that is roughly k < 0.014, a box of several hundred cells, far outside L = 24–32. So that regime is open, not excluded. Removing such a superluminal scalar would need the lapse/shift constraints or another mechanism.

