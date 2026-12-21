# EX-GC160 note: torsion stays a short-range field. There is no light torsion mode, and its stiffness falls steeply with momentum

2026-12-21 | EXPLORATORY | Claude (design, implementation, runs, analysis) | [Plan](../../spec/EX-GC160_plan.md) (frozen
b657296, before any production record; engine, scorer, recompute and gates 343cb58) | PI go-ahead 2026-12-21 15:52 UTC
("Make it EX-GC160. Go ahead."), cap 1 core-h cloud. **Used about 0.44 core-h**: production including gates 0.304
(ledger), separate recompute about 0.13 (two passes), desk scripts seconds. Cloud, Linux, Python 3.13.18,
numpy 2.5.3, scipy 1.18.1, 3 workers. Closure: PI only. Codex suggested as reviewer. CVM, our construction.

## Result first

**All gates (G1–G4) and all four frozen forecasts pass.**

- **No light torsion mode (F3).** Continued to real frequency below the pair threshold, the transverse torsion stiffness
  *rises*: 1.034 × K(0) at κ = 0.10 and 1.136 × K(0) at κ = 0.19 (continuum 1.030 and 1.128). It has no zero, so there
  is no propagating torsion mode below threshold. Torsion cannot form long-lived coherent states at low energy in this
  vacuum.
- **Torsion is short-range and positive along the axes (F1, F2).** K falls with momentum, and the small-q shape matches
  the continuum Pauli–Villars (PV) calculation within 0.04. At larger q the lattice falls faster than the continuum:
  0.30 vs 0.38 of K(0) at q = 0.8, and 0.005 vs 0.033 at the zone edge q = π. Both channels stay positive along the
  axis.
- **The P26 condition is met (F4).** The transverse stiffness falls to 1/8 of K(0) at q ≈ 1.23 (continuum 1.61). So
  P26's constant-stiffness argument alone does not exclude a torsion-driven mass gap. The momentum-weighted feedback is
  the relevant number, and in every version computed it stays well below the onset value 1 (see "What this means for
  mass").
- **Reported, not scored: a tiny negative stiffness at the lattice corner.** Along the body diagonal, K_T turns very
  slightly negative near q = (π, π, π, π): −1.6e-4 to −1.8e-4 of K(0), the same at boxes 16 and 24, so not grid error.
  A staggered, cell-by-cell torsion pattern therefore lowers the vacuum cost by a tiny amount. Each flavour alone
  gives about −0.018. The PV sum cancels almost all of it, as for GC130's frame-rotation term. This is a lattice-scale
  effect of the same kind, not a physical long-wavelength mode.

## Scores (frozen rules, `scores.json`)

| | Rule | Result | Verdict |
|---|---|---|---|
| G1 | momentum formula = planar-engine second difference (Lz 16, Lt 4, n 1 and 3, both channels), ≤ 1e-3 | ≤ 6.2e-5 | pass |
| G2 | q = 0 formula = uniform-b second difference, ≤ 1e-3 | ≤ 2.8e-5 | pass |
| G3 | GC130 production grid: K(0) within 2% of 0.02476 / 0.02467; q = 2π/64 ratios within 0.003 of −0.0011 / −0.0301 | 0.024760 / 0.024672; −0.00112 / −0.03012 | pass |
| G4 | extrapolation rule reproduces the exact continuum at κ 0.1–0.19, ≤ 0.02 | max 0.009 | pass |
| F1 | K_T, K_L > 0 at every axis q in (0, π] | min K_T 1.30e-4, min K_L 8.3e-4 | pass |
| F2 | lattice ratios within 0.05 of continuum at q 0.2 and 0.4 | T 0.887 / 0.665 (cont. 0.900 / 0.703); L 0.986 / 0.887 (0.987 / 0.904) | pass |
| F3 | extrapolated K_T(−κ²)/K(0) ≥ 0.5 for κ ≤ 0.19 | 1.008, 1.034, 1.080, 1.136 | pass |
| F4 | min over axis K_T/K(0) ≤ 1/8 | 0.0053 at q = π; first ≤ 1/8 at q = 1.23 | pass |

## The curve (axis, Lz 128, Lt 12; ratio to K(0) = 0.02468 transverse, 0.02476 longitudinal)

| q | transverse, lattice | transverse, continuum | longitudinal, lattice | longitudinal, continuum |
|---|---|---|---|---|
| 0.1 | 0.970 | 0.973 | 0.999 | 0.999 |
| 0.2 | 0.887 | 0.900 | 0.986 | 0.987 |
| 0.4 | 0.665 | 0.703 | 0.887 | 0.904 |
| 0.8 | 0.305 | 0.378 | 0.555 | 0.614 |
| 1.2 | 0.132 | 0.209 | 0.302 | 0.381 |
| 1.6 | 0.057 | 0.126 | 0.162 | 0.243 |
| 2.0 | 0.025 | 0.082 | 0.090 | 0.163 |
| π | 0.005 | 0.033 | 0.034 | 0.067 |

Grid checks: Lz 64 and Lt 14 move the ratios by at most 0.003 (Lt 14 K(0) 0.02453, 0.6% below Lt 12).
Body diagonal (uniform antiperiodic grid, boxes 16 and 24, reported only): the same steep fall, faster per unit |q|
than along the axis, then the small negative plateau near the corner described above.

**Separate recompute** (`src/exgc160_recompute.py`, `EX-GC160_recompute.json`). It uses explicit vertex matrices,
independently coded placement factors, linear solves and a direct k + q sum, with no FFT correlation. It agrees with the
engine to 2.3e-13 on a small grid (n = 0, 1, 4, 8, 16, both channels). An independent re-sum of the production record's
per-flavour values reproduces every scored ratio to 4e-15. Shared dependencies: the operator builders, the flavour list
and the Clifford matrices.

## What this means

**Richard's question (coherent or propagating torsion, a spinning micro-geon).** In the counted vacuum, torsion is a
stiff, short-range field. It is pinned to zero locally, it has no light propagating mode, and its stiffness is positive
at all axis momenta. It therefore cannot form coherent low-energy states or condensates that back-react over distances
longer than a few lattice spacings. A spinning micro-geon would need a different carrier of spin. Topology (the
Friedman–Sorkin route, our GC08 belt trick and GC12 knot degree) remains the natural candidate.

**Mass (P26).** The steep fall of K means exchange at large momentum transfer is less suppressed than P26 assumed. The
plan's desk calculation on P26's own spectrum family, with a momentum-dependent continuum K, gives a feedback of **0.26**
instead of 0.125. As a post hoc sensitivity check only, I rescaled that K by design A's measured lattice-to-continuum
shape ratio and integrated over q ≤ π. This mixes two spectra, which P26 warns against, and gives about **0.37**. Both
are well below the onset value 1. So torsion exchange still cannot generate mass at leading order, though the margin is
about 3×, not 8×.

**Correction to GC130's Stage 0.** That plan forecast K_T(q)/K(0) − 1 = +0.028 at q = 2π/64. The correct continuum
sign is negative (−0.027), which matches GC130's measured −0.030. GC130's B3 rule bounded the magnitude only, so its
verdict is unchanged. The "range 1.7 lattice units" reading stands as a decay length of the stiffness, not of a
propagating field.

## Files

`spec/EX-GC160_plan.md`; `src/exgc160.py` (engine, gates, driver), `src/exgc160_score.py`, `src/exgc160_recompute.py`,
`src/exgc160_cont.py` and `src/exgc160_feedback_desk.py` (continuum desk); `results/EX-GC160/`: `gates.json`,
`gate3.json`, `gate4.json`, `records/` (axis L128/Lt12, L64/Lt12, L128/Lt14; diagonal L16, L24), `scores.json`,
`EX-GC160_recompute.json`, `ledger.json`, `ledger_total.json`, `run.log`.
Command: `MODELG_WORKERS=3 python src/exgc160.py run 0.9`, then `python src/exgc160_score.py score` and
`python src/exgc160_recompute.py`.
