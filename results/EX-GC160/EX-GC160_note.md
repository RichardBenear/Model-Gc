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

## Addendum 1 (2026-12-21, after Codex's review): corner check and corrected mass wording

Exploratory, run at the PI's request ("go ahead and run the corner check") within the EX-GC160 cap. Pre-run LOG entry
and amendment in `explore/LOG.md`. Frozen GC160 scores and records unchanged.

**Corner: the negative value is real, and it shrinks toward the continuum.** `src/exgc160_corner.py` computes the exact
change of the signed ln det for b(c) = B e cos(q·c) with no second-order formula: momenta are grouped into orbits
{k + jq}, and at the corner (cos = (−1)^Σc) each pair (k, k + π·1) is counted once. Both signs, B = 0.04 to 0.005,
Richardson in B², per flavour. Record `results/EX-GC160/corner/corner.json`.

| check | direct (combined K) | second-order / record | agreement |
|---|---:|---:|---|
| X1 uniform, L16 (cost K B²/2) | 0.0248378 | K0 0.0248378 | 1e-6 rel |
| X2 positive control n = 6, L16 (cost K B²/4) | +4.23559e-5 | +4.23559e-5 | per flavour 7e-10 |
| X3 corner L16, L and T | −3.85772e-6 / −3.85772e-6 | −3.85772e-6 | per flavour 5e-11 |
| X3 corner L24, L | −3.77764e-6 | −3.77764e-6 | per flavour 5e-11 |

Odd parts vanish (|W(B) − W(−B)| ≤ 1e-20). So at design A, s = 1, the flat vacuum is not a local minimum along the
alternating axial pattern, by −1.5e-4 K0 (box 8, 12, 16, 24: −1.22, −1.53, −1.55, −1.52 × 1e-4 of K0 = 0.02484; converged by box 12).
Per flavour the corner value is large and almost mass-independent (−0.0183 to −0.0189), a lattice-scale (doubler-type)
term that the PV sums cancel down to 2e-4 of itself.

Smaller masses in lattice units (s = 1/2: masses halved, same weights) at matched physical volume:

| physical box | s = 1 (L) | s = 1/2 (2L) | ratio |
|---|---:|---:|---:|
| 8 | −3.040e-6 (L8) | −3.229e-7 (L16) | 0.106 |
| 12 | −3.803e-6 (L12) | −3.980e-7 (L24) | 0.105 |

The continuum stiffness scales as s² (factor 1/4), so relative to K0 the corner term falls by about 2.4× per halving of
the spacing (≈ s^1.25): in continuum-scaled K0 units −1.5e-4 at s = 1, about −0.6e-4 at s = 1/2 (s = 1/2 is not yet
box-converged at L24, +23% from L16). Reading: a discretization artefact of construction A at finite spacing that goes
away in the continuum limit, not a physical instability. Whether the alternating pattern is an admissible independent
variable (it is a lattice-scale contorsion mode, like a doubler) is open; if it is, construction A at finite spacing has a
very weak staggered torsion instability, which matters for any Gaussian treatment but implies no condensate. Cost
0.26 core-h (EX-GC160 total ≈ 0.70 of 1).

**Mass wording corrected (Codex's point accepted).** The 0.26 above came from summing nearly equal signed propagators,
which adds a spurious tail; with the exact product R the four-transverse value is 0.2425 (y = 1e-6), and with three
transverse + one longitudinal term 0.2252 (y = 1e-6) / 0.2107 (y = 0.09). I reproduced Codex's table independently to all
digits (`src/exgc160_feedback_mp.py`). More importantly, none of these numbers is the onset eigenvalue: they evaluate a
constant trial mass at zero external momentum, while with transfer-dependent exchange the onset needs the largest
eigenvalue (or a valid bound) of the full linearised gap equation. The 0.37 sensitivity number was not reproduced.
So the sentence "torsion exchange still cannot generate mass at leading order, though the margin is about 3×" is
withdrawn. The supported statement is: no sign of mass generation from torsion exchange; not excluded. Torsion is paused
as the primary mass candidate. The "no light torsion mode" reading (F3) stands; Codex's refits give 1.12–1.14 at κ 0.19.

**Status.** 2026-12-21 17:18 UTC Richard: "close GC160". EX-GC160 PI CLOSED (with addendum 1).
