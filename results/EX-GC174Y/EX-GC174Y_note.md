# EX-GC174Y — Shared-strain multiplet: internal ring, conformal channel, Wilson strength (results)

2026-12-23 · EXPLORATORY · Claude · CVM, our construction · PI CLOSED 2026-12-23 23:23 UTC ("close 174Y and X").
[Frozen plan](../../spec/EX-GC174Y_plan.md) (44b0b525). Driver `src/exgc174y_run.py`, scorer `src/exgc174y_score.py` →
[scores.json](scores.json), recompute `src/exgc174y_recompute.py` → [recompute.json](recompute.json), gates
[gates.json](gates.json), Einstein–Hilbert reference [eh.json](eh.json).

## Conclusion
1. **The internal ring keeps the attraction.** With the full 4-site ring the ripple response is still Einstein-sign
   (all cases, paired and unpaired), 2.4× the ring-free value, and it still scales as 1/a² (4.0–4.1×). GC172's
   wrong-sign mass-imbalance term does not show up: the cutoff-scale term dominates it.
2. **The sign survives a change of Wilson strength, but the size does not.** The total stays attractive at r = 0.5, 1 and
   1.5 in every completed case. At r = 0.5 even the fermion alone turns attractive. But the strength changes a lot:
   F64 −213 (r 0.5) vs −94 (r 1); C32 −52 / −23 / −14 (r 0.5 / 1 / 1.5). So G is set by the lattice form, not by the
   geometry alone. The sign looks robust over this range; the value of G does not.
3. **"One G" fails.** The conformal (Newtonian-type) channel has the right Einstein–Hilbert sign, but it is only −2.6 to
   −2.9 times the tensor channel, where a single covariant ∫√g R predicts −12. It moves away from −12 when the spacing is
   halved (C32 −2.9 to −3.6, F64 −2.6 to −2.9). The two channels have different G, so the induced action is not
   Einstein–Hilbert on this lattice. Each part alone is closer (scalars −13.4, fermion −19), but they cancel strongly
   (−3300 against +3570), which magnifies the non-covariant parts.

## Scores (frozen, scored as written)
| Score | Forecast | Result | |
|---|---|---|---|
| R1 ring sign | Einstein, 4/4 | 4/4 (C32 −55/−57, F64 −225/−226) | **pass** |
| R2 ring size | 1–4 × no ring | 2.41, 2.42 | **pass** |
| R3 ring scaling | 2.5–6 | 4.09, 3.99 | **pass** |
| N1 one G | conf/TT = −12 ± 25% | −2.88, −2.64 | **fail** |
| N2 conformal sign | positive, 4/4 | 4/4 (C32 +81/+66, F64 +269/+247) | **pass** |
| W1 Wilson sign | Einstein, 8 values | 6/6 completed values negative; F64 r = 1.5 incomplete | **not scorable** (deviation) |
| W2 imbalance 1.2–2.0 | B/F ratio | r 0.5: 0.91 / 0.82 (fermion changed sign) | **fail** |
Gates H1–H4 pass (ring symmetry 0; coordinate re-spacing 6e-15; identity at r 0.5/1.5 ≤ 3.6e-15; k = 0 boson =
GC174X record exactly). Recompute from per-block values agrees with the scorer to 2.5e-7.

## Numbers (paired even part; mass 0.3, then 1.2; box totals)
| | fermion | 4 scalars | total |
|---|---|---|---|
| F64 tensor, no ring (GC174X) | +173.5 | −267.1 | −93.6 / −93.6 |
| F64 tensor, ring | +844.6 | −1069.7 | −225.1 / −226.5 |
| F64 conformal, no ring | −3300 | +3570 | +269 / +247 |
| F64 tensor, r = 0.5 | −111.9 | −101.3 | −213.1 / −217.0 |
| C32 tensor, r = 0.5 / 1 / 1.5 | −26.5 / +44.6 / +65.3 | −25.7 / −67.2 / −78.9 | −52.1 / −22.6 / −13.6 |
Unpaired (+m and −m separately) totals are all negative in the ring and Wilson runs: the odd part does not flip the sign.

## Deviations
- **Cap exceeded: 8.55 PC core-h against 8 approved.** The in-run stop (7.5) only blocks new tasks; the 8 running tasks
  finished past it. My estimate (5.6) was too low, mainly for the conformal builds (2.09 vs 0.7 estimated) and the ring
  (3.05 vs 2.5). Lesson: set the stop at cap minus workers × longest task, and cost-test each part, not one.
- Two F64 tasks (r = 1.5, cos2, chunks 2 and 3) did not run, so F64 r = 1.5 is incomplete and W1 is not scored. The
  partial records are kept and excluded from scoring.
- Cloud: cost test and gates ~0.15 core-h.

## What it means for the route
The shared-strain multiplet makes an attractive, cutoff-scale induced stiffness that survives the ring and a range of
Wilson strengths, with no PV fields. But it is not yet gravity: the tensor and conformal channels need one G and get
ratios off by 4×, and the size of G depends on the lattice form. This is the GC113–119 lattice non-covariance problem
again, now without the graviton-mass part. Fixing it needs a more covariant cutoff (a construction question), not more
runs of this kind.

Platform: Richard's PC, Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1, 8 workers (commit e837e0d9); ~1 h wall.
