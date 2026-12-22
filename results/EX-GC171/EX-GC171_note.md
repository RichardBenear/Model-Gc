# EX-GC171 Stage A — a true spinor riding its cell's shape cycle (EXPLORATORY)

2026-12-22 · Claude · plan [spec/EX-GC171_plan.md](../../spec/EX-GC171_plan.md) (Stage A section frozen before any
record) · go-ahead Richard 21:55 UTC ("go ahead and cap at 0.4 ch") · **used about 0.035 cloud core-h** of 0.4 ·
status: done, PI CLOSED 2026-12-22 · Our construction. No Pauli-Villars fields.

## Result in one paragraph
**As registered, Stage A fails its main tests, because the frozen operator turned the spinor's frame the wrong way
round. Corrected after the fact (post hoc, not scored), the combined rule works exactly as the gauge argument said,
and the vacuum prefers winding 2.**
- The sign flip (A1), the rest mass 2t sin(pi/2n) (A2) and universal fall under tick counting (A5: 0.990 at n = 12,
  0.998 at n = 24; tick-counted, and link-counted gives 1.98 / 1.995) all pass.
- But in both registered readings the spinor's spin gets tangled with its motion through space. The particle's lowest
  energy moves away from zero momentum in the shear plane, so it is not a proper relativistic particle (A3 fails). The
  vacuum then prefers no winding at all (A4 fails).
- The cause is a sign. In the frozen reading (ii) the frame turned opposite to the direction the ring links carry the
  spinor, so the turning was counted twice instead of cancelling. Turning the frame consistently with the transport
  (reading ii', post hoc) gives exactly the GC164 half-turn ring with a Wilson-Dirac fermion. Its singular spectrum is
  identical to 6e-15 at random momenta, and its dispersion is the same in all four directions to 1e-15. The vacuum's
  order is winding 2 lowest, then 0, then 1 and 3 much higher. So with the consistent rule the vacuum does pick
  winding 2, and the winding stops being an input.
- Caveat: these post hoc readings were decided after seeing the data. They are not registered results, and they
  need a frozen re-run before anything is built on them.

## Scores (frozen, not re-scored)
| item | forecast | result | score |
|---|---|---|---|
| G1 | t = 0 gives flat Wilson-Dirac, 1e-12 | 2.7e-15 | pass |
| A1-F1 | holonomies +1, -g1g2, -1, +g1g2 (w 0-3), 1e-12 | 1.9e-15 | pass |
| A2-F2 | w = 2 rest mass 2t sin(pi/2n), 1e-10 | 2.5e-16 | pass |
| A3-F3 | reading (ii) = closed form, 1e-10; isotropic 1e-6 | deviation up to 0.073; in-plane c^2 -0.27 to -0.98 vs out-of-plane 1.004-1.146 | **fail** |
| A3-F3b | reading (i) anisotropy > 1% (n 4, 8), < 1% (n 16, 24) | 72, 43, 30, 23, 15 (x100%); in-plane c^2 -81 to -14 | **fail** |
| A4-F4 | r = +1: V(2) < V(1), V(3) < V(0), both readings, n 4/8/12 | every winding costs more than w = 0 (e.g. n 12 (i): +1.1e-4, +4.3e-4, +9.3e-4) | **fail** |
| A5-F5 | weight d ln E / d ln N = 1 within 1% (n 12, 24) | 0.9902, 0.9975 | pass |
| G2 | A4 differences L 12 vs 16 within 2% | <= 9e-4 | pass |
| G3 | pole from matrix vs closed form, 1e-8 | 2.8e-13 | pass |
A negative c^2 means the lowest singular value falls as in-plane momentum grows: the minimum sits at non-zero momentum
(a spin-orbit splitting). The frozen readings therefore describe a particle whose spin is locked to a direction in
the shear plane.

## Post hoc diagnostic (decided after the results, `src/exgc171_posthoc.py`, `exgc171_posthoc.json`, not scored)
Reading (ii'): at ring site j the 4D gammas are S_j^-1 g S_j (turned with the transport, not against it).
- Gauge check: singular spectra equal those of the GC164-type ring (lattice gammas, all ring links 1 except one link
  -1) to 6.2e-15 at 20 random momenta (n 4, 12).
- Dispersion: matches the closed form to 3e-16. c^2 is the same in the shear plane, out of it, along the diagonal and
  in time: 1.1464, 1.0381, 1.0170, 1.0096, 1.0043 for n 4-24. That equals the Wilson-Dirac baseline 1 + Re mu_0, the
  known order-m lattice correction (GC48).
- Vacuum winding preference, V(w) - V(0) per cell per ring site, r = +1, L = 12:

| n | w = 1 (= w 3) | w = 2 |
|---:|---:|---:|
| 4 | +1.30e-3 | -4.85e-4 |
| 8 | +7.72e-4 | -7.5e-7 |
| 12 | +5.15e-4 | -9.1e-9 |

  r = -1 has the same order. Grid check: the w = 1 cost is converged (n 8: 7.72e-4, 7.73e-4, 7.74e-4 at L 12/16/20).
  The w = 2 gain stays negative but is not converged in size (n 8: -0.75, -1.12, -1.39 x 1e-6; n 12: -0.9, -2.9,
  -5.7 x 1e-8). The winding-0 ring has a massless mode, which a midpoint grid resolves slowly. **Sign robust, size
  unresolved.**
- Reading: winding 1 or 3 is strongly disfavoured, because the quarter twist is spin-dependent and mixes with motion.
  Winding 2 is favoured over winding 0 by the tiny GC164-type twist energy (~1/n^4 or faster). So the vacuum selects
  winding 2 among 0-3, but only weakly against 0.

## What it means
- The combined rule holds together only with the frame turned consistently with the spinor's transport. Then the
  spinor's spin never feels the turning, and it is a normal relativistic particle with mass 2t sin(pi/2n) and correct
  fall. That is the physically sensible reading of "riding with the axes". The registered readings were not, and the
  plan's desk claim that reading (ii) was gauge-equivalent was wrong for the operator as frozen: the turning sense was
  reversed.
- The vacuum's preference for winding 2 over 0 is small: the same tiny twist energy as GC164. A winding-2 vacuum is
  therefore only weakly protected against unwinding to 0, the massless vacuum. Winding 1 costs about 1e-3 per site,
  which matters for Stage B: a winding-1 region would be very costly.
- Not shown: n, t, the shape cycle's own energy, any localized object, any gravity-side regulator job.

## Next, if wanted
A short frozen re-run of A3/A4 with reading (ii') and a converged w = 2 gain (larger or analytic 4th-direction grid).
Stage B looks less promising than planned: a winding-1 region costs about 1e-3 per ring site per cell, far more than
the bags of GC165-169 could pay.

## Method, reproducibility, deviations
`python src/exgc171.py` (registered Stage A, 45 s), `python src/exgc171_score.py`, `python src/exgc171_posthoc.py`
(20 s). Records `exgc171_A.json`, `exgc171_score.json`, `exgc171_posthoc.json` (post hoc grid check included). Platform:
Linux cloud container, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CPU about 125 s in total. Same-author analysis:
the scorer is a separate loop over the raw record, and the closed-form comparisons are the independent path.
Deviation: the frozen reading (ii) had the turning sense reversed relative to the transport. Recorded as is, not
re-scored; the corrected reading is post hoc only.

---

# Stage A2 — re-run with the consistent frame reading (EXPLORATORY)

2026-12-22 · go-ahead Richard 22:06 UTC ("yes, go ahead with the re-run") · frozen section "Stage A2" of the plan
(commit 302fd56, before any A2 record) · cap 0.1, **used 0.031 cloud core-h** · status: done, PI CLOSED 2026-12-22.
Code `src/exgc171_a2.py`, `src/exgc171_a2_score.py`; records `exgc171_A2.json`, `exgc171_A2_score.json`.

## Result in one paragraph
**The corrected rule holds up when registered, and the vacuum's preference for winding 2 over winding 0 is now
pinned down: real, but tiny.** The frame turned consistently with the transport gives the half-turn ring exactly.
The fermion's dispersion matches the closed form to 3e-16 and is the same in every direction to 6e-13. The converged
margin by which winding 2 beats winding 0 is 4.9e-4 (n 4), 1.8e-6 (8), 1.8e-7 (12), 3.9e-8 (16) and 5.0e-9 (24) per
ring site per cell. It falls roughly like n^-5.4, and both regulator signs give the same picture. Winding 1 or 3 costs
about 3,000 times more than that margin at n = 12 (5.1e-4). So the vacuum picks winding 2 among 0-3, but it holds
winding 2 against unwinding to the massless state only very weakly, and more weakly the longer the ring. One
registered forecast missed: the midpoint grids converge too slowly on long rings (R4, n = 12).

## Scores (frozen, not re-scored)
| item | forecast | result | score |
|---|---|---|---|
| R1 (confirmation) | dispersion = closed form 1e-10, isotropic 1e-6 | 2.8e-16, 6.5e-13 | pass |
| GA (gate) | closed form orders 32 vs 48 within 1% | 3.5e-8 | pass |
| R2 (main) | V(pi) - V(0) < 0, n 4-24, r = +-1 | negative in all 10 cases | pass |
| R3 (confirmation) | V(1) = V(3) > V(0), n 4/8/12 | equal to round-off; +1.3e-3, +7.7e-4, +5.1e-4 | pass |
| R4 | midpoint grids L 12/16/20 move monotonically toward the closed form, L 20 within 50% | monotone everywhere; L 20 off by 0.3% (n 4), 24% (n 8), **68% (n 12)** | **fail** |

## Numbers (closed form, order 48, per ring site per 4D cell)
| n | V(pi) - V(0), r = +1 | r = -1 | V(w=1) - V(0), matrix L = 20 |
|---:|---:|---:|---:|
| 4 | -4.94e-4 | -7.58e-4 | +1.30e-3 |
| 8 | -1.83e-6 | -1.47e-6 | +7.74e-4 |
| 12 | -1.78e-7 | -1.44e-7 | +5.16e-4 |
| 16 | -3.93e-8 | -3.49e-8 | - |
| 24 | -4.96e-9 | -4.70e-9 | - |
Fit of the r = +1 margin over n = 8-24: slope -5.37 in log-log.

## What it means
- **The rule.** A true spinor that turns with its cell's shape axes, consistently with how the ring carries it, is
  exactly the GC164 half-turn ring. Mass 2t sin(pi/2n), the same speed in every direction, and correct fall (Stage A,
  A5). No regulator is involved.
- **The winding.** The vacuum chooses winding 2 over 1 and 3 decisively and over 0 only barely. A winding-2 vacuum
  could unwind to the massless winding-0 state for an energy cost of order 1e-7 per site per cell on a 12-site ring.
  Anything in the shape cycle's own dynamics that cost more than that would decide the winding instead of the vacuum.
- **Stage B.** A winding-1 region costs about 5e-4 per site per cell, around 3,000 times the winding-2 margin and far
  more than trapped fermions gained in the old bags. A winding-1 bag is very unlikely.
- Still open: what fixes n and t, the shape cycle's own dynamics and energy, a localized particle, and every
  gravity-side regulator job.

**PI CLOSED 2026-12-22 (23:26 UTC): "close 171 and 172".**
