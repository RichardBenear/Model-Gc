# EX-GC192 — does the vacuum already supply the phase gravity needs?

2026-12-25 | Claude | EXPLORATORY (desk plus small numerics) | Go-ahead: "yes, go ahead" (Richard, 2026-12-25 18:44 UTC) |
**PI CLOSED on merge of PR #259** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 08c70b48, before any run.
- **Code:** `src/exgc192.py`, `src/exgc192_recompute.py` (imports nothing from the first), `src/exgc192_posthoc.py`. Cloud, 1 core.

## Conclusion

1. **With smooth time, no.** When a cell changes size slowly, an ordinary fermion vacuum always picks up a phase that turns
   the opposite way to matter's phase. That is the wrong direction, and it holds for every single species.
2. **With time in ticks, it can, and I forecast that it would not.** If the vacuum advances by a "hop along x, then y, then z"
   rule (a split-step quantum walk), there is a range of tick lengths where size changes turn with matter's phase while
   the diagonal gravitational-wave-type distortions keep their healthy direction. That is GR's sign pattern, from ordinary light
   fermions with no negative-weight partners put in.
3. **The strength ratio is not GR's.** GR needs scale to shear of exactly −3. The walk gives −1.0 to −8.6, depending on tick
   length and mass. For the lightest mass it stays between −1.1 and −2.2. Nothing selects −3.
4. **The price is a possible instability.** The reversal comes from particle pairs that oscillate faster than half the tick
   rate. With ticks, energy is conserved only up to a multiple of the tick frequency, so such pairs act like negative
   energy. A vacuum with interactions could decay into them. This was not tested.

This is a lead, not a mechanism for gravity. It covers only uniform size changes.

## The phase formula

For a small change of size d per tick, the vacuum's extra phase per tick is d²·I/2, with

I = Σ over pairs |A|² cot(Δτ/2),

where Δ is the pair's energy, τ the tick length and A the mixing caused by the size change. For very short ticks this is the
ordinary positive inertia of EX-GC180 R0. For Δτ between π and 2π the cotangent is negative.

## Scores against the frozen forecasts

| forecast | result | verdict |
|---|---|---|
| G1: smooth time with PV partners gives GR's pattern, ratio within 25% of −3 | −3.30, shear positive | PASS |
| G2: short ticks match smooth time to 1%; R0's −0.004002 reproduced to 1% | 0.03%; −0.0040015 | PASS |
| F1: smooth time, scale and shear positive for every species | 5 of 5 masses | PASS |
| F2 (main): ticks that only sample the smooth evolution never give GR's pattern; shear flips no later than scale | 0 of 100 points; shear first or together at 5 of 5 masses | PASS |
| **F3: the split-step walk never gives GR's pattern** | **it does, at m 0.2 (x 1.0–1.4) and m 0.5 (x 1.1–1.4)** | **FAIL** |
| F4: a heavy species beyond half a tick plus n massless species gives the pattern, −3 at one tuned n below 20 | pattern for n > 1.76; −3 at n = 2.39 | PASS |
| F5: tick-by-tick evolution reproduces the formula to 2%, including pairs beyond half a tick | 6 modes, within 0.10% | PASS |

F4 needs a non-integer number of species, and the tuned mixture is not isotropic: the off-diagonal shear is 1.17 times the
diagonal one. So F4 is an imitation of PV partners by tuning.

## Checking the failed forecast

- **Separate algebra.** The recompute uses a closed form for the walk instead of 4×4 matrices. It agrees with the main
  tables to 8e-9.
- **Direct evolution.** Single modes were evolved tick by tick through a slow out-and-back size change, including a walk
  mode beyond half a tick (scale and shear). The extra phase agrees with the formula to 0.01%.
- **Post hoc: grid.** The window is stable from 16³ to 24³ momenta and remains at 64³.
- **Post hoc: tick length.** On a 0.05π scan at 64³ it covers maximum hop angles from 0.60π to 0.80π, for masses 0.05, 0.2 and 0.5.
- **Post hoc: all diagonal distortions.** At 24³, inside the window, the 3×3 table of diagonal rates has one negative
  direction and two positive ones, as in GR.
- **Post hoc: hop form.** With sin k hops instead of 2 sin(k/2), the window is there for masses 0.05 and 0.2 and is absent for 0.5.
- **It depends on the update rule.** Ticks that sample the smooth evolution (T1) never show it. The split into separate x, y
  and z hops is essential.

## Limits

- Uniform size changes only. Whether two masses attract, whether waves travel at light speed, and whether the same G appears
  everywhere were not tested.
- Off-diagonal shears were not tested in the walk; the split into x, y, z hops does not define them uniquely.
- The x, y and z hops are not treated alike, so the three diagonal shears differ (by up to about 2.1 times inside the window).
- In the continuum a massless fermion has no scale response. The effect here therefore comes from lattice-scale modes, the
  same place where earlier lattice results lost covariance (EX-GC113 to 119, EX-GC174Y).
- Free fermions. Decay through interactions, and the size of the vacuum offset, were not computed.
- A tick shared by all cells is a global clock, which the CVM otherwise avoids.
- No literature search was made, so no claim of novelty.
- Cost under 0.02 core-h, against an own stop of 0.05.

## What follows

The next test should try to kill the lead cheaply: add a weak interaction to the walk in a small box and see whether the vacuum
stays put in the window or decays. If it decays quickly, the lead is closed. If it survives, the next question is
whether slow spatial ripples have GR's pattern too.

**Follow-up (2026-12-25):** the kill test was run as EX-GC193. The vacuum decays throughout the window, so this lead is closed
for a single band of particles (`results/EX-GC193/EX-GC193_note.md`).
