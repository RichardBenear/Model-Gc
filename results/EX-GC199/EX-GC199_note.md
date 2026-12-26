# EX-GC199: a real-time rule that adds cells works in 1+1, but it does not supply the negative term by itself

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-26 14:42 UTC) |
**PI CLOSED on merge of PR #261** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 6394190d, then amendments 1 and 2. All were committed before their runs.
- **Code:** `src/exgc199.py`; `src/exgc199_recompute.py` (separate code).

## Conclusion

1. **The rule works for matter.** In a one-dimensional ring whose cells tick at their own rates, matter follows a bent time slice correctly if cells are
   added at the right rate and each new cell is blended in over at least about two cells.
2. **Dropping a cell in without blending does not work.** It disturbs the vacuum strongly and does not act as a stretch.
3. **The rule does not supply the negative term.** Every version that works leaves the vacuum with a phase of the opposite sign, +0.87 to +0.99 of the 1/(24π) unit, closest to 1 for light fields. The rule
   must therefore carry an extra phase, −K²/(24π) per cell per tick, where K is the rate of adding cells. EX-GC198 said such a term is forced.
4. **Three of my five frozen forecasts failed.** One was a sign error in my own derivation. The corrected statements were frozen again and passed on new cases.

So the 1+1 rule is now explicit, but its key instruction is still put in by hand.

## The rule

- A ring of n cells with two sites each and a free particle field (staggered-mass fermion, light speed one cell per tick, c = 1).
- Each cell ticks at its own rate N.
- Adding a cell keeps the old state, spreads it over n + 1 cells within a width w, and fills the one new orbital in its lowest state. Removing a cell is the reverse.
- Cells carry no labels, so relabelling is automatic.

**The test.** Bend a flat time slice by ζ(t)cos(kx), then flatten it again. The vacuum must come back unchanged. That needs two things:

- **Row 1 (no particles left over):** k²A = −E·B. A is the pair amplitude per added cell, B the pair amplitude from uneven ticking, and E the pair's energy.
- **Row 2 (no phase left over):** the phase C·K² per cell per tick must be cancelled.

## Scores against the frozen forecasts

| Forecast | Result | Score |
|---|---|---|
| L1: uniform adding excites pairs as stretching does, within 5%, widths 0, 4, 16 | width 16: 3 to 4%; width 4: 7 to 10%; width 0: off by factors of 6 to 12 | **FAIL** |
| L2 (main): row 1 within 10% | right size, opposite sign | **FAIL** |
| L3 (main): C positive; same for every mass; width 16 within 10% of 1/(24π); width 0 at least twice it | all held except that width 0 varies by 29% with mass | **FAIL** (one part) |
| L4: 4,000 exact histories with 24 cells added at random give C within 20% | 0.870 ± 0.011 against 1.05 | PASS |
| L5: with whole ticks C can reach zero only by tuning | only the drop-in rule reaches zero, at tick length 1.4 to 1.5 | PASS |

## What went wrong, and the held-out checks

- **L2, my sign error.** I had taken a slice bent as t = ζ(x) to stretch at the rate +k²ζ. It is −k²ζ. Conservation of energy and momentum gives the same sign.
- **L1 and L3, the drop-in rule.** The old field has a hole at the new cell. It scatters off that hole at every wavelength. Foster and Jacobson reported
  in 2004 that adding modes locally puts too much energy into the vacuum.
- **L4, a wrong formula.** A pair made by one added cell is absorbed by the next with the removal amplitude, not the adding amplitude. The coefficient for repeated adding is
  −ΣA·A_rem/E. The formula I froze, ΣA²/E, holds only for adding followed by removing.

| Held-out check | Result | Score |
|---|---|---|
| Amendment 1: corrected row 1 on new widths, masses and ring | width 3: at most 12.6% (limit 15%); width 6: at most 7.5% (limit 10%); drop-in off by more than 250% | PASS |
| Amendment 2: width 2, 4,000 new histories | 0.905 ± 0.023; forecast 0.865 ± 0.05; the old formula gives 1.18 | PASS |

## The phase, by width (units of 1/(24π); mass 0.1; post hoc table)

| Width | Row 1 misfit | Repeated adding | Adding then removing |
|---|---|---|---|
| 0 (drop-in) | 264% | −9.3 | 27.0 |
| 1 | 70% | 0.50 | 3.4 |
| 1.5 | 14% | 0.97 | 1.22 |
| 2 | 10% | 0.98 | 1.18 |
| 4 | 6% | 0.99 | 1.11 |
| 16 | 1% | 0.99 | 1.03 |

**My paper statement was too strong.** I wrote that a rule with ordinary positive states can never give a negative phase. For whole-cell steps that is not proven, and the
drop-in rule does give a negative one. It is no use, because it fails row 1. Among the rules tried, those that treat matter correctly all give nearly +1.

## Checks

- Continuum formulas give C = 1/(24π) exactly, and row 1 with the corrected sign to 1e-15.
- Separate code with an open chain, a different blending method and no momentum formulas gives 0.95 to 1.07 for widths 2 and 4.
- Exact real-time evolution of a bent and flattened slice, using a smooth stretch instead of whole cells: pairs left over fall from 2.6e-5 with no stretch to 1.8e-7 with the
  corrected rate. With my original sign they rise to 1.0e-4.
- Both sets of 4,000 histories: halves agree within 0.021.

## Limits

- One free field, 1+1 dimensions, small ripples to second order. No gravity in 1+1.
- The bend-and-flatten test was done by formula for whole cells and by exact evolution only for a smooth stretch.
- A rule of width w cannot follow ripples shorter than a few times w.
- With finite widths, adding-then-removing and repeated adding differ by 3 to 20%, so one simple K² phase fixes both only approximately.
- Cost about 0.13 core-h, above the 0.1 I had written in the LOG row and well under the 2 core-h default.

## What follows

In EX-GC198 the 3+1 rule left one number free, 1/G. There is a cheap way to see what a cell rule says about it. Add whole layers of cells along x and along y in 3+1, and
measure the cross term between the two directions. Einstein's action contains that cross term, with a definite sign, and contains no square of a single direction.
If the hand-made phase only cancels each direction's own square, the simplest possibility, the cross term left behind would be matter's contribution to 1/G.
For nearly massless matter I expect it to have the attractive sign. This is a guess about the simplest phase, not something the any-order rule demands.

## Sources

- Foster and Jacobson, [Quantum field theory on a growing lattice](https://arxiv.org/abs/hep-th/0407019) (abstract read).
- Höhn, [Quantization of systems with temporally varying discretization II](https://arxiv.org/abs/1401.7731): steps that add variables, and the phases they carry.
- [The action of the Virasoro algebra in quantum spin chains](https://arxiv.org/abs/2010.12819): related lattice work, found in the search and not read in detail.
