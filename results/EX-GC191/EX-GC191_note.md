# EX-GC191 — counting gives matter the wrong sign; which signed or complex weights give the right one?

2026-12-25 | Claude | EXPLORATORY | Go-ahead: "yes, add the signed-weights and let's see what patterns arise. Go ahead."
(Richard, 2026-12-25 18:14 UTC) | **PI CLOSED on merge of PR #259** (unless Richard writes "it's open"). CVM, our construction.

- **Plan and forecasts:** `spec/EX-GC191_plan.md` with Amendment 1, and the LOG row (commit 8dae386c, before any run).
- **Code:** `src/exgc191.py`, `src/exgc191_score.py`, `src/exgc191_recompute.py`. Cloud, 1 core.

## Conclusion

1. **Counting alone gives matter the wrong sign.** With positive weights, matter speeds expansion up instead of slowing
   it. The matter response is R = +0.998 (GR's sign is negative; the hand-built GR control gives −1.01 and −1.00). Putting an explicit
   particle history on the lattice does not change this (R = +0.95 and +0.96). Vacuum energy drops out at fixed volume
   and matter does not, as intended.
2. **Three weight patterns do give GR's sign.**

   | Pattern | R | Does the sum over histories converge? |
   |---|---|---|
   | A step that changes size carries a minus relative to one that does not | −2.80 (a = 0.5), −1.23 (a = 1) | no |
   | The signed inverse of the count | −0.99 | no (worst case) |
   | A phase on size changes that turns the *same* way as matter's phase (β = −2) | −2.00, post hoc reading | yes |

3. **Two sign rules that look natural do not work.** A minus for each exchange of an up cell and a down cell (a
   fermion-like rule) gives R = +0.50. A minus for each up/down switch cancels exactly round a closed slice.
4. **Plus and minus signs alone run into a general obstacle.** The scale term can take GR's sign for the smooth universe,
   but then some rapidly oscillating mode always has a larger weight and takes over the sum. This happened in all 2,508
   sign patterns tried: none had GR's sign at the dominant mode. It follows from a simple fact, that the largest
   |S(p)| is a maximum. This is the conformal-factor problem in counting form.
5. **Phases are the pattern that survives.** With β = −2 the response has GR's sign and the sum still converges. What a
   natural rule has to supply is now specific: *a history that changes the size of space must turn its phase in the
   same direction as a history that contains more matter.* An ordinary moving particle does the opposite, because its
   kinetic and rest-energy phases turn in opposite directions.

**This describes what is needed. It does not show that the vacuum supplies it.** The phase was put in by hand here.

## Results (l = 50 to 200, M = 0.1 ± 0.05)

R is l · ∂κ²/∂M. Columns are the two vacuum energies λ.

| Arm | λ = 0.01 | λ = 0.02 | Recompute |
|---|---:|---:|---|
| C: GR control | −1.013 (−1.34 to −0.75) | −0.996 (−1.35 to −0.65) | — |
| A: positive count | +0.998 | +0.996 | layer-by-layer sum 0.998, 0.996 |
| A: dust slope | −0.998 | −0.995 | — |
| B: explicit particle history | +0.950 | +0.960 | — |
| D1: a = 0.5 | −2.801 | −2.812 | −2.81, −2.83 |
| D1: a = 1 | −1.232 | −1.232 | −1.24, −1.24 |
| D2: signed inverse | −0.995 | −0.995 | −1.000, −1.000 |
| D3: exchange signs | +0.499 | +0.498 | layer-by-layer sum 0.499, 0.498 |
| D5: phase, matrix reading | unreadable | unreadable | see below |

- **Box edge:** Arm A is unchanged with l up to 900.
- **Fixed volume:** a vacuum offset changes the distribution by 1e-16. Mass M = 0.1 changes it by up to 0.042 and cuts the mean
  number of layers from 17.0 to 14.6.
- **Catalogue at l = 100:** GR's sign at p = 0 in 58% of 2,000 random patterns, and at the dominant mode in none
  (smallest k there +0.017). Of the 508 periodic rules, 6% read as negative at p = 0, but S(0) there is only
  round-off (1e-14), so those values mean nothing.
- **Largest eigenvalue of one layer (M = 0.1, λ = 0.01, l up to 300):** A 0.77, D5 0.81, D1 1.36 and 1.81, D2 5e19. Above 1
  the sum over layers diverges.

## Scoring (frozen)

| | Result |
|---|---|
| G1 control sees GR's sign | PASS |
| F1 (main) counting gives R > 0 near +1 | PASS |
| F2 dust slope | PASS |
| F3 vacuum offset drops out, matter does not | PASS |
| F4 explicit particle history, same sign | PASS |
| S1 D1 gives −1/a within 15% | **FAIL** (sign right; −2.80 against −2, −1.23 against −1) |
| S2 inverse gives −1 | PASS |
| S3 exchange signs keep R > 0 | PASS |
| S4 switch signs cancel on closed slices | PASS |
| S5 phases: R = 1 with real matter, β with matter phase | **FAIL** as registered (readings scatter by hundreds) |
| S6 (main, signed) never GR's sign at the dominant mode | PASS |

- **S1:** I used the small-M limit. The exact expression is −e^M / (a(1 − (e^M − 1)/a)) = −2.80 and −1.24, which matches.
- **S5:** the matrix column mixes several solutions of similar decay, so the reader does not work. **Post hoc**, the continuum
  equation solved for the smooth solution alone gives Re R = +1.00 with real matter, and +2.00 and −2.00 with matter phase
  for β = +2 and −2, as forecast. Conclusion 5 rests on this post hoc reading together with the convergence check.

## Limits
- 1+1 strip, uniform sector, one global lapse. It is a toy for the scale variable, not 1+1 or 3+1 gravity.
- The PV-weighted vacuum (GC179, GC180 R0b) gets GR's sign from a smooth effective action. That route is not a sum
  dominated by its largest mode, so conclusion 4 does not rule it out.
- The control readings oscillate by up to 35% with l; their sign is never in doubt.
- S4 and the first half of S6 are exact statements, so passing them checks the code rather than nature.
- The phase arm keeps the counting weight, which adds damping. A pure phase was not tested.
- Cost about 0.03 core-h including repeats of the recompute, slightly over the own stop of 0.02. A sign slip in the first
  version of the recompute (D1 branch) was fixed; the main run was not touched.

## What follows
- The locally causal engine loses its main motivation as a mechanism test. With positive weights it would impose a constraint with
  the wrong matter sign.
- The next question is a desk one: does any phase the vacuum already has (for example the fermion phase when a cell is
  added or removed) turn the same way as matter's phase?
