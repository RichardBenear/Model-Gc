# EX-GC172 Stage A: a boson ring as the fermion ring's regulator (EXPLORATORY)

Our construction. Run 2026-12-22 by Claude on the PI's go-ahead ("run the stage A", 23:03 UTC). The frozen spec is
`spec/EX-GC172_plan.md` section 6. Used 0.911 of the 1.0 core-h cap: 0.839 for the run and G1, 0.072 for the
recomputation. Platform: Linux cloud container, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. PI CLOSED 2026-12-22.

## Conclusion

The desk forecast holds on the lattice. Pairing the twisted fermion ring with an untwisted boson ring cancels the
vacuum terms almost completely, but the lapse stiffness that remains is **negative: the paired vacuum
anti-gravitates.** Its size matches the continuum supertrace rule 0.0179 x STr m^2 ln m^2 to 2-4%. Every gate and
forecast passes.

The bosons win because twisting makes the fermions heavier while the boson ring keeps a massless mode. Any
Scherk-Schwarz pairing of this kind therefore gives G < 0. The fermion-only tower attracts, but it carries an
uncancelled lattice-scale tadpole about 3x its stiffness.

## Numbers (L = 24, a = 0.9; per site, summed over ring modes)

| ring n | K_N paired | forecast 0.0179 STr m^2 ln m^2 | ratio | L20 to L24 change | bare tower K_N | bare tadpole | paired tadpole / bare |
|---|---|---|---|---|---|---|---|
| 4 | -2.409e-3 | -2.503e-3 | 0.962 | 0.10% | +23.14 | -70.35 | 4.0e-5 |
| 6 | -1.039e-3 | -1.074e-3 | 0.967 | 0.13% | +34.71 | -105.52 | 4.8e-6 |
| 8 | -5.838e-4 | -5.973e-4 | 0.977 | 0.33% | +46.28 | -140.69 | 1.1e-6 |

- G1: the driver reproduces the GC110 record exactly (0.0 relative).
- G2 passes for every n (changes above).
- G3: the massless flavour, with its zero mode dropped, gives D(0) = 5.918267, 5.918194 and 5.918185 at L = 20, 24
  and 28. The L24-28 change of 8.9e-6 is inside the bound of 1.75e-5.
- F1 (negative stiffness), F2 (ratio 0.96-0.98, inside 0.8-1.2), F3 (paired tadpole 1e-6 to 4e-5 of bare) and F4
  (bare tower attracts, tadpole 3x stiffness) all pass at every n.
- Recomputation on the unmapped grid (a = 0, L = 24, m = 0.7071 and 1.0): per-flavour stiffness agrees to 1.1e-6
  relative and tadpole to 1e-8. This shares the GC106 engine; only the quadrature differs.

## Deviations (recorded before scoring)

- L = 16 was dropped before the run (no gate used it), because G1 timed 1.5x slower than GC110.
- The own stop of 0.8 triggered with 2 of 27 jobs left. Those two were run with the stop raised to 0.95, still
  under the PI cap.
- The recomputation was reduced from the four n = 4 masses to two, to stay under the cap.

## What it means

- The boson ring is a real-field regulator: it removes the vacuum terms with no tuning. But it leaves gravity with
  the wrong sign, about -2.1/n^2 x 0.0179 per site. This closes the ring-regulator route unless something other than
  the twist makes the bosons heavier, which would be tuning again.
- The PI's alternating fermion/boson ring has the same spectrum, so the same verdict applies to it.
- Caveat: this uses the Dirac-Kähler Whitney sea as the stand-in for each ring mode's 4D response, as in GC108-111.
  The supertrace rule it confirms is generic, so a true-spinor sea is not expected to change the sign.

**PI CLOSED 2026-12-22 (23:26 UTC): "close 171 and 172".**
