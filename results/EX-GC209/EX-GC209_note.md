# EX-GC209: a fixed vacuum population can expand only in two ways, and each must hold the constants fixed to better than one part in a thousand per expansion e-fold

2026-12-27 | Claude | EXPLORATORY desk | Go-ahead: "go ahead with both desk notes" (Richard, 2026-12-27 02:52 UTC) |
**PI CLOSED on merge of PR #265** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** [LOG row](../../explore/LOG.md), committed before any number was computed. The paper step (the two routes, and the correction below) was done first and is disclosed there.
- **Code:** `src/exgc209.py` → [EX-GC209_results.json](EX-GC209_results.json); separate recompute `src/exgc209_recompute.py` → [EX-GC209_recompute.json](EX-GC209_recompute.json). Cloud, Linux, Python 3.13, numpy 2.5, scipy 1.18; seconds.
- **Comes from:** the [fixed-population discussion](../../discussions/2026-12-26_fixed-population-phase-and-time.md) (Richard and Codex, 2026-12-26) and my reply to it.

## Conclusion

1. **Stretching cells is not expansion.** If every mass, including the heavy partner fields that set G in the CVM, is fixed in cell units, then making all cells bigger changes no dimensionless number. In particular G m² stays the same: 8πG s² from the GC144 formula is constant to 6e-11 from s = 0.25 to 4 (D1 pass). An observer made of the same vacuum sees nothing. This is the discussion's ruler-and-clock point, now exact.
2. **A fixed population can show expansion in only two ways (D2).**
   - **Route I:** every mass grows in cell units in step with the scale factor R. Atoms shrink in cell units, so a fixed number of cells between galaxies holds more and more atom lengths. This is Wetterich's "universe without expansion" ([arXiv 1303.6878](https://arxiv.org/abs/1303.6878)) on a lattice.
   - **Route II:** masses stay fixed in cell units, and the number of *effective* cells per comoving volume grows as R³. This is Richard's picture: the constituent count stays fixed, and they regroup into more independently responding cells.
3. **Either way, the constants must not drift.** Observations allow, per e-fold of expansion (2σ): **G m² at most 2.7e-3** (BBN, with lunar ranging 1.2 times looser), **m_p/m_e at most 5.6e-7**, and **α at most 4.6e-8** (D3 pass).
4. **Route I needs today's universe deep in the continuum regime.** If lattice corrections go as s² (s = mass × cell size) with a unit coefficient, the fields that set G need s ≤ 0.037 today. The fields that enter the proton/electron mass ratio need s ≤ 5e-4. Every CVM run so far used s = 0.5 to 2 for the partner fields (D4 pass). All masses must also grow by one common factor, to better than about 1 part in 10⁶ per e-fold.
5. **Route II needs per-cell physics that ignores how many constituents a cell holds.** Constituents per effective cell fall as R⁻³: by about 10²⁵ since deuterium formed, and 10²⁹ since 1 MeV. If cell properties carry corrections of order n^(−1/2), the α bound needs at least about 10¹⁵ constituents per effective cell today. In other words, the effective cell must be a fixed point that does not depend on its contents (D5: the n bound passes; the frozen range 10²⁵–10²⁶ for the drop holds from deuterium formation but not from 1 MeV, see below).
6. **The paper's cosmological-constant section survives only Route II.** Under Route I the number of cells in a comoving region stays fixed, while the region's volume in Planck units grows as R³ (the Planck length in cell units shrinks as 1/s). So "number = volume", the premise of Sorkin's Λ ∝ 1/√N in GC144 and the CVM paper's Sec 8, fails. Under Route II it holds with N = effective cells, provided effective cells fluctuate independently, which GC144's central-limit argument assumes (D6, argument).

**Correction of my own claim.** In my reply on the discussion I said "the induced G depends on s, so the compensation has to be exact to about 0.1%." That was half wrong. G in cell units depends on s, but physical G depends only on the masses (1/G ∝ m²). So stretching at fixed s leaves G m² unchanged (point 1). What has to hold to about 0.1% per e-fold is **the dimensionless G m²** under whichever route provides real expansion. The lattice corrections and the universality of mass growth (Route I), or the independence from constituent number (Route II), carry that requirement.

**What this means for the discussion.** Richard's fixed-population picture is Route II. It is not ruled out, but its price is now explicit: an effective cell whose physics is independent of its constituent count to about 1e-8. That is the property to test first in any model of regrouping, before asking what triggers it. GC199 and GC200 took the creation rate as an input. This note says what any rule supplying that rate must leave unchanged.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| D1 | 8πG s² constant within 1e-9 for s = .25 to 4 | spread 6.5e-11 (quadrature), 3e-14 (closed form, recompute) | **pass** |
| D2 | two routes (argument) | as stated above | argument |
| D3 | budgets: G m² 1e-3 to 1e-2, lunar and BBN within 3×; μ 1e-7 to 3e-6; α 1e-8 to 1e-7 | 2.75e-3 (lunar 3.24e-3, ratio 1.18); 5.6e-7; 4.6e-8 | **pass** |
| D4 | Route I: s for the G-setting fields between .02 and .06 | .037 | **pass** |
| D5 | Route II: drop since BBN 1e25 to 1e26; n today 1e14 to 1e16 | drop 2.6e25 from deuterium formation (0.07 MeV), **2.1e29 from 1 MeV**; n ≥ 1.0e15 | **n pass; drop FAIL as frozen** for the 1 MeV epoch that the G budget uses |
| D6 | Λ ∝ 1/√N survives Route II with N = effective cells, fails Route I as stated | argument above | argument |

D5: "since BBN" did not name an epoch. The script reports both. I used 1 MeV (neutron freeze-out, which sets the BBN bound on G) for the G budget, and the frozen range only fits deuterium formation. I record it as a fail. The conclusion uses only the order of magnitude.

## Inputs and method

The budget per e-fold is the 2σ drift bound divided by the expansion over the interval: ln(1+z), ln(R₀/R) from entropy conservation (g_s = 10.75 at 1 MeV, 3.909 today), or the Hubble rate (H₀ = 67.4 km/s/Mpc) for rates measured today.

| Quantity | Measurement | 2σ bound | Per e-fold |
|---|---|---|---|
| Ġ/G (atomic units) | lunar laser ranging (7.1 ± 7.6)e-14 /yr, Hofmann & Müller 2018 (CQG 35, 035015), as quoted in [arXiv 1812.11181](https://arxiv.org/abs/1812.11181) | 2.23e-13 /yr | 3.24e-3 |
| G at BBN | G_BBN/G₀ = 0.99 +0.06/−0.05 (95.4%), [arXiv 1910.10730](https://arxiv.org/abs/1910.10730) | ln(1/0.94) over 22.5 e-folds | 2.75e-3 |
| μ = m_p/m_e, z = 0.89 | methanol (−1.0 ± 0.8 ± 1.0)e-7, [arXiv 1311.3438](https://arxiv.org/abs/1311.3438) | 3.6e-7 over ln 1.89 | 5.6e-7 |
| μ today | clocks −8(36)e-18 /yr, [arXiv 2010.06620](https://arxiv.org/abs/2010.06620) | 8.0e-17 /yr | 1.16e-6 |
| α today | clocks 1.0(1.1)e-18 /yr, same | 3.2e-18 /yr | 4.6e-8 |

Route I: if a quantity X carries lattice corrections X₀(1 + c s²), then d ln X/d ln R = 2c s² because s ∝ R. Taking c = 1 sets the maximum s. GC157 found the construction matches the continuum at the few-percent level for m a ≤ 0.15, consistent with c of order 1. Route II: n ∝ R⁻³, so d ln X/d ln n is the budget divided by 3. Corrections c n^(−1/2) with c = 1 give the minimum n.

## Limits

- The coefficients c = 1 and the n^(−1/2) form are illustrative. Only the scaling with s or n is derived. A model with a symmetry that cancels the leading correction would face weaker bounds.
- Drifts are treated as linear in ln R. A drift that switched on recently would face only the lunar and clock bounds.
- Route I's universality: the CVM's counting rule (GC99–101) weights hopping, mass and gauge terms by the same local geometry, so a uniform rescaling moves all counted masses together. Contacts that do not span a simplex (GC97, GC100) carry a different power and would make mass ratios drift. The μ bound would then limit their share of a mass to about 5e-7 per unit power difference. This is a reading, not tested here.
- Nothing here says what triggers regrouping or mass growth. This note only sets what such a rule must leave unchanged.
