# EX-GC133 Stage B: uniform strain of a 2+1D random substrate with a PV-balanced vacuum — EXPLORATORY

Status: run 2026-12-09 (cloud, 1.06 core-h of the default 2 cap), **PI CLOSED 2026-12-10 13:59 UTC** (Richard: "close 129 and 133"); registered verdicts unchanged. Plan `spec/EX-GC133B_plan.md`
(forecasts frozen in d5e46d8, before production). CVM, our construction. Claude did design, code, run and analysis.

## Conclusion
1. **The random roughness cancels across flavours.** On the random (Poisson, Delaunay-in-metric) substrate, each
   flavour's vacuum energy jumps whenever the triangulation re-links under strain. Per flavour that random part is large
   (sd 0.52 per unit volume at strain 0.1, L 8) and almost the same for every mass (ratio 1.013). The Pauli–Villars (PV)
   sum leaves 1.05–1.11 × 10⁻⁴ of it. B3 and B5 pass, and the recompute agrees.
2. **The random substrate did not remove the mean uniform term (B2 FAIL).** The Poisson average is close to the
   regular lattice's value: diag 0.0074 ± 0.0005 vs 0.0100 at L 8, and 0.0037 ± 0.0005 vs 0.0049 at L 10.
3. **Post hoc, that shared term is not a graviton-mass density.** On the regular lattice its total over the box is
   about 4–5 at L 6–12 (4.09, 5.06, 4.80, 4.47), so per volume it falls like 1/V. The extensive part, the one that
   would be a graviton mass, cancels under PV to below ~5 × 10⁻⁴ per volume, against 5.4–7.9 per flavour. The shared
   term is also 100–1000 times the continuum torus Casimir term (`EX-GC133B_casimir.json`). It is a global, O(1)
   shape term of the discrete vacuum whose origin I have not identified. Because both substrates carry it, this 3D
   Hodge test cannot show a regular-vs-random difference in the mean.
4. B1 failed narrowly (|K_R| 0.00495 at L 10 vs ≥ 0.005), for the same 1/V reason, which I had not anticipated.
   B4 (roughness ∝ V^{-1/2}) passes with standard deviations (0.72, 0.74 vs 0.716) but not with the recompute's
   robust spreads (1.17, 0.99), so it is not robust.

## Scores (frozen)
| | forecast | result | score |
|---|---|---|---|
| B1 | R PV curvature diag ≥ 0.005 and ≥ 2× off, L 8/10 | 0.0100 / −0.0005 (L 8), 0.00495 / 0.0006 (L 10) | **FAIL** (L 10, narrow) |
| B2 | Poisson mean K within 3 SE of 0 | diag 0.0074 ± 0.00045 (16σ), 0.0037 ± 0.00048; off −0.0022 ± 0.00037, −0.0003 ± 0.0004 | **FAIL** |
| B3 | sd(PV)/sd(m 0.5) ≤ 1e-3 | 1.05e-4 to 1.11e-4 | pass |
| B4 | sd ratio L10/L8 in [0.50, 0.93] | 0.718, 0.735 | pass |
| B5 | sd(m 1.4)/sd(m 0.5) in [0.97, 1.05] | 1.012–1.015 | pass |

Gates: G1 2.2e-16, G2 zero modes 8 and 8 (torus Betti sum), G3 0.0; all pass. Flips per sample: about 950 / 1750 /
3000 at strain 0.05 / 0.1 / 0.2 (L 8), twice that at L 10.

## Recompute (`src/exgc133b_recompute.py`, `EX-GC133B_recompute.json`)
Central-difference curvature at ±0.1 and robust spreads (1.4826 × median absolute deviation). B1, B2, B3, B5 match
the scorer; B4 does not (1.17, 0.99). The block-matrix W for 4 L 8 samples equals the records to 3.3e-16.

## Unexplained, reported
- The PV-sum spread hardly depends on the strain size (about 4–6 × 10⁻⁵ per volume from 0.05 to 0.2, also for
  W(+ε) − W(−ε)). Jumps adding up flip by flip would grow like √ε. So the residual roughness is not simply the sum of
  the flips' leftover pieces.
- The origin of the global O(1) shape term. The regular-lattice totals above come from a post hoc check at L 6, 8, 10, 12 (diag, strain ±0.05, script `src/exgc133b_posthoc.py`).

## What it means for the 4D build
Encouraging: the random substrate's large lattice-scale roughness is almost mass-independent, so a PV-balanced vacuum
cancels it to ~10⁻⁴. Not settled: whether the random substrate removes the 4D spinor design's uniform artefact,
because in this 3D Hodge setup there is no extensive artefact to remove, only the global O(1) term both share.
Suggested next (not requested): identify the global term on the regular lattice (L 6–16 per flavour, plus the exact
lattice momentum sum), about 0.2 core-h, before committing to the 4D build.

## Addendum (2026-12-09, Stage C; scores unchanged)
Point 3 above is withdrawn. Exact momentum sums (Stage C note) show the regular-lattice term is an exponential
finite-box tail (rate ≈ the lightest mass) plus an extensive density 0.00122 (diag) / 0.00097 (off). It is not a
volume-independent global term. Stage B's boxes were too small to compare the substrates' extensive parts.
