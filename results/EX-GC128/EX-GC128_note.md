# EX-GC128 note — where the counting rule comes from: one event = one unit of proper 4-volume

2026-12-09 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC128_plan.md) (committed before the run) with pre-production amendments in `explore/LOG.md` | PI go-ahead 00:33 UTC ("I like it. Go ahead"), caps Stage 1 1.5 and Stage 2 1.0 core-h. Used: Stage 2 **0.51 core-h** production, development about 0.25 core-h (Stage 1 and Stage 2 together, unscored). Cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CVM, our construction. **PI CLOSED 2026-12-09 13:39 UTC** (Richard: "close gc128").

## Result first

- **Stage 0 (the derivation) passes.** With one event per unit of proper volume, rules that are the same everywhere in proper units, and energy as a sum over events, every row of rule U comes out (mass, hop, contacts, electric flux on faces, magnetic circulation on plaquettes; d = 1, 2, 3). The second-order (Klein–Gordon) scalar comes out covariant: gradient minus mass power is 2, one more than GC99's U. Like GC99's A1, this is a consistency check: both paths use the same scaling count, written two ways.
- **Stage 2 (does the substrate do LNO's job?) passes every gate and forecast.** In a 1+1D Euclidean Dirac–Kähler (DK) vacuum, nothing was subtracted. The only constraint was one event per unit area.
  - **Random substrate (P):** the cost of changing the clock-versus-space shape, or of a shear, is zero within errors. That holds both uniformly and at long wavelength.
  - **Regular lattice (R):** the same rules keep a cost of **0.6175 per unit area**, and it is the same at long wavelength (ratio 1.0004).
  - **Space-random substrate with regular ticks (S):** it keeps a cost of **0.489** per unit area (77σ).
  - The random part on P shrinks as **L^(−1.05)**.

  So in 1+1D, events placed at random with fixed density remove the term that GC127 had to remove by the local normal ordering (LNO) rule. A substrate with a preferred cell shape or regular ticks does not.
- **Stage 1 (waves) was not run in production.** Development showed it cannot resolve the planned lens with count-only weights (details below). The PI chose to skip it and record the finding (decision card, 01:29 UTC).

## Stage 2 scores (registered; ε and normalisation amended before production, LOG)

L = 32, ε = 0.12, mass 0.5. K is the second-difference cost per unit area. For q ≠ 0 it is divided by the mean of cos² (1/2), so K(q → 0) = K(0).

| | Forecast | Result | Verdict |
|---|---|---|---|
| G1 | Production determinant = weak-form route = dense Hodge route (Δ₀, Δ₂) to ≤ 1e-10 | 4.9e-16 (L 8; P, S, R; 3 deformations) | pass |
| G2 | Uniform cost on P is zero (symmetry), both directions | clock-vs-space −0.0033 ± 0.0027; shear −0.0039 ± 0.0027 | pass |
| Q1 | No long-wavelength cost on P at q = 2π/L, 4π/L, both directions, with σ ≤ 1% of K_R | −0.0046 ± 0.0040, −0.0040 ± 0.0040, −0.0068 ± 0.0040, −0.0078 ± 0.0040; max σ/K_R = 0.65% | pass |
| Q2 | Regular lattice keeps the cost at long wavelength | K_R(0) 0.61751, K_R(2π/L) 0.61778, ratio 1.0004 | pass |
| Q3 | Regular ticks keep a clock-vs-space cost | K_S(0) 0.489 ± 0.0064 (77σ) | pass |
| Q4 | Per-sample spread of K_P(0) ∝ L⁻¹ | s.d. 0.112, 0.073, 0.054 at L 16, 24, 32; slope −1.046 | pass |

**Separate recompute** (`src/exgc128_recompute.py`). It differs from the scorer in three ways: a least-squares quadratic over all five ε per sample instead of one second difference, bootstrap errors, and the interquartile range instead of the s.d. for Q4. Results: G2 −0.0029 ± 0.0026 and −0.0034 ± 0.0026; Q1 all within 2σ (max error/K_R 0.63%); Q2 ratio 1.0004; Q3 z = 76; Q4 slope −1.050. The shared dependency is the raw records (one engine).

**Other numbers:**
- **Other box sizes and ε = 0.08:** at L = 16 and 24, and at ε = 0.08, every P entry is within 2.1σ of zero. The R and S clock-versus-space costs are the same at L = 16, 24, 32 to 1–3%.
- **Shear on R and S:** here the cost is dominated by an |ε| kink. Exactly cocircular cells flip their diagonal as the shear changes sign, giving K ≈ −1.4 to −2.0 depending on ε. That is a cost too, just not a smooth one. It was not scored, as planned.

**One thing to watch.** At L = 32, all six P entries are slightly negative, between −0.003 and −0.008, which is 0.5–1.3% of K_R. They are correlated (same samples), and none is individually significant. The recompute shows the same pattern. If a real offset of order 1% of the lattice term exists, this run cannot see it. Possible causes are the flip rule (a flip is made only if it improves the angle sum) and the midpoint-metric lengths.

## What this means for the mechanism goal

1. **The weighting rule is not a free choice.** If each event is a fixed unit of proper 4-volume and the rules cannot see location, U, and with it GR's √−g weighting, follows (Stage 0). The one remaining postulate, rules that are the same in proper units, is the discrete equivalence principle. The derivation also corrects two earlier readings:
   - Second-order scalars are allowed (GC99's exclusion came from counting links crossed instead of derivatives).
   - The d-simplex contact rule belongs to labelled lattices.
2. **LNO is no longer a rule we have to choose, at least in 1+1D.** Λ was already gone under number = volume (GC121). The other thing LNO removed, the cost of changing the cell shape, is absent on a random spacetime substrate (Stage 2). It is present whenever the substrate has a preferred cell shape (labelled lattice) or a preferred clock-to-space ratio (regular ticks). So the events have to be random in time as well as space, which matches the causal-set requirement for Lorentz invariance.
3. **Light bending of 2 is not produced by counting alone.** Bending follows the site packing (γ), and γ = 1 came from the vacuum in GC127, given LNO. Stage 2 now removes the need to choose LNO, but only in 1+1D, where gravity has no propagating modes. The chain "random events at fixed density → no LNO needed → γ = 1 → ×2" is shown link by link, not end to end in 3+1D.
4. **The price is a random part.** On the random substrate, the shape cost has zero mean but fluctuates from sample to sample, with spread ∝ L⁻¹ per unit area (Q4). In 3+1D, power counting makes this marginal: it shrinks at the same rate as the Einstein–Hilbert q² term. Its size relative to G is the open question for the 4D version (plan, "After GC128").

## Stage 1 (waves): development finding, production not run (PI: skip, 01:29 UTC)

These are development runs, unscored (`results/EX-GC128/stage1_dev/dev_findings.json`). Klein–Gordon field, GC98 lens (A = 0.02, σ = 4), b = 8, one seed.

- **Count-only weights scatter strongly.** Every site counts as one unit of area, so the random Voronoi areas act as a disordered medium at the lattice scale:
  - only 42% of a packet's energy stays in the packet by t = 44 at the planned spacing (v_s = 1/32), and 79% at v_s = 1/128;
  - a run with no lens drifts by 0.015–0.03 rad, against a Newtonian bending signal of 0.0136 rad.
- **Area weights measured in coordinates fix the scattering (99% kept) but erase the metric.** The γ = 1 run bends like the lapse-only run (ratio 0.98), because the site density is then no longer what carries the proper area.
- **Proper area estimated from counts over radius 1 (about 100 sites)** restores the metric but adds about 10% count noise at the wavelength scale. The lapse-only run then bends 0.005 against the expected 0.014.
- **Reading.** The lens changes site density by 4%, which equals the Poisson count noise of a region of about 600 sites. A count-only substrate can encode a weak metric only above that scale, so a wave sees a random medium unless wavelength² holds ≫ 1/δ² sites. This is the same random part as in Stage 2, seen from the matter side. Causal-set theory meets it too and handles it with non-local averaging operators.
- **What a working Stage 1 needs.** A lens strong enough to beat the count noise (δ ~ 0.2–0.3) and a finer substrate, registered as a new study with its own forecasts. The Klein–Gordon ×2 forecast is untested on the substrate. Note that GC99's covariant-weight Klein–Gordon run already bent ×1.98–2.06 on a labelled lattice.

## Caveats

- **Dimension.** Stage 2 is 1+1D Euclidean, one mass (0.5), DK field only.
- **Q1 tests the absence of a mass term only.** In 1+1D the covariant response starts at q⁴/m², far below this run's resolution, so Q1 cannot test whether the q² stiffness is covariant.
- **Edge weights changed before production.** The edges use the Whitney inner product instead of the planned diagonal cotangent star, whose inverse diverges on the exactly cocircular cells of R and S. In 2D, Whitney depends only on angles and leaves Δ₀ unchanged.
- **ε changed before production.** The primary ε was changed from the planned Richardson pair (0.02, 0.04) to 0.12. Flip kinks make the noise scale as 1/ε, and the planned pair would have needed about 2×10⁴ samples to meet the plan's own resolution clause.

## Files

- Code:
  - `src/exgc128.py` (driver)
  - `src/exgc128_stage0.py`
  - `src/exgc128_geom.py`
  - `src/exgc128_vac.py`
  - `src/exgc128_waves.py` (Stage 1 engine, development only)
  - `src/exgc128_stage1_dev_*.py`
  - `src/exgc128_score.py`
  - `src/exgc128_recompute.py`
- Records and outputs:
  - `results/EX-GC128/EX-GC128_stage0.json`
  - `stage2/gate_G1.json`
  - `stage2/records/` (93 batches, per-sample W)
  - `stage2/EX-GC128_stage2_scores.json`
  - `stage2/EX-GC128_stage2_recompute.json`
  - `stage2/run.log`
  - `stage1_dev/dev_findings.json`
