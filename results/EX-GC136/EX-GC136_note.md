# EX-GC136 note: a spinor vacuum on a 2D random substrate works. Frames and spin connection read off the geometry give the exact Dirac fermion, and the vacuum's shape response is the universal one, while a labelled lattice is off by 25–40×

2026-12-11 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC136_plan.md) (forecasts, driver, scorer and recompute frozen 2a9c2bf, before production) | PI go-ahead in words 02:14 UTC ("go ahead with the exploration"). Used **1.34 core-h** of the default 2 (development ~0.02 more). 815 records. Cloud, Linux, Python 3.13, numpy 2.x, scipy (platform in each record). Counted-Vacuum Model (CVM), our construction. **PI CLOSED 2026-12-11 15:09 UTC** (Richard: "go ahead and close 135 / 136").

## Result first

**All gates and all five forecasts pass. The recompute agrees** (log-determinants to 9e-12, sphere spectrum to 1e-14, universal values to 2e-15).

1. **The construction gives the right fermion (S1, S2).** Random points scatter over a sphere. Each point gets a frame, and the rotation between neighbouring frames comes only from the geometry. On these, the Wilson–Dirac spinor reproduces the exact Dirac spectrum on a sphere, 1 (×4), 2 (×8), 3 (×12). The mean error of the lowest 24 levels is 0.28% (N 1000), 0.078% (N 4000) and 0.021% (N 16000), falling about as 1/N. A random choice of frames changes nothing (1e-14).
2. **Doublers persist on a random substrate without a Wilson term (S3).** The naive operator has all 40 of its lowest levels below 0.5 at every N, where the exact spectrum has none. The random substrate does not remove fermion doubling by itself. An intrinsic Wilson-type term (cotangent weights) does.
3. **The random substrate gives the universal vacuum response (T1).** On a flat torus, the PV-balanced vacuum functional responds to a change of torus shape exactly as one massless Dirac fermion (central charge c = 1) must, with no lattice term:

| strain ε | universal (exact) | random L 24 (400 samples) | random L 32 (400) | labelled grid L 24 | labelled grid L 32 |
|---|---|---|---|---|---|
| ±0.15 | 0.0708 | 0.0668 ± 0.0092 | 0.0580 ± 0.0123 | 1.692 | 2.953 |
| ±0.3 | 0.2740 | **0.2746 ± 0.0183** | 0.2364 ± 0.0241 | **6.628** | **11.568** |

4. **The labelled lattice does not (T2).** The grid's response is 24× (L 24) and 42× (L 32) the universal value. Its excess grows with area (ratio 1.777 against an area ratio of 1.778). That is a strain-dependent extensive term, the 2D analogue of the regular lattice's graviton-mass-type term, and the random substrate has none of it.

**Reading.** In 2D, a random substrate carrying spinors with frames and connection read off the geometry is a valid lattice fermion. Its vacuum response contains only the physics: the universal c = 1 term. A regular, labelled lattice adds a large spurious lattice term. This is the proof of principle for the 4D build (paper open question 4), with one design consequence: the 4D build also needs an intrinsic Wilson-type term to remove doublers.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G1 | identities: anti-Hermiticity ≤ 1e-12; frame gauge (sphere, torus) ≤ 1e-9 | 9.3e-16; 1.1e-14 / 0 | pass |
| G2 | random torus free spectrum within 3% of 0.7071 × 2π/L | 0.996–1.004 | pass |
| S1 | lowest 24 sphere levels: mean error ≤ 1% at every N | ≤ 0.32% (worst sample, N 1000) | pass |
| S2 | error(16000) ≤ 0.5 × error(1000) | 0.00021 vs 0.00280 (0.075×) | pass |
| S3 | naive: ≥ 8 levels below 0.5 at every N | 40 of 40 computed, every sample | pass |
| T1 | random mean within 3 SE of universal, SE ≤ 0.03 | z = −0.43, 0.03 (L 24); −1.04, −1.56 (L 32) | pass (4 of 4) |
| T2 | grid: \|d(32)\|/\|d(24)\| in [1.4, 2.2], \|d(32)\| ≥ 5 SE | 1.777; 11.29 vs SE 0.024 | pass |

## Reported, not scored

- **Asymmetry** ΔF(+ε) − ΔF(−ε), random: 0.010 ± 0.033 (L 24, 0.3) and 0.011 ± 0.043 (L 32). This is consistent with zero, as isotropy requires. The grid is symmetric by its x ↔ y symmetry.
- **Noise and the Pauli–Villars (PV) partners.** The per-sample spread grows with strain and size: sd 0.37 (L 24) and 0.48 (L 32) at ε = 0.3. These are Delaunay re-linkings under strain, ~10× cancelled by the PV balance. The physical flavour alone is ~9× noisier (SE 0.16–0.20) and carries no usable signal. **So the PV partners are what make the random substrate usable**, as in GC133.
- **L 32 sits 1.0–1.6 SE low** at both strains. It is within the frozen tolerance, but it is the one place to watch: a small re-linking bias growing with L can't be excluded at this precision. The trimmed means (recompute) put it at 0.056 and 0.242.

## Deviations and disclosures

- The sphere forecasts were confirmations. Development had already seen the Wilson spectrum and the naive doublers at seeds 1–2, N 400/1600/6400 (disclosed in the plan). Production used fresh seeds and new N.
- The torus spin connection uses vertex-lifted frames (an exact gauge transformation). Edge lifts with the Z₂ fix were exercised on the sphere. On a torus, edge lifts can silently change the spin structure (development: AA → PA changes ln det by 0.346), which is why the torus uses vertex lifts.
- The development noise run's 1.6σ-high mean at ε = 0.05 did not recur at the scored strains.

## What this means for the mechanism goal

- GC135 said real discreteness needs a label-free substrate. This study shows that such a substrate can carry the fields that induce gravity (spinors with frames and connection from the geometry alone), and that its vacuum response is the physical one, with no lattice term.
- **For the 4D build:**
  - frames from simplex edge vectors and transporters from shared faces (as here, one dimension up);
  - an intrinsic Wilson-type term against doublers;
  - PV partners, which are essential to cancel re-linking noise;
  - noise that grows with size, so many samples per measurement.
- **Possible next steps:** a 2D curved-geometry test of the induced response. The conformal (Polyakov) term has the exact coefficient c/24π for a Dirac fermion, so this would be a prospective, exactly known check of curvature coupling in the vacuum response itself. Or go straight to the 4D construction.

## Files

`src/exgc136.py` (engine), `src/exgc136_run.py`, `src/exgc136_score.py`, `src/exgc136_recompute.py`, `src/exgc136_dev.py`; `results/EX-GC136/records/` (815), `EX-GC136_results.json`, `EX-GC136_recompute.json`, `run.log`, `dev/`.
