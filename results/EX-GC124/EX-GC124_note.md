# EX-GC124 note — the raw graviton mass scales away; the ghost check passes at nonzero momentum, but the spectral-weight test is unresolved

2026-12-08 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC124_plan.md) (committed before the run, 9cf6ce7) | PI go-ahead on decision card 16:30 UTC ("Run A and B, cap 8 core-h"). Used **3.32 core-h (A) + 3.35 core-h (B) = 6.67** of 8; in-run stops not reached. 405 records. Cloud, Linux, Python 3.13, numpy 2.x (platform in each record). PI CLOSED 2026-12-08 18:33 UTC ("close 124"). CVM, our construction.

## Result first

**Part A: all scored predictions pass.** GC118's tachyonic raw graviton mass shrinks when every mass is scaled down together relative to the lattice, with the same Pauli–Villars (PV) weights and no new condition or tuning:

| s (all masses × s) | μ | m_g/μ (design A) | Π(0) | F(0)/s² |
|---|---|---|---|---|
| 1 (GC118, L 20) | 0.1 | 2.981 | −2.75e-5 | 3.096e-4 |
| 1/√2 (L 24) | 0.0707 | 2.514 | −4.80e-6 | 3.04e-4 |
| 1/2 (L 28; L 32 within 5e-6) | 0.05 | 2.048 | −7.89e-7 | 3.011e-4 |

- The log–log slope is **0.54** (local slopes 0.49, then 0.59). It is rising toward the a² value of 1, as GC113's Hodge spectrum did (0.57, then 0.71). The mass stays tachyonic for this design and shrinks; it does not flip.
- G scales with the PV scale as forecast: F(0)/s² is within 2.8% of GC118.
- Covariance improves at s = 1/2: one G 2K₊/K_N = **0.2490** (GC118 0.2447), [111]× speed **0.9953** (0.982).

**Reading (frozen):** the raw graviton mass is a lattice artefact that falls as the masses shrink relative to the lattice, so it goes away in the continuum limit at fixed mass ratios without tuning. Caveats, plainly:
- the slope 0.54 passes the [0.5, 1.5] band only narrowly;
- at the masses we can afford the mass is still about 2μ, so a massless raw spectrum is a trend toward the continuum limit, not a lattice result.

**Part B: mixed.**
- **Nonzero momentum (B3a–c): pass.** In both polarisations, along [100] and [111], at k = 0.5μ, the subtracted kernel has its graviton zero on the light cone: c = 1.0003 and 1.0002 ([100]), 0.9824 ([111], the known lattice anisotropy). The residue has the normal (positive-norm) sign, and there is no other zero below 1.8μ.
- **Spectral-weight test (B1, B2): unresolved.** The Euclidean-time correlator gate failed (S2), and the Hodge control did not show its expected opposite sign (B1 fail). B2 passes as scored, but under a failed gate it cannot be read. Why, below.

So the ghost check is now stronger than GC118's: both polarisations, nonzero momentum, the residue sign and an extra-zero search. But the sign of the spectral weight across the matter continuum is still not shown, and that is the part a "ghost-free" claim needs.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| S1 | s = 1/2 grid gate: Π(0), F(0) change ≤ 2% from L 28 to L 32 | 3.4e-6, 5.2e-6 | pass |
| A1 | m_g/μ(s = 1/2) ≤ 2.24, with s = 1/√2 in between | 2.048; 2.514 between 2.981 and 2.048 | pass |
| A2 | log–log slope in [0.5, 1.5] | 0.542 | pass (narrow) |
| A3 | F(0)/s² within 5% of 3.096e-4 | 3.011e-4 (−2.8%) | pass |
| A4 | \|one G − 0.25\| < 0.0053 and \|c[111]× − 1\| < 0.018 at s = 1/2 | 0.0010; 0.0047 | pass |
| S2 | C(τ ≤ 20) changes ≤ 1% from 32 to 64 Q points; Π(Q) changes ≤ 0.5% from L 20 to 24 | **230%**; 2e-4 | **FAIL** |
| B1 | Hodge control C(τ) opposite in sign to spinor's for even τ 4–20 | Hodge signs alternate (−,+,−,−,+,−,+,−,−) at the 1e-5 level | **FAIL** |
| B2 | spinor C(τ) one sign, Hankel min eigenvalue ≥ −1e-3 | all one sign; −1.3e-4 to +8e-4 | pass as scored, unreadable (S2) |
| B3a | graviton zero at ω = c k, \|c − 1\| ≤ 3%, four channels | 1.0003, 1.0002, 0.9824, 0.9824 | pass |
| B3b | normal-sign residue | dΔ/dy = 1.55e-4 > 0 in all four (= F(0)/2) | pass |
| B3c | no other zero below 1.8μ | none | pass |

Reported, not scored: the 4-PV variants scale the same way. M6 (STr M⁶ = 0) gives 1.79 → 1.37 → 1.02, slope 0.81, still tachyonic. M4ln (STr M⁴ ln M² = 0) gives 2.30 → 2.15 → 1.88, slope 0.29, normal sign at every s.

## Why the spectral-weight test failed

- At L = 20 the time correlator falls from C(0) ≈ −0.50 to C(4) ≈ −1.5e-3 and then flattens to about −1e-4 by τ = 20. Its effective energy at τ = 18 is 0.07, below the two-particle threshold 2m = 0.2–0.6. The tail is also nearly the same for m = 0.1, 0.2 and 0.3. A real two-particle tail cannot behave like this, so for τ ≳ 6 the tail is numerical, not spectral.
- **The gate was designed too loosely.** C(τ ≥ 6) is about 1e-4 of Π(Q), the same size as Π's own L 20 → 24 change (2e-4). The 32-point Q check then fails by aliasing that flat tail.
- The Hodge control's alternating signs are at the 1e-5 level, inside the same floor. So neither B1 nor B2 says anything about the sign of the spectral weight.
- What a working version needs: Π(Q) converged to about 1e-7 relative, as the balanced uniform term already is (GC110 lesson), or a correlator built from mass differences that cancel the mass-independent lattice part.

## Separate recompute

`src/exgc124_recompute.py` reads only the raw records. It uses least-squares PV weights, writes the + stiffness out by hand, computes C(τ) by direct cosine sums (the scorer uses an inverse FFT), and finds the B3 zeros with a Chebyshev fit and numpy roots (the scorer uses a power-basis fit). It reproduces m_g/μ, Π(0), F(0), one G, the C(τ) signs and Hankel eigenvalues, and every B3 speed and residue to the digits shown. Shared dependencies: the raw records, the response engine, and GC118's result json for s = 1.

## Deviations and disclosures

- The scorer and recompute were written before any record existed. They were committed (4b0e5d6) after a first scorer run on partial Part A data, with no changes.
- B3 uses one uniform job per flavour and channel (b3u) for the subtraction, instead of rebuilding it from invariants (logged before production).
- The s = 1/√2 point ran at L 24 only. The grid gate is at s = 1/2, the hardest point, where L 28 and L 32 agree to 5e-6.

## What this means for the mechanism goal

Part A removes the paper's main tensor caveat in the standard way: the leftover raw graviton mass is a lattice discretisation effect of the counted vacuum, not a cosmological-constant problem, and it needs no tuning. B3 shows a positive-norm graviton on the light cone in both polarisations at nonzero momentum. What is still missing for "ghost-free" is direct evidence that the matter continuum's spectral weight is positive. That needs the precision redesign above. This remains consolidation of the CVM tensor sector, not a new mechanism step.

## Files

`spec/EX-GC124_plan.md`, `src/exgc124.py`, `src/exgc124_score.py`, `src/exgc124_recompute.py`, `results/EX-GC124/records/` (405), `EX-GC124_results.json`, `EX-GC124_recompute.json`, `runA.log`, `runB.log`.
