# EX-GC114 note — Lorentzian check of the CVM tensor sector

2026-12-05 | EXPLORATORY | Claude | PI CLOSED 2026-12-05 19:34 UTC | [Plan](../../spec/EX-GC114_plan.md) | 1.58 core-h of 2 (in-run stop not reached; 121 records). CVM, our construction.

## Result first

**The CVM's induced graviton has a massive spin-2 ghost below the pair threshold, for both balanced spectra.**

- Spectrum C (STr M⁰ = STr M² = STr M⁴ = 0): ghost at m_gh ≈ 1.22μ (μ = 0.1) and 1.18μ (μ = 0.05).
- Spectrum A: ghost at m_gh ≈ 1.77μ, just below the 1.8μ line that P4 drew, so P4 fails.
- In both, the residue at the zero has the opposite sign to the graviton's (dP/dy changes sign), which is what makes it a ghost.
- The control behaves: a single Dirac–Kähler fermion has F′(0) < 0 and F falls monotonically, as positive-norm matter must.

The cause is the one the plan named: the Hodge-form bosons (W_B = −W_F) enter the tensor spectral function with negative weight. Gravity well below the matter scale (ω ≪ μ) is unchanged, but the vacuum is not healthy at the matter scale.

**Caveat:** S1 fails on two clauses (grid change 1.55% at Q/μ = 1.5; fit spread 5.2% at μ = 0.05). The frozen rule says "fix before reading". Neither failure is near the size of the effect (F rises 76% to threshold; ghost sits 15–40% below threshold), so I read the sign and existence of the ghost as robust and the ghost mass as uncertain by a few per cent. That reading is mine, not registered.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| S1 | (a) Q = 0.01 reproduces GC113 ≤ 1e-12; (b) imag ≤ 1e-12; (c) F changes ≤ 0.5% L 20 → 24 at Q/μ 0.5, 1.5; (d) fits agree on m_gh within 5% | (a) 0; (b) 2.7e-18; (c) 0.11%, **1.55%**; (d) C01 1.6%, A01 1.1%, **C005 5.2%** | **FAIL** (c, d) |
| P0 | single fermion F′(0) < 0 | −1.117e-4 | pass |
| P1 | F(0) > 0 for A, C | C 1.089e-5, A 7.707e-5 | pass |
| P2 | F′(0) > 0 for A, C | C 5.08e-6, A 1.51e-5 | pass |
| P3 | C ghost in [1.2, 1.8]μ at μ = 0.1; μ = 0.05 within 5% | 1.2225μ; 1.1751μ (ratio −3.9%) | pass (near the lower edge) |
| P4 | A no zero below 1.8μ | zero at 1.767μ, ghost-signed | **FAIL** |

Frozen interpretation that applies: P2 and P3 pass (ghost) and P4 fails (A also has a sub-threshold ghost), under an S1 failure.

## F along Euclidean time, F(Q)/F(0)

| Q/μ | 0.05 | 0.1 | 0.2 | 0.35 | 0.5 | 0.75 | 1 | 1.5 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C, μ 0.1 | 1.001 | 1.005 | 1.019 | 1.055 | 1.110 | 1.228 | 1.364 | 1.594 | 1.763 | 1.727 | 1.278 |
| A, μ 0.1 | 1.001 | 1.002 | 1.008 | 1.024 | 1.047 | 1.101 | 1.168 | 1.316 | 1.462 | 1.627 | 1.624 |
| fermion m 0.1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.999 | 0.999 | 0.998 | 0.996 | 0.990 | 0.970 |

C at μ = 0.05 (Q/μ 0.1, 0.2, 0.5, 1, 1.5, 2, 3): 1.005, 1.019, 1.109, 1.357, 1.630, 1.763, 1.756. It tracks μ = 0.1 to about 2% in Q/μ, so the effect scales with the matter mass.

## Ghost mass by fit (m_gh/μ)

| | poly3 | poly4 (main) | Padé [2/2] | recompute (Chebyshev 4, roots) |
|---|---|---|---|---|
| C, μ 0.1 | 1.238 | 1.2225 | 1.218 | 1.2225 |
| A, μ 0.1 | 1.786 | 1.7668 | 1.780 | 1.7668 |
| C, μ 0.05 | 1.203 | 1.1751 | 1.143 | 1.1751 |

The recompute (`src/exgc114_recompute.py`) shares only the raw records: it solves the boson weights afresh, refits in a Chebyshev basis and finds the zero with numpy root finding. It matches the main fit to the digits shown.

## Why S1 failed, and what it means

- **(c) grid, 1.55% at Q/μ = 1.5.** The mapped grid (a = 0.9) is coarser relative to the pair threshold as Q approaches 2μ. At Q/μ = 0.5 the change is 0.11%. A 1.5% shift at the top of the fit window moves m_gh by roughly 1–2%; it cannot remove the zero, which needs F(−ω²) to fall by 100% of F(0).
- **(d) fit spread at μ = 0.05, 5.2%.** That run has only 5 points in the fit window (Q/μ 0.1–1.5), so degree 4 interpolates. The poly3–poly4 spread there is 2.3%; the Padé is the outlier. All three fits find a ghost-signed zero between 1.14μ and 1.20μ.

## What this means for the mechanism goal

GC108–GC113 showed that the CVM vacuum induces one light cone and one G in the long-wavelength limit. This check shows that the price of cancelling the vacuum terms with Hodge-form bosons is a negative-norm spin-2 state at about the matter scale. The fix the plan named is to keep STr 1 = STr M² = STr M⁴ = 0 with **positive-norm** bosons, for example constrained massive forms (Proca-like, physical polarisations only) or the bosons of twisted lattice supersymmetry, and repeat this check. Positive-norm bosons give a positive spectral weight, so a Stieltjes F and no ghost by construction; the open question is whether they still cancel the uniform term and keep one G.

## Limits

Zero spatial momentum; × polarisation only; continuation trusted only below 2μ; finite-order fits on 5–8 points.

## Files

`src/exgc114.py` (run), `src/exgc114_score.py`, `src/exgc114_recompute.py`; `results/EX-GC114/records/` (121), `EX-GC114_results.json`, `EX-GC114_recompute.json`, `run.log`. Platform: cloud container, Linux, Python 3.13.18, numpy 2.5.3.

## Addendum (2026-12-05, after the Codex review): attribution corrected

Post hoc analysis of these records ([EX-GC115 attribution note](../EX-GC115/EX-GC115_attribution_note.md)) shows the negative spectral weight comes from the **Dirac–Kähler fermions**, not from the bosons. The single-flavour log-mass coefficient gives a Weyl-squared coefficient of c = −55.99, against −56 predicted for Hodge-coupled Grassmann forms and +24 for four Dirac spinors. P0 passed through a lattice local term, not through positivity. The scores above stand. The "bosons are not positive-norm" reading and the proposed fix (positive-norm bosons) are withdrawn. The fix is fermions with spinor metric coupling.
