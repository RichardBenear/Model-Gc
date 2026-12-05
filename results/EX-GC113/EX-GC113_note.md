# EX-GC113 — the vector gauge identity, and a vacuum with STr M⁴ = 0 (results)

2026-12-05 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC113_plan.md) (committed before the run). PI go-ahead 14:54 UTC; default cap 2 core-h. Used 1.91 core-h of production plus about 0.4 of development. **The in-run stop (1.9) tripped before the grid-check run finished**: 2 of 5 flavours for C at μ = 0.1, L = 24 and all of the q = 0.02 run are missing. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 19:34 UTC.**

## Result in one paragraph

**Spectrum A has a gauge-breaking uniform shear term the size of a graviton mass about 4.4 times the matter scale. Spectrum C (STr M⁴ = 0) shrinks it steadily as μ falls. The gauge mode's own stiffness is small but not within the registered 1%.**
- **S1 fails**, because the grid check is incomplete (budget). Under the frozen rule, everything below is read with that caveat.
- **The uniform breaking (P2 passes).** For a transverse pure-gauge shear, covariance requires zero response. Spectrum A instead gives r₀ = −19.1 at μ = 0.1. That is a uniform term equivalent to a wrong-sign graviton mass m_g ≈ 4.4μ, the same relative size at every μ tested.
  - With C, r₀ = −1.98, −0.90, −0.34 at μ = 0.2, 0.1, 0.05 (m_g/μ = 1.41, 0.95, 0.58, falling as about μ^0.65).
  - So the term is the STr M⁴ vacuum piece, and a third supertrace condition removes it in the limit.
- **The two-derivative part (P1 fails narrowly).** The gauge modes' stiffness relative to the physical tensor stiffness is |r₂| ≤ 0.013 on the axis. In the mixed time–space direction it is 0.0005–0.039, against the 0.01 bound. With the grid check unfinished I cannot tell grid error from lattice breaking.
- **C is healthy gravity (P3 passes).** At μ = 0.1, C's K₊ and K× are within 1.0% and 0.1% of its continuum Sakharov value, and the one-G ratio is 0.245 (q = 0.01 secant). This is the same as A's at finite q.
- **Correction to GC112.** I wrote that the balanced vacuum's long-wavelength limit is Einstein–Hilbert. That holds for the derivative terms only. Spectrum A also carries this non-covariant uniform term, which Codex had flagged since GC107. A vacuum like C is needed for the claim.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) reproduce GC112 ≤ 1e-12; (b) imaginary ≤ 1e-12; (c) Fierz–Pauli: vector gauge 0, TT ¼; (d) direct Π(0, e) = reconstruction ≤ 1e-10; (e) C μ = 0.1 L 20 → 24 | (a) 0; (b) 4e-18; (c) 0 (≤ 3e-17), 0.25; (d) **0.62 as first scored, then 1.3e-14 after a coding fix**; (e) **missing** (in-run stop) | **fail** (e) |
| P1 | \|r₂\| ≤ 0.01, vector modes, A and C at μ = 0.1, C at μ = 0.2 | ax_v: −0.0007 (A), −0.013 (C 0.1), +0.005 (C 0.2); mix_v1: 0.039, −0.0005, 0.025; mix_v2: 0.022, 0.036, 0.026 | **fail** |
| P2 | \|r₀(C)\| ≤ 0.1 \|r₀(A)\| at μ = 0.1; \|r₀(C)\| falls; ≤ 0.5 at μ = 0.05; \|r₀(A)\| ≥ 10 | A −19.1; C −1.98, −0.90, −0.34 | **pass** |
| P3 | C, μ = 0.1: K > 0; K₊, K× within 10% of continuum; one G 0.235–0.265 | +1.0%, −0.1%; K_N 9.03e-5; one G 0.2452 | **pass** |

**The coding fix (S1(d)).**
- **The bug.** The scorer reconstructed Π(0, e) with `exgc104.from_inv`, which keeps only the spatial 3 × 3 block. That is fine for the earlier spatial tensors, but wrong for gauge tensors with time components.
- **How it was caught.** The registered check (d) compares that reconstruction with directly computed Π(0, e), and it failed at 0.62.
- **The fix.** The scorer now uses a four-index version. The separate recompute (J-formula) agrees with it to ≤ 1e-10, and S1(d) passes at 1.3e-14.
- **What it affects.** Only the mixed-direction r₀ and r₂ change. Before the fix they were off by factors of up to 10⁵ and meaningless. Axial values and K are unaffected.

## Numbers (|q| = 0.01, a = 0.9)

| | μ (L) | K₊ | K× | K_N | one G | r₀ (ax_v / mix_v2) | r₂ ax_v / mix_v1 / mix_v2 |
|---|---|---|---|---|---|---|---|
| A | 0.1 (20) | 8.10e-5 | 7.72e-5 | 6.59e-4 | 0.2459 | −19.1 / −16.4 | −0.0007 / 0.039 / 0.022 |
| C | 0.2 (16) | 4.40e-5 | 4.30e-5 | 3.64e-4 | 0.2415 | −1.98 / −1.03 | 0.005 / 0.025 / 0.026 |
| C | 0.1 (20) | 1.107e-5 | 1.094e-5 | 9.03e-5 | 0.2452 | −0.90 / −0.49 | −0.013 / −0.0005 / 0.036 |
| C | 0.05 (24 / 28) | | | | | −0.333 / −0.337 (ax_v) | |

- **How r₀ and r₂ are defined.**
  - r₀ = Π(0, e_gauge)/(K_TT^cont μ²), where m_g² = |r₀| μ².
  - r₂ = [Π(q, e) − Π(0, e)]/q² / ½(K₊ + K×).
  - mix_v1 has the same r₀ as ax_v by hypercubic symmetry; the run reproduces this exactly.
- **The longitudinal mode** (reported): r₀ = 69 (A), 19 (C at μ = 0.1) and 20 (C at μ = 0.05). It is not expected to vanish, because it couples to the metric trace, which carries the covariant vacuum-energy tadpole.
- **Recompute.** `EX-GC113_recompute.json` solves the weights from STr Mᵏ = 0, rebuilds the gauge tensors, and uses the J-formula. It agrees with the scorer to ≤ 1e-9 on K and r₀, and to ≤ 4e-6 (relative) on r₂, where the subtraction amplifies round-off.

## What it means

- **The uniform shear term was the gauge breaking.** In spectrum A it is a non-covariant mass-like term with m_g ≈ 4.4μ.
  - Its wrong sign means long-wavelength shear lowers the Euclidean action.
  - Its range is set by the matter masses, so it would screen gravity at the matter scale.
  - GC108–GC112's results on the derivative terms stand, but A on its own is not Einstein–Hilbert gravity.
- **Its source is STr M⁴.** Imposing STr M⁴ = 0 (spectrum C) cuts the term by a factor of 21 at μ = 0.1, and it keeps shrinking relative to μ (m_g/μ ∝ μ^0.65). The derivative terms stay as good: C's tensor stiffness is within 1% of its continuum Sakharov value.
- **Open: the mixed-direction r₂ of 2–4%.** It may be grid error: the subtraction removes a uniform term that is 90–1900 times the gradient term, so a 10⁻⁴–10⁻⁵ grid error in Π would show up at this size. Or it may be genuine lattice breaking. The incomplete grid check was meant to settle this.

## Files

- `src/exgc113.py` (run → `records/`, `run.log`).
- `src/exgc113_score.py` → `EX-GC113_results.json`.
- `src/exgc113_recompute.py` → `EX-GC113_recompute.json`.

## Addendum: grid check finished (PI approved 0.6 core-h, 17:07 UTC; used 0.43)

`src/exgc113b.py` completed spectrum C at μ = 0.1, L = 24. It added the two missing flavours and all three vector gauge modes. The total for GC113 is now 2.35 core-h. Scores are not changed: S1 and P1 stay failed as registered. These are readings.

| C, μ = 0.1 | L = 20 | L = 24 | change |
|---|---|---|---|
| r₀ (ax_v) | −0.8955 | −0.8933 | 0.25% |
| K₊ | 1.1069e-5 | 1.1016e-5 | 0.47% |
| r₂ ax_v | −0.0131 | +0.0008 | |
| r₂ mix_v1 | −0.0005 | +0.0053 | |
| r₂ mix_v2 | +0.0357 | −0.0007 | |

- **S1(e) as registered:** U 0.25% and K₊ 0.47% pass. The ax_v secant moved by 0.0138 K₊, against 0.002, so it fails.
- **What that means.** The gauge modes' r₂ changes by 1–4% between L = 20 and 24, with random sign. At L = 24 all three are within 0.53%.
  - The L = 20 residuals behind P1's failure were therefore grid error. The subtraction removes a uniform term about 90 times larger than the gradient term, so small grid errors are amplified.
  - At the finest grid, the derivative-order vector gauge identity holds within 0.5% in the axial and mixed time–space directions.
  - The μ = 0.2 (L = 16) and spectrum A (L = 20) values of 2–4% are most likely the same grid effect, but they were not rerun.
- **Recompute.** `EX-GC113_recompute.json` agrees at L = 24 as well.

**Revised reading.**
- The balanced vacuum's induced action is covariant at two-derivative order, in every tested gauge direction, to the grid resolution (≤ 0.5% at L = 24).
- Its only gauge breaking is the uniform shear term, set by STr M⁴.
- With STr M⁴ = 0 (spectrum C), that term shrinks as μ falls (m_g/μ ∝ μ^0.65).
- Next: the Lorentzian check with spectrum C.
