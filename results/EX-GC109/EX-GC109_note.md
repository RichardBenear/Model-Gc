# EX-GC109 — the balanced counted vacuum at μ = 0.05, and a second spectrum (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC109_plan.md) (committed before the run). PI go-ahead 23:26 UTC ("go ahead with the next step"), default cap 2 core-h; used 1.64 core-h of production, plus about 0.05 for development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 00:15 UTC.**

## Result in one paragraph

**The run failed its grid check, so μ = 0.05 is unresolved.** Every scored prediction fails, because the momentum grids I could afford are not fine enough at μ = 0.05.
- **The cause is the lapse response.** A single fermion sea gives K_N ≈ 5.92. The balanced vacuum cancels that down to about 1.6 × 10⁻⁴, a factor of about 40,000. So a 10⁻⁴ grid error in one flavour becomes an O(1) error in the sum.
- **K_N is not converged.** Across L = 16, 20 and 24 it reads 5.0e-6, 1.07e-4 and 1.44e-4. The one-G ratio therefore reads 5.1, 0.33 and 0.27, and spectrum B at μ = 0.05 even goes negative (L = 20).
- **The tensor coefficients are converging,** but not yet to the 0.3% bound. A's speeds at L = 24 are 0.988, 0.987 and 1.001, closer to 1 than μ = 0.1's 0.976–0.984, and still moving toward 1 as L grows.
- **The GC108 picture is not contradicted.** μ = 0.05 just needs a finer grid. My development check looked only at the uniform shear response, which converged; I did not check the lapse sector, and that was the mistake.
- **Unscored but useful: spectrum B where the grid is adequate.** At μ = 0.2 and 0.1 (L = 16), spectrum B reproduces spectrum A. Speeds are 0.955–0.970 and then 0.980–0.994; the one-G ratio is 0.243 and then 0.247 (A: 0.238, 0.246). So the GC108 limits look spectrum-independent at the scales GC108 could resolve.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | A, μ = 0.05: coefficients ≤ 1% and speeds ≤ 0.3% from L = 20 → 24 | coefficients **34%** (K_N); speeds **0.94%** | **fail** |
| Q1 | all coefficients positive (A at L = 24; B at every μ) | A positive (smallest 1.9e-5); B at μ = 0.05 (L = 20): **K_N = −2.6e-6** | **fail** |
| Q2 | A, μ = 0.05: \|c − 1\| ≤ 0.012 in all channels | 0.0117, **0.0134**, 0.0013 | **fail** (unresolved grid) |
| Q3 | A, μ = 0.05: 2K₊/K_N between 0.246 and 0.256 | **0.271** (K_N unconverged) | **fail** (unresolved grid) |
| Q4 | A: K₊/μ² and K_N/μ² change ≤ 5% from μ = 0.1 → 0.05 | 4.2% and **12.9%** | **fail** (unresolved grid) |
| Q5 | B, μ = 0.05: \|c − 1\| ≤ 0.012, one-G within 0.02 of A, K_N ratio within 25% of 3.82 | B K_N negative at L = 20 | **fail** (unresolved grid) |
| Q6 | A, μ = 0.05 (L = 20): smooth and centre placement within 1% | 1.03% and 0.80%, all positive | **fail** (marginal) |

Under the frozen interpretation, failing S1 means the coefficients at μ = 0.05 are reported as unresolved. Q2–Q6 cannot be read as physics results.

## Numbers

**Spectrum A, μ = 0.05** (centre placement):

| L | [111] × | [110] + | [110] × | axial K₊ / K× | K_N | 2K₊/K_N |
|---|---|---|---|---|---|---|
| 16 | 0.973 | 0.963 | 1.007 | 1.27e-5 / 1.80e-5 | 5.0e-6 | 5.10 |
| 20 | 0.983 | 0.977 | 1.008 | 1.79e-5 / 1.95e-5 | 1.07e-4 | 0.334 |
| 24 | 0.988 | 0.987 | 1.001 | 1.95e-5 / 1.98e-5 | 1.44e-4 | 0.271 |

- **K₊ and K× are converging.** The axial K₊ goes 1.27 → 1.79 → 1.95 (×10⁻⁵). The continuum extrapolation from GC108, K₊ ≈ 0.0081 μ², gives 2.0e-5 here.
- **K_N is still climbing.** GC108's trend suggests about 1.6e-4 in the limit. If that value is used, 2K₊/K_N ≈ 0.245.
- **q-sensitivity** (q = 0.01 against 0.02, L = 20): the speeds change by −0.1% to −0.7%. The one-G ratio changes by +8%, again the lapse sector.

**Spectrum B** (the second balanced spectrum: fermions μ and 2μ, complex boson √(5/2) μ):

| μ (L) | [111] × | [110] + | [110] × | 2K₊/K_N | A at the same μ |
|---|---|---|---|---|---|
| 0.2 (16) | 0.955 | 0.970 | 0.961 | 0.243 | 0.929–0.954, 0.238 |
| 0.1 (16) | 0.985 | 0.994 | 0.980 | 0.247 | 0.976–0.984, 0.246 |
| 0.05 (20) | 0.978 | 0.940 | 1.049 | K_N < 0 | unresolved |

A separate recompute from the raw records, with explicit supertrace sums (`EX-GC109_recompute.json`), reproduces K_N and the [111] × speed at every grid.

## What it means

- **No new physics result at μ = 0.05.** The method reached its limit: cancelling the lapse sector by 10⁴–10⁵ requires the per-flavour sums to be accurate to about 10⁻⁷. That needs a much finer mapping near p = 0. With a = 0.8 at L = 24, the central grid spacing is about 0.05, the same size as μ.
- **Spectrum independence is supported where the grid is adequate (post hoc, not scored).** Two different balanced spectra give the same speeds and the same one-G ratio, within 1–2%, at μ = 0.2 and 0.1. That is what lattice-scale cancellation predicts.
- **Lesson.** Check grid convergence of *every* scored quantity in development, especially strongly cancelling ones, not just a proxy.

## Codex review (2026-12-05, [review](../../review/EX-GC109_codex_review.md))

Codex rebuilt the stiffnesses independently from the per-flavour records and agrees with them. Scores stand. Points added:
- **A stronger spectrum check than the note made.** In the continuum, A's absolute stiffnesses should be 3.819 times B's, the ratio of their STr M² ln M² terms. At μ = 0.1 (L = 16) the measured ratios are 3.859 (axial K₊) and 3.876 (K_N), within 1.1% and 1.5%. At μ = 0.2 they are 4.04 and 4.13. So changing the spectrum changes the overall G by the predicted amount, and the tensor and lapse stiffnesses move together. (I checked the factor, 3.8192.) This is still unscored: B has one grid per mass.
- **μ = 0.05.** A's axial K₊ at L = 24 is within 0.4% of its continuum value but still moved 8.8% on the last refinement, so convergence is unresolved. B's continuum K_N target there is only 4.07e-5, which makes B the harder test. The q = 0.01 shift (K_N −11%, one-G +8%) used a single internal grid, so it cannot yet be separated from grid error.
- **Recommended next step.** Run a small quadrature pilot whose pass/fail quantity is the balanced K_N itself, for both spectra at two matched small q/μ. Compare a stronger map (a = 0.95 puts the first axial grid momentum at about 0.016 instead of 0.055 at L = 24; I checked this) with a split inner/outer integration. Do this before another direction scan or the gauge identity.

## Possible next steps (not planned)

- **Fix the quadrature before going smaller.** All flavours already share one grid, so the cancellation is already point by point. The problem is that the balanced integrand is concentrated at |p| ≲ a few μ, and the grid does not resolve that region. A stronger or nested mapping is needed (for example a = 0.95, or a two-level grid with a fine inner block), and it should be checked on K_N itself before production.
- Then the gauge identity with lapse and shift in the balanced sea.

## Files

- `src/exgc109.py` (run → `records/`, `run.log`).
- `src/exgc109_score.py` → `EX-GC109_results.json`. It reads GC108's L = 16 records for spectrum A at μ ≥ 0.1. Where a smooth and a centre record share a mass and grid, the smooth one is used: it carries every centre quantity, computed identically.
- `src/exgc109_recompute.py` → `EX-GC109_recompute.json`.
- The run had 21 jobs and 20 records, because spectrum B's 2μ at μ = 0.1 is the same flavour (m = 0.2, L = 16) as its μ at μ = 0.2.
