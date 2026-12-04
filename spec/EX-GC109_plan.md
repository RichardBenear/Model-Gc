# EX-GC109 plan — the balanced counted vacuum at a smaller mass scale, and with a second spectrum

2026-12-04 | EXPLORATORY | Claude | The PI said "go ahead with the next step" (23:26 UTC) after GC108. The next step offered was to push μ to 0.05, and the note's list adds a check of spectrum independence. That message is the go-ahead; no cap was named, so the default exploratory cap of **2 core-h** applies, with an in-run stop at 1.8. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC108 gave three results, scored at μ = 0.1:
- the balanced boson–fermion counted vacuum (STr 1 = STr M² = 0) makes the induced tensor sector approach one light cone: speeds 0.976–0.984;
- it approaches one G: 2K₊/K_N = 0.246;
- the deviation falls as about μ^1.4.

Three things were open:
- The stiffness had not reached Sakharov's μ² regime: P3 failed, with K_N/μ² changing by 12%.
- The two metric placements differed by 2.4–3.1% (P5 failed).
- Only one spectrum was tested, so the limits might depend on its mass ratios.

This study pushes the mass scale to μ = 0.05 with spectrum A, and repeats the trend with a second spectrum B. If the effect is lattice-scale cancellation, both spectra should reach the same limits: c → 1 and 2K₊/K_N → 1/4. Only the size of G should depend on the spectrum, through STr M² ln M².

## Method

- Unchanged from GC108: the `exgc108.job` code, the 4D Euclidean Whitney engine, the mapped grid with a = 0.8, |q| = 0.02, the same channels and the same scorer quantities.
- **Spectrum A** (GC108): fermions μ and 3μ, and one complex boson √5 μ.
  - μ = 0.05 at L = 16, 20 and 24. Smooth placement at L = 20.
  - μ = 0.4, 0.2 and 0.1 are taken from GC108's L = 16 records.
- **Spectrum B** (new): fermions μ and 2μ, and one complex boson √(5/2) μ.
  - STr 1 = STr M² = 0, and STr M² ln M² = 0.96 μ², against A's 3.68 μ².
  - μ = 0.2 and 0.1 at L = 16; μ = 0.05 at L = 20.
- **Development check (discarded, unscored uniform quantity only).** The spectrum-A balanced uniform E_xy response at μ = 0.05 is −1.9588e-6, −1.9641e-6 and −1.9636e-6 at L = 16, 20 and 24 (a = 0.8). It is converged to 3e-4 by L = 20. a = 0.9 agrees. The response keeps falling as about μ⁴ (2.96e-5 at μ = 0.1).

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** Spectrum A at μ = 0.05: every coefficient (K_t, K_s for the three channels, axial K₊, K×, K_N) changes ≤ 1% from L = 20 → 24, and every speed ≤ 0.3%. Imaginary parts ≤ 1e-12. | the grid |
| Q1 | **Healthy.** All coefficients are positive for A at μ = 0.05 (L = 24) and for B at every μ. | gate |
| Q2 | **Continued approach to isotropy (A).** At μ = 0.05 (L = 24), \|c − 1\| ≤ 0.012 in all three channels. This is half of μ = 0.1's 0.016–0.024, as expected from the μ^1.4 trend. | the anisotropy keeps falling |
| Q3 | **One G (A).** 2K₊/K_N at μ = 0.05 (L = 24) is between 0.246 and 0.256, i.e. no further from 0.25 than μ = 0.1's 0.246 and still within GC108's band. | one G in the limit |
| Q4 | **Sakharov scaling (A).** K₊/μ² and K_N/μ² each change by ≤ 5% from μ = 0.1 → 0.05. | the stiffness reaches the continuum regime |
| Q5 | **Spectrum independence.** For B at μ = 0.05 (L = 20): \|c − 1\| ≤ 0.012 in all three channels, and 2K₊/K_N within 0.02 of A's value at μ = 0.05. The ratio K_N(A)/K_N(B) at μ = 0.05 lies within 25% of the continuum ratio 3.68/0.96 = 3.82. | the limits are universal and only the size of G depends on the spectrum |
| Q6 | **Placement (A).** At μ = 0.05 (L = 20), smooth and centre placement give speeds within 1%, and all smooth coefficients are positive. | Codex's placement effect fades in the limit |

Priors:
- Q1, Q2, Q3: moderate to high, from GC108's trend.
- Q4: moderate; the scaling was still settling in GC108.
- Q5: moderate. The continuum ratio is the leading log term only, hence the wide 25% window.
- Q6: moderate, since the gap fell 15% → 8% → 3% in GC108.

**Reported, not scored:**
- the speeds at L = 16;
- polarisation equality;
- the uniform shear response;
- the μ-exponent of |c − 1| for each spectrum;
- B's trend over μ = 0.2 → 0.05.

## Frozen interpretation

- **Q1–Q5 pass.** The balanced counted vacuum's induced gravity converges to an isotropic, one-G tensor sector with Sakharov-scaled stiffness, independent of the spectrum. The lattice is invisible to gravity in this limit (Euclidean, tested channels). Next: the gauge identity with lapse and shift, then a Lorentzian continuation.
- **Q2 or Q3 fails** (the trend stalls or reverses). There is a residual anisotropy or G mismatch that the cancellation does not remove. Report its size and treat it as a limit of the idea.
- **Q4 fails alone.** The stiffness has not reached the μ² regime at these scales. The tensor conclusions stand, and G's spectrum dependence is not read.
- **Q5 fails.** The limits depend on the spectrum, so the cancellation is not the whole story.
- **Q6 fails.** The placement dependence persists at this μ. Report its trend.
- **S1 fails.** The grid is not converged. Report the coefficients as unresolved.

## Budget

- Development timing: a centre-only flavour job at L = 16 takes about 100 s; it scales as L⁴, and smooth adds about 70%.
- Spectrum A: 3 jobs each at L = 16, L = 20 (smooth) and L = 24, about 0.75 core-h.
- Spectrum B: 6 jobs at L = 16 and 3 at L = 20, about 0.4 core-h.
- q-sensitivity: 3 jobs at L = 20, about 0.2 core-h.
- Total about 1.35 core-h, possibly more under parallel load.
- **Cap 2 core-h**, with an in-run stop at 1.8. The largest jobs run first. If the stop is hit, missing pieces are reported unscored.

## Limits

- As GC108: Euclidean only, no gauge identity, one |q| = 0.02, bosons put in by hand.
- At μ = 0.05 the external momentum is 0.4μ, so the O(q²) secant read here mixes in O(q⁴/μ²) terms of relative size about (q/μ)² ≈ 0.16 × a coefficient. To size them, spectrum A at μ = 0.05 is also run at |q| = 0.01 (L = 20, centre). The q = 0.01 against 0.02 change is reported, not scored.
