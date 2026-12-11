# EX-GC135 note: real-time gravity in the CVM. The graviton is a light-speed wave carrying Newton's G at every frequency tested, and the slow growth does not fade at short wavelengths

2026-12-11 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC135_plan.md) (forecasts frozen 61f1340; driver, scorer, recompute 951a4cc, before any production record) | PI go-ahead on decision card 2026-12-10 23:40 UTC ("Run it, cap 9 core-h (cloud)"). Used **7.26 core-h** in the ledger (phase 0 0.28, production 6.98), plus about 0.65 lost when the cloud container restarted mid-run (logged), so about 7.9 of 9. 93 records. Cloud, Linux, Python 3.13, numpy 2.x (platform in each record). Counted-Vacuum Model (CVM), our construction. **PI CLOSED 2026-12-11 15:09 UTC** (Richard: "go ahead and close 135 / 136").

## Result first

**All gates and all four scored forecasts pass, at both momenta.**

| s = 1 (μ 0.1) | GC132 (k = 0.1μ, O(p²)) | k = 0.5μ (L 16) | k = μ (L 20) | GR |
|---|---|---|---|---|
| graviton speed (two polarisations) | 1 | 1.00025, 1.00019 | **1.00072, 1.00066** | 1 |
| radiation G ÷ Newton G | 1.026 | 1.028 | **1.026** | 1 |
| extra scalar modes, v | 0.983 ± 0.181i, 0.990 ± 0.141i | 0.975 ± 0.185i, 0.999 ± 0.138i | **0.980 ± 0.183i, 0.995 ± 0.142i** | none |
| extra vector mode, v | 0.985 ± 0.170i | 0.986 ± 0.171i | **0.987 ± 0.170i** | none |
| largest growth rate ÷ (c k) | 0.18 | 0.185 | **0.183** | 0 |

What this says, plainly:

- **The good part holds in real time.** At real frequency the graviton is a light-speed wave to 0.07% at k = μ, the vacuum's own mass scale. The waves carry the same G as the static pull at every frequency tested. The two predictions that rest on Lorentz covariance of the induced response (T1, T2) hold well inside their tolerances.
- **The growth does not fade.** The would-be constraint modes stay complex, with growth rate ≈ 0.18 c k, unchanged from k = 0.1μ (GC132) through 0.5μ to μ. The kernel changes by O(1) over that range, but the mode speeds move by less than 0.01. So the relabelling defect is a fixed share of the response at every wavelength up to the mass scale, not a long-wavelength effect. At s = 1 a growing mode gains a factor e^{2π × 0.18} ≈ 3 per wave period.

**Reading (frozen form, plan "What each outcome would mean"; X1 pass).** On a regular counted lattice, GR's constraint sectors are unstable at the vacuum's own scale, at a rate ~0.18 s × (frequency). In the CVM that scale is of order the Planck scale, because 1/G comes from the vacuum masses. So a regular lattice works only as a continuum approximation (s → 0); real Planck-scale discreteness on it would be unstable. A random substrate built with intrinsic rules has exact relabelling invariance (GC133, and the Stage 0c argument), and so has no such modes. In mechanism terms: **stable, causal gravity needs a substrate with no labels, not just a fine one.**

Two limits apply. This is s = 1 only; GC132 showed the rate ∝ s at k = 0.1μ, and s = 1/2 at k = μ (L 28) is outlined, not run. Frequencies above the pair threshold (ω > 2μ) are not covered.

## Scores (registered, not re-scored)

| | Prediction | k = 0.5μ | k = μ | Verdict |
|---|---|---|---|---|
| G1a | `respBc` = GC132 record ≤ 1e-9 | 1.5e-15 | | pass |
| G1b | mirror identity ≤ 1e-9 | 6.0e-16 | | pass |
| G1c | Cauchy mean ≤ 1e-10 | 3.5e-15 | | pass |
| G2 | L 16 vs L 20 at k = μ: speeds ≤ 0.0033, extra modes ≤ 0.03, G ≤ 0.0067 | | TT 3.0e-4, scalar 0.022, vector 0.0027, G 0.0016 | pass |
| G3 | degree 7 vs 5 interpolant, same bounds | ≤ 9e-9 | ≤ 2.1e-7 | pass |
| T1 | \|Re v_TT − 1\| ≤ 0.01, \|Im v_TT\| ≤ 1e-3 | 0.00025 | 0.00072 | pass, pass |
| T2 | \|G_rad/1.026 − 1\| ≤ 0.02 | 0.0014 | 0.0002 | pass, pass |
| X1 | 4 scalar + 2 vector complex roots, \|Im v\| in [0.09, 0.30] | 0.138–0.185 | 0.142–0.183 | pass, pass |
| X2 | Re v of extra roots in [0.85, 1.15] | 0.975–0.999 | 0.980–0.995 | pass, pass |

The argument-principle count equals the number of roots found in every block and run.

**Caveat on G2.** The scalar roots moved by 0.022 between L 16 and L 20, inside the 0.03 bound but not by a wide margin. The k = 0.5μ circle has no L 20 run, so its scalar roots carry an uncertainty of about 0.02. That does not affect any verdict (the X1 band is 0.09–0.30). The k = μ L 16 numbers are in `EX-GC135_results.json`.

## Separate recompute

`src/exgc135_recompute.py` → `EX-GC135_recompute.json`, `recompute_agreement.json`. It differs from the scorer in four ways:

- least-squares PV weights;
- tensor t-parity counted from components;
- a polyfit interpolant;
- **bordered** block determinants (transversality as Lagrange rows, no transverse basis), with roots from Delves–Lyness contour moments plus secant, and TT residues from the analytic derivative.

Agreement: every mode speed to ≤ 1.4e-11; G_rad to ≤ 6e-12 relative. Shared dependencies: the raw records, GC132's L 20 uniform records and its static S1 amplitude.

## Deviations and disclosures

- Logged before production: the degree-7 interpolant is the Vandermonde solve (identical to the plan's FFT). The kernel is extended to 10 components in complex arithmetic (`exgc132_score.ext10` casts to real). The recompute methods differ from the plan's wording (listed above).
- The pipeline was checked on L 8 scratch records before production (not science, not kept).
- The cloud container restarted after 16 of 72 circle records. Up to 4 in-flight jobs were lost (~0.65 core-h, outside the ledger). The in-run stop was lowered to 7.95 so the true total stayed under 8.6.
- The plan's time-domain sketch is not made: the modes are complex, so the mode table above says what it would show.

## What this means for the mechanism goal

- Together with GC132, the CVM's linear real-time gravity on a regular lattice is now mapped from k = 0.1μ to μ. It gives GR's radiative sector exactly where GR needs it: light-speed waves carrying Newton's G at every frequency below threshold. It fails GR's constraint structure by a fixed fraction at every wavelength.
- This turns the paper's "full dynamics" open question into a sharper one. The regular-lattice CVM is a consistent continuum theory, but not a viable discrete one. The random intrinsic substrate is the route to real discreteness, because it is relabelling-invariant by construction. The next decisive build is the 4D random spinor substrate (paper open question 4), which would also measure the disorder's size.
- Cheaper follow-ups if wanted: s = 1/2 at k = μ (L 28, ~4× per job), to confirm the rate ∝ s at the mass scale; and the above-threshold response (absorption by pair creation).

## Files

`src/exgc135.py`, `src/exgc135_run.py`, `src/exgc135_score.py`, `src/exgc135_recompute.py`, `src/exgc135_probe*.py`, `src/exgc135_unidev.py`; `results/EX-GC135/records/` (93), `EX-GC135_results.json`, `EX-GC135_raw.json`, `EX-GC135_recompute.json`, `recompute_agreement.json`, `run_gates.log`, `run_prod.log`, `dev/`.
