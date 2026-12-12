# EX-GC143 note: light's speed vs its energy on the random substrate (EXPLORATORY)

CVM, our construction. Plan `spec/EX-GC143_plan.md` (frozen, commit 320be96). PI go-ahead 2026-12-12 20:26 UTC
(card "Run it, cap 2.5 core-h (cloud)"). Run in the cloud (Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1).
Cost: 1.70 core-h ledger + ~0.2 lost (one worker killed for lack of memory, run restarted with 2 workers) + 0.12
recompute = ~2.0 of 2.5. **PI CLOSED 2026-12-12 22:24 UTC** (verdicts unchanged; F5 fail stands).

## Result in one paragraph
Light on the CVM's random substrate has **no linear energy dependence** of its speed (the effect Fermi and LHAASO rule
out at the Planck scale): the fitted linear coefficient is at most 4e-7 in every sample, direction and polarisation,
as the time-reversal and parity symmetry of the counted Maxwell action requires. The speed is exactly 1 at low energy
in every single sample. On a substrate random **only in space** (continuous time), the leading effect is quadratic,
the same in every direction, and slightly **subluminal**: omega^2 = k^2 (1 + alpha (ka)^2) with alpha = -0.0242 to
-0.0244 (L 4, 8, 12; converged). On the **4D Euclidean random substrate** (the one used in GC133E/137/141), the kernel
shows no direction dependence within noise (A = -0.0008 +- 0.0005 at L4, -0.0003 +- 0.0007 at L5, under 1% of the
regular lattice's 0.123), so its averaged photon has no dispersion at this order once continued to real time. The
**regular lattice** is strongly direction-dependent in both 3D (A = 0.098) and 4D (0.123), and superluminal along
the body diagonal. Gates G1-G4 and forecasts F1-F4, F6, F7 pass; **F5 fails narrowly** (sample-to-sample spread
shrinks more slowly than forecast from L8 to L12).

## Scores (results/EX-GC143/score.json)
| item | value | criterion | verdict |
|---|---|---|---|
| G1 gauge + Hermitian | K d0 <= 8e-14, herm <= 5e-11 | 1e-10, 1e-9 | PASS |
| G2 two solver routes | 5e-12 (relative to k^2) | 1e-8 | PASS |
| G3 +k vs -k | 0 | 1e-12 | PASS |
| G4 photon modes found, no failures | all rows, 0 errors | | PASS |
| F1 no linear term (3D random) | max abs b1 = 4.4e-7 | < 1e-5 | PASS |
| F2 speed exactly 1 at low energy | max abs r = 0.059 | <= 0.1 | PASS |
| F3 space-random alpha | -0.0242 (L8), -0.0244 (L12); diff 0.0002 | in [-0.030, -0.018], diff < 0.003 | PASS |
| F4 space-random isotropy | A = 0.0002 +- 0.0006 (L8), -0.0003 +- 0.0004 (L12) | < 3 SE and < 0.005 | PASS |
| F5 self-averaging L12/L8 | sd(alpha) ratio **0.77**; split ratio 0.48 | [0.35, 0.75]; [0.35, 0.80] | **FAIL** (narrow) |
| F6 4D random | alpha -0.0395 / -0.0400 (< 0 by 50+ SE); A -0.0008 / -0.0003 | alpha < 0, abs A <= 0.006 | PASS |
| F7 4D linear check | max abs(r(.05) - r(.1)) = 5.8e-5 | < 1e-3 | PASS |

Per point (k = 0.1; alpha = mean over directions and polarisations; A = r[111..] - r[100..]; split = polarisation spread):
| point | samples | alpha | sd(alpha) | A | split |
|---|---|---|---|---|---|
| regular 3D | 1 | +0.0235 | | **+0.0976** | 0.022 |
| random 3D L4 | 40 | -0.0245 +- 0.0011 | 0.0070 | +0.0030 +- 0.0017 | 0.0127 |
| random 3D L8 | 40 | -0.0242 +- 0.0003 | 0.0020 | +0.0002 +- 0.0006 | 0.0050 |
| random 3D L12 | 16 | -0.0244 +- 0.0004 | 0.0016 | -0.0003 +- 0.0004 | 0.0024 |
| regular 4D | 1 | +0.0297 | | **+0.1228** | 0.036 |
| random 4D L4 | 40 | -0.0395 +- 0.0005 | 0.0031 | -0.0008 +- 0.0005 | 0.0120 |
| random 4D L5 | 12 | -0.0400 +- 0.0007 | 0.0025 | -0.0003 +- 0.0007 | 0.0078 |

## Separate recompute (results/EX-GC143/recompute.json)
Every 8th random sample (B4L5 excluded, as frozen) plus the regular references rebuilt and solved by the gauge-penalty
route: largest difference from the production eigenvalues 2.9e-11 (relative to k^2), 19 samples. Point means and A
re-derived with separate loops agree exactly; medians and bootstrap errors agree with the scorer's means and SEs.
Shared dependency: exgc143.build/operators (complex, Whitney masses, Bloch phases).

## Deviations and lessons
- One worker was killed for lack of memory during the L12 3D jobs (L12 jobs peak ~5 GB; 4 workers plus a 2 GB main
  process exceeded the 15 GB container). A lost task hangs the ordered pool, so the run was stopped (85 records kept)
  and resumed with 2 workers, in-run stop lowered from 2.2 to 2.0 to stay inside the cap. Up to ~0.2 core-h lost work
  is not in the ledger. Logged before the restart.
- The development hint of a 4D direction dependence (-0.0030 +- 0.0007 from 4 samples) did not survive 40 samples
  (-0.0008 +- 0.0005). It was noise, not a box effect.

## F5 (failed) - reading, post hoc
sd(alpha) falls 0.0070 -> 0.0020 -> 0.0016 at L 4, 8, 12. L4 -> L8 is faster than volume scaling (0.29 vs 0.35),
L8 -> L12 slower (0.77 vs 0.54; bootstrap 68% range 0.62-0.91, no outlier: median-based sd gives the same). With 16
samples at L12 this is about 1.5 sigma from volume scaling. Not resolved; the mean alpha and the isotropy do not depend
on it. The polarisation splitting (single-sample birefringence) does shrink as forecast (0.48).

## What this means for the observational bounds (reading)
- Group velocity v = 1 + (3/2) alpha (E/E_a)^2, E_a = hbar c / a. Space-random: alpha = -0.024 gives E_QG,2 =
  E_a / sqrt|alpha| ~ 6.4 E_a, subluminal (no photon decay). LHAASO GRB 221009A (E_QG,2 > 6e-8 E_Planck) then needs a
  grain smaller than ~1e8 Planck lengths.
- Regular lattice: the [111] polarisations have alpha ~ +0.069 (superluminal); photon decay bounds (E_LV,2 >
  ~1.6e-4 E_Planck) need a < ~2e4 Planck lengths. Also passes for a Planck-scale grain; its distinguishing feature is
  the direction dependence, which present bounds do not reach at quadratic order.
- Linear term: zero by symmetry, numerically below 4e-7; LHAASO's E_QG,1 > 10 E_Planck is satisfied for any grain.
- 4D Euclidean random: the averaged kernel's quadratic term (alpha ~ -0.040) is direction-independent within 1% of
  the lattice's anisotropy, so it is a function of p^2 only and drops out on the light cone after continuation.

## What it does not show
Real-time propagation through one 4D realisation (the 4D statement is about Euclidean ensemble averages);
attenuation by scattering; a discrete time step; the counted lapse weights (flat space, N = 1 throughout).
