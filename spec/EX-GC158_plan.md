# EX-GC158 plan: long-wave (k^2) coefficient on a fine regular lattice vs the continuum (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-18 21:29 UTC: "Go ahead with the next plan and close what hasn't been closed",
relaying Codex's GC157 review (fine regular lattice; continuum at the exact wavelengths; longer waves at fixed masses
and spacing; extract the k^2 coefficient and compare with Einstein; a second spacing; check transverse box size).
Frozen with this commit. Claude: all roles. Closure: PI only.

## What can and cannot be tested (desk, before the run)
The Einstein (EH) coefficient is the k -> 0 limit of the continuum response in a box much larger than the lightest
regulator's Compton length. Continuum readings (results/EX-GC158/targets.json, ratio R = D / D_EH):

| transverse box x m_light | ripple length 8 | 16 | 32 | 64 |
|---|---|---|---|---|
| 0.6 (transverse 2) | -0.140 | -0.153 | -0.156 | -0.160 |
| 1.2 (transverse 4) | -0.49 | -0.59 | -0.62 | |
| 2.4 (transverse 4, masses x2) | -0.16 | -0.008 | +0.055 | |
| 2.4 (transverse 8) | -0.29 | -0.16 | | |
| 4.8 (cubic box 8, masses x4, EX-GC154) | +0.77 | | | |

So even the continuum shows the Einstein sign only once the box is several Compton lengths across and k << m.
With heaviest m a <= 0.15 (needed for continuum agreement, EX-GC157) and the 1:4 regulator spread, m_light a =
0.0375, so transverse x m_light >= 5 would need a transverse lattice of ~130 cells (8,000+ Bloch blocks per build):
out of reach of this solver. What this run can test is the step the lattice owns: **does the lattice reproduce the
continuum long-wave coefficient on the same torus, at two spacings?** The Einstein value then rests on the
continuum (heat-kernel) side, shown by the readings above.

## Setup
- Physical box: transverse 2, ripple length L_p = 8, 16, 32 (scored) and 64 (coarse only, reading); physical masses
  0.3-1.2 (+-), weights (1, -2, 9/7, -2/7). D = 2 [Pi(2) - Pi(1)], even part (D(+m) + D(-m))/2.
- Fine (F, a = 1/8): lattice L = 64, 128, 256, Lt = 16, masses 0.0375-0.15. Coarse (C, a = 1/4): L = 32, 64, 128,
  256, Lt = 8, masses 0.075-0.3. Engine src/exgc155.py unchanged.
- Three builds only (flat, cos1 +0.01, cos2 +0.01): with L a multiple of 32 the cos/sin and +eps/-eps builds are exact
  lattice translates (checked on all EX-GC157 records: equal to 5e-11), so Pi(n) = 2 [ln det(+) - ln det(0)] / eps^2.
- Records keep every block; scorer differences block by block (math.fsum); recompute uses exact sums of totals.
- Continuum targets: cutoff 8 / grid 6 (cutoff 6 / grid 4 agrees to 3e-6, i.e. <= 0.3% of D_EH).
- Long-wave coefficient: R(L_p) = D / D_EH(L_p) with D_EH = 6 Lt^3 (2 pi)^2 / L_p x (-7.9e-5) (physical units),
  fitted as R = r0 + r1 k^2, k = 2 pi / L_p, over L_p = 8, 16, 32 (least squares). r0 is the k^2 coefficient in
  Einstein units; continuum r0 (transverse 2) = -0.158.

## Rules (frozen)
- **E1 (fine lattice = continuum at every wavelength):** |y_F - c| <= 0.05 |D_EH| at L_p = 8, 16, 32.
- **E2 (fine long-wave coefficient):** |r0_F - r0_cont| <= 0.05.
- **E3 (refinement converges):** |r0_F - r0_cont| <= 0.5 |r0_C - r0_cont| (halving the spacing at least halves
  the coefficient error; a^2 would quarter it).
- **Decision:** all pass -> the lattice reproduces the continuum long-wave coefficient on this torus at two spacings;
  the Einstein value itself needs a transverse box >> 1/m (continuum readings), out of reach of this solver.
  Otherwise report which rule failed.
- Readings: C at L_p = 64; transverse check against EX-GC156 S8 (same lattice and masses, transverse 4, L_p = 8:
  0.09 D_EH off its continuum) and EX-GC157 B8 (a = 1/8, box 4 x 2^3: 0.004 D_EH).

## Development (cloud, disclosed before the run)
- Coarse C32 / C64 (L_p = 8 / 16): even part +0.000681 / +0.000378 against continuum +0.002621 / +0.001429:
  deviation -0.104 / -0.112 D_EH, roughly constant, so the coarse lattice's long-wave coefficient is off by ~0.11
  (R = -0.036 / -0.040 vs continuum -0.140 / -0.153).
- Forecast for F: if the error scales as a^2, -0.11/4 ~ -0.03 D_EH (E1-E3 pass); if as a, ~ -0.055 (E1 narrow fail).
  EX-GC157's half-box at a = 1/8 was +0.004 D_EH.
- Cost (cloud ~ PC per LU on this lattice, EX-GC156): LU 8 / 20 / 41 s at L = 64 / 128 / 256; builds 45 / 134 /
  250 s; combinatorics L = 128 600 s (peak 4.2 GB), L = 256 1160 s (peak 8.3 GB, main process only, before the pool).

## Budget and command
F64 ~1.8, F128 ~4.8, F256 ~10.4, C (all four) ~2.2, combinatorics ~0.5 -> about 20 PC core-h. In-run stop 45
(GC158_STOP_H). 3 workers (the L = 256 tasks hold ~3 GB each; nothing else should run). Command:
`$env:MODELG_WORKERS=3; python src/exgc158_run.py run`, then `python src/exgc158_score.py`,
`python src/exgc158_recompute.py`. Records `results/EX-GC158/`. The C32/C64 dev records are cloud-only and are
recomputed on the PC.
