# EX-GC152 plan: does the random-vs-spread gap fade with lighter regulator fields? (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-17 00:29 UTC: "yes, do the plan but don't worry too much about overrunning
core-hours on my PC since this will run while I am sleeping." Prompted by a ChatGPT reading of Benincasa and Dowker
(arXiv:1001.2725): causal-set curvature needs an averaging scale between the point spacing and the wavelength.
Frozen with this commit. Claude: all roles. Closure: PI only.

## Question
Per regulator field, the box-8 ripple response D is about -840 on random (Poisson) points and -480 on rmin 0.85
points; the Einstein-type number (about +-1) is what survives the Pauli-Villars combination, a 1e-3 remainder of a
cell-scale term (EX-GC149/151 records). Our "averaging scale" is the regulator Compton length 1/m, now 0.8-3.3
spacings, so the heaviest fields see single cells. If every mass is scaled down by s, does the gap between random and
spread points fade faster than the Einstein term itself (which scales as s^2, since 1/G ~ STr m^2 ln m^2)?

## Design
- Box 8, the EX-GC149 points and probes: Poisson 'P' s0-5 and hard-core 'H085' s0-5 (P s0-3 and H085 s0-5 are the
  EX-GC149 samples; P s4-5 are new with the same seed rule). Channels cos1, sin1, cos2, sin2; D as in EX-GC148.
- Ten masses per sample, sharing each geometry build: 0.3 x {1/4, 1/2, 3/4, 1, 3/2, 2, 3, 4, 6, 8}.
- Ladder rung at scale s in {1/4, 1/2, 1, 2}: masses s x (0.3, 0.6, 0.9, 1.2), weights (1, -2, 9/7, -2/7). STr 1 =
  STr m^2 = 0 at every s. Einstein reference D_EH(s) = -1.198 s^2 (long-wave value; at s = 1/4 the waves are
  10-20x shorter than the lightest Compton length, so it is a scale, not a forecast).
- Gap g(s) = mean D_P(s) - mean D_H085(s); ratio r = g(1/4) / g(1). Einstein-like scaling gives r = 1/16.
- Driver `src/exgc152_run.py` (EX-GC148 job with the mass list patched; the record's Pi and D are the s = 1 rung).
  In-run stop 40 PC core-h (env GC152_STOP_H; summed ledger CPU), 4 workers.

## Rules (frozen)
- **M1 (gap fades faster than the Einstein term):** the 99.865% bootstrap bound of r is below 1/16.
- **M2 (gap grows relative to the Einstein term):** the 0.135% bound of r is above 1/16.
- **M3 (Einstein sign on random points with the lightest fields):** D_P(1/4) <= -3 SE.
- Bootstrap: resample samples within each point type, 20000 draws, seed 152.
- **Decision:** M1 -> the gap is a cell-scale artefact that fades with lighter regulators; plan the light-regulator
  regime at larger boxes. M2 -> lighter regulators make the substrate dependence worse relative to EH; the regulator
  scale does not fix it. Neither -> the substrate dependence scales like the Einstein term; induced G depends on
  point statistics at all tested regulator scales.
- **Check C0:** the s = 1 rung reproduces the EX-GC149 D for every shared sample to 1e-6 (same PC).
- Readings: D/D_EH(s) per point type and rung; per-mass values.

## Development (disclosed before the run)
- Box 4, 6 + 6 samples (cloud): D_P = +0.019/+0.058/+0.240/+0.906 at s = 1/4, 1/2, 1, 2; D_H085 = -0.003/+0.015/
  +0.154/+0.745. Gap 0.021/0.043/0.086/0.162, so r ~ 0.25 at box 4 (gap ~ s, D ~ s^2): box 4 would read M2. Box 4
  is far from the continuum (lattice 0.11 above it in EX-GC147), so box 8 may differ.
- The mass list does not change any shared per-mass value (box 4, bit-identical).
- Box-8 cloud benchmark (H085 s0): 0.47 cloud core-h, peak 2.6 GB. Ladder D = -0.38/-0.62/-0.27/+2.09 at s = 1/4,
  1/2, 1, 2 (one sample). **Platform difference:** every channel Pi comes out 0.12-0.26 higher in the cloud than on the
  PC in EX-GC149 (cos1 7.548 vs 7.412), and D -0.269 (cloud) vs -0.154 (PC). Same code, seeds and probes; the mass
  list is not the cause (box 4, bit-identical). So the build depends on the platform (cloud numpy/scipy/Qhull are
  newer) at about 0.1 in D, roughly 3 SE of the H085 mean. This run stays on one platform (the PC) and check C0
  compares PC with PC; the cause is an open item, recorded here before the run.

## Budget and files
About 1.0-1.2 PC core-h per sample (geometry as EX-GC149, solves ~7x for ten masses) -> ~13-15 PC core-h for 12
samples; in-run stop 40. Command: `$env:MODELG_WORKERS=4; python src/exgc152_run.py run`. Then
`python src/exgc152_score.py`, `python src/exgc152_recompute.py`. Records `results/EX-GC152/`.
