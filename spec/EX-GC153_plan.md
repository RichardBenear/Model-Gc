# EX-GC153 plan: paired +m / -m regulators (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-17 13:21 UTC: "yes" (to planning the +m/-m pairing proposed after EX-GC152).
Frozen with this commit. Claude: all roles. Closure: PI only.

## Question
EX-GC152 (post hoc) traced the whole random-vs-spread gap to a lattice term odd in the regulator mass: the Wilson
term breaks the m -> -m symmetry that the continuum Dirac determinant has, and the odd term depends on the cell
shapes. The usual weights (1, -2, 9/7, -2/7) cancel STr 1 and STr m^2 but leave STr m. Averaging every flavour over +m
and -m cancels all odd powers exactly and keeps the usual spectrum, whose continuum Einstein forecast is
D_EH = -1.198 at box 8. With the odd term gone: (1) do random and spread points agree? (2) Is the sign Einstein's?
(3) Is the size near Einstein's?

## Design
- Same 12 box-8 samples as EX-GC152 (EX-GC149 points and probes: Poisson 'P' s0-5, hard-core 'H085' s0-5).
- New masses: -0.075, -0.15, -0.225, -0.3, -0.45, -0.6, -0.9, -1.2, plus +0.3 as a reproduction check. The +m values
  come from the EX-GC152 records (same PC, points and probes).
- Even part at rung s: D_even(s) = [D(+s m) + D(-s m)] / 2 with the usual weights; s = 1/4, 1/2, 1.
  D_EH(s) = -1.198 s^2.
- Negative masses checked at box 4: K = D + W - |m| stays well conditioned (smallest singular value 0.92 at
  m = -1.2 on Poisson points, condition ~6; no near-zero modes).
- Driver `src/exgc153_run.py` (EX-GC148 job with the mass list patched); in-run stop 40 PC core-h; 4 workers.

## Rules (frozen; s = 1)
- **C0:** the +0.3 values reproduce EX-GC152 to 1e-9 (every sample and channel), so the two runs combine.
- **E1 (pairing removes the substrate dependence):** |gap_even| < 3 combined SE and < 0.2 x the EX-GC152 gap (1.106).
- **E2 (Einstein sign on both):** D_even <= -3 SE for P and for H085.
- **E3 (Einstein size):** pooled D_even / D_EH within [0.5, 2].
- **Decision:** E1 + E2 + E3 -> Einstein sign and size on random points once the lattice odd term is removed; propose
  box 12 (Poisson, paired). E1 + E2 only -> sign right, size off; report. E1 fail -> the odd-term account is
  incomplete. E1 pass, E2 fail -> substrate dependence removed but no Einstein sign; report.
- Readings: D_even(s)/D_EH(s) at s = 1/4, 1/2; the odd parts (D(+) - D(-))/2.

## Development (disclosed before the run)
- Box 4, 6 + 6 samples (cloud), s = 1: D(+m) = +0.241/+0.154 (P/H085), D(-m) = -1.000/-0.863, even part
  **-0.380 +- 0.009 / -0.354 +- 0.006**, gap -0.026 +- 0.011 (EX-GC152 box-4 gap 0.086). Box-4 D_EH = -0.30
  (V/16 x 4 of box 8), so even/EH ~ 1.2-1.3 there. Scorer and recompute tested end to end at box 4 (C0 exact).

## Budget and files
Nine masses per sample, like EX-GC152 (0.62-0.83 PC core-h per sample) -> ~9 PC core-h for 12 samples; stop 40.
Command: `$env:MODELG_WORKERS=4; python src/exgc153_run.py run`. Then `python src/exgc153_score.py`,
`python src/exgc153_recompute.py`. Needs the EX-GC152 records (merged). Records `results/EX-GC153/`.

## Amendment 1 (2026-12-17, before any data; solver only)
The first PC launch failed on every sample before producing data: SciPy BiCGStab breaks down at box 8 for
m = -0.9 and -1.2 (info -10, or no convergence in 5000 iterations), although K stays well conditioned (smallest
singular value about 0.9-1.1 by inverse iteration with a direct factorisation). Negative masses now use conjugate
gradients on the normal equations (K^H K x = K^H b), which converges in 50-70 iterations at box 8 with true residual
~1e-11 (BiCGStab tolerance was 1e-8). Positive masses keep BiCGStab, so the +0.3 check is unchanged. Box 4: the new
solver reproduces the BiCGStab values for -0.3, -0.6, -0.9, -1.2 to 5e-8 (of values ~50-150). Rules unchanged. The
failed launch's CPU (~3 PC core-h) stays in the ledger and counts toward the stop.
