# EX-GC142 plan: how much does the photon's own vacuum stiffen the lapse? (EXPLORATORY, cloud)

CVM, our construction. PI 2026-12-12: "Yes, let's do the photon study." **Not run.** Needs a go-ahead and a cap:
requested **0.5 core-h in the cloud** (in-run stop 0.45; estimate under 0.1). Engine `src/exgc142.py`, driver
`src/exgc142_run.py`, separate recompute `src/exgc142_recompute.py` and scorer `src/exgc142_score.py` are frozen with
this commit.

## Why
The paper's Newton constant comes from the lapse stiffness K of the matter fields' ground-state fluctuations,
G = 1/(4 pi K). So far K was computed for the counted scalar (EX-GC85, K_s ~ 0.029) and the counted Dirac-Kahler
fermion (EX-GC90, K_DK = 4.859 rule G, 2.471 rule A). The photon is in the model only as something gravity acts on
(EX-GC98/99/101: counted Maxwell, E^2 N^(d-1), B^2 N^(5-d), light bends by 2). Its own zero-point contribution to K
was never computed. In the continuum (heat kernel) a gauge vector's induced Einstein term has the opposite sign to
minimal scalars and spinors (its Ricci coupling and the two ghosts outweigh the four components), so it is the one
standard field expected to weaken the induced stiffness. This study measures it on the counted lattice.

## Construction (src/exgc142.py)
- Compact-free lattice Maxwell field: A on links of an L^3 periodic cubic lattice, H = 1/2 sum_links a E^2 + 1/2
  sum_plaquettes b (curl A)^2. Counted weights in d = 3 (U-geometric, GC101): a = (link rate)^2, b = (plaquette
  rate)^2, i.e. E^2 N^2 and B^2 N^2.
- Lapse varies along x only (planar, as GC85/90): N_x = 1 + e cos(2 pi j x / L). Cells inside plane x have rate N_x;
  cells spanning planes x, x+1 (x-links, xy and zx plaquettes) have rate sqrt(N_x N_x+1) (rule G, primary, as GC90)
  or (N_x + N_x+1)/2 (rule A).
- Zero-point energy E0 = 1/2 sum omega over physical modes; omega^2 = eig(a^1/2 C^T b C a^1/2), block-diagonal in
  transverse momentum (3L x 3L blocks). Pure-gauge (gradient) and harmonic modes are exactly zero for every N (Gauss
  law); their count is fixed from the flat block and they are set to zero (gate G2 checks the count and the gap).
- Local normal ordering (LNO, GC86/90): uniform N scales every omega by N^2, so the uniform zero-point energy per
  site is N^2 eps1; subtract sum_sites N_x^2 eps1. Pi(k) = second derivative per site, Richardson over e = .01, .02;
  Pi_ren = Pi_raw - 2 eps1. K = linear coefficient of a quadratic fit of Pi_ren in khat^2 over j = 1-3 (GC85/90
  fit); j = 4 is a held-out reading.

## Development (before this plan; cloud, seconds; not records)
| L | K rule G | K rule A | K/eps1 + 1/2 (G) | Pi0 of fit |
|---|---|---|---|---|
| 16 | -1.19746 | -0.60057 | -1.54e-3 | 4.2e-4 |
| 24 | -1.19548 | -0.59858 | -7.03e-4 | 8.6e-5 |
| 32 | -1.19475 | -0.59785 | -3.99e-4 | 2.8e-5 |
eps1 = 2.3876 per site (the flat photon zero-point energy per site). Findings that set the forecasts:
1. The photon stiffness is **negative** under both rules: it weakens the attraction, about -25% of K_DK.
2. It is fixed by the photon's own zero-point energy density: K_G -> -eps1/2 and K_A -> -eps1/4, with a deviation
   delta = K/eps1 + 1/2 that falls as 1/L^2 (delta L^2 = -0.394, -0.405, -0.408 at L = 16, 24, 32).
3. K_A - K_G = eps1/4 to 1e-10 at every L. First-order account: an x-spanning cell's squared arithmetic rate
   exceeds the geometric one by (N_x+1 - N_x)^2/4, the spanning cells carry half of dE0/d(ln weight) (E0 is
   homogeneous of degree 1 in the squared rates, with links and plaquettes each carrying half and x-spanning cells
   one third of links and two thirds of plaquettes), giving Delta Pi = eps1 khat^2/4 exactly at first order.
4. Separate full-3D real-space path at L = 8 (no Fourier blocks) agrees with the block path to 5e-11.
So the sign, the size and the rule difference are known from development. The run is a **held-out confirmation**
at larger boxes (L = 48, 64), with the 1/L^2 approach and the exact rule difference as the sharp forecasts.

delta is defined as K/eps1 + 1/2 (G) or K/eps1 + 1/4 (A); development gives delta < 0, so F2 is scored on |delta|.

## Points
Gate job at L = 16; block-route rows at L = 8 (both rules, for the separate path); production L = 48 and 64, rules G
and A, j = 1-4. No random numbers.

## Gates (must pass for the forecasts to count)
- G1 free dispersion: flat nonzero omega^2 = khat^2 twice (two polarisations), error < 1e-12 (L = 16).
- G2 gauge modes stay zero in perturbed blocks (|eig| < 1e-10) with a gap > 1e-3 above them (both rules, j = 1, 3).
- G3 uniform N^2 scaling, E0(1.1) = 1.21 E0(1), relative error < 1e-12 (so LNO removes the uniform term exactly).
- G4 Richardson stability: |v(.01) - v(.02)| / |v(.01) - 2 eps1| < 1e-3 for every production row.
- R1 separate full-3D real-space path at L = 8, j = 1, 2, both rules: |Pi_full - Pi_block| < 1e-8.
- R2 eps1 of every record equals the analytic flat spectrum (1/L^3) sum_p |khat(p)| to 1e-12.
- R3 K refitted by an explicit Vandermonde solve agrees with the driver's fit to 1e-9.

## Forecasts (frozen)
- F1 K_gamma < 0 for both rules at L = 48 and 64.
- F2 the deviation from the zero-point rule falls as 1/L^2: |delta| L^2 in [0.36, 0.46] and |delta| < 3e-4, for
  both rules at L = 48 and 64 (development extrapolation: |delta| = 1.8e-4 at 48, 1.0e-4 at 64).
- F3 K_A - K_G = eps1/4 to 1e-6 eps1 at L = 48 and 64.
- F4 LNO leaves no lapse mass term: |Pi0 of the fit| < 3e-5 at L = 48 and 64.
- F5 the fermion still wins: K_DK + K_gamma > 0 for both rules (K_DK from EX-GC90 at m = 0.2: 4.8585 G, 2.4709 A).
  Reading, not scored: K_gamma/K_DK (development -0.246 G, -0.242 A), so one photon raises G by about a third
  relative to one DK field alone.

## What it can support
- That the counted photon's ground-state fluctuations reduce the lapse stiffness, by an amount set by the photon's own
  zero-point energy density (-eps1/2 under the geometric rule), converged in box size; and that one DK field still
  outweighs one photon. It does not fix the field content: the net G depends on how many fermion and gauge fields
  are counted.
- The Kabat contact term (a gauge field's extra contribution at the horizon / surface) has no analogue in this
  static planar set-up and is not tested here.

## Cost
L = 32 for one rule and j = 1-4 takes ~3 s; L = 64 is ~30x more (twice the block size, four times the blocks):
~1.5 min per rule. Total with gates and the L = 8 dense rows: under 0.1 core-h. Cap requested 0.5, in-run stop 0.45.
Run: `MODELG_WORKERS=4 python src/exgc142_run.py run 0.45`, then `python src/exgc142_recompute.py`, then
`python src/exgc142_score.py`.
