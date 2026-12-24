# EX-GC184: volume versus shear in the uniform term, and entanglement per area without a rim fit (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 22:43 UTC ("Go ahead and close 184 and 185").**

Date 2026-12-24. Go-ahead: "go ahead" (Richard, 20:11 UTC), after Claude proposed the two checks in reply to the
Codex review of EX-GC183 (`review/EX-GC183_codex_review.md`, section 5). The LOG row with frozen forecasts and the
engine were committed before the run (67adf705). CVM project, our construction.
- Code: `src/exgc184.py` (engine), `src/exgc184_score.py`, `src/exgc184_recompute.py`.
- Records: `EX-GC184_<part>.json` (8 parts), `EX-GC184_score.json`, `EX-GC184_recompute.json`.
- Cost: 0.43 core-h for the run (cloud, Linux, 4 cores, numpy/scipy as installed) plus 0.21 for the recompute (0.64 total, under the 2 core-h default).

## Conclusion first

- **Codex was right that the old uniform term mixed two things, and the split comes out cleanly.** The earlier
  uniform strain g = I + εh also shrank the volume (det g = 1 − ε²). Repeating it along g = exp(εh), which keeps the
  volume exactly, separates the two.
  - **Fixed mesh (FEM): about half is volume and half is a genuine graviton mass.** The pure shear part is
    0.275 ± 0.002 per volume at m 0.5 and 0.267 at m 1.0 (cubic grid 0.18). The volume part is what a vacuum with
    a cutoff set by the point spacing should give, about −E0/3 per unit of ln V.
  - **Mesh-free kernel: the small old term was mostly volume (80–88 %).** The pure shear part is consistent with
    zero: (5 ± 5)·10⁻⁵ per volume at m 0.5 and (4 ± 5)·10⁻⁵ at m 1.0, as forecast (a volume-preserving strain maps a
    Poisson set to a Poisson set). **But the bound is weak.** Compared with the curvature signal 2Bk² at our longest
    wave it is 23 ± 24 (m 0.5) and 90 ± 96 (m 1.0). So "no graviton mass" is not yet shown at the scale that matters.
- **Rim-free entropy confirms GC181 at m 0.5 and corrects the m 1.0 ball fit.** Flat periodic slabs, cut in the same
  boxes where G was measured, give η = 0.0349 at m 0.5. That is 6 % above the half-ball fit, and isotropic to 0.5 %
  across 100, 110 and 111. At m 1.0 the slab gives η 17 % above the ball fit, as Codex suspected.
- **The FEM factor is therefore not quite mass-independent.** With slab entropies, η·4G = **2.06 ± 0.02** at m 0.5 and
  **2.26 ± 0.03** at m 1.0. The ratio 1.10 ± 0.03 just passes the frozen 10 % test. But it is about 4 standard errors
  from 1, so a mass dependence of about 10 % is probably real. Last time's "1.93 vs 1.94" was luck in the rim fit.
- **The other two substrates are unchanged.** Mesh-free: 4.89 and 7.49 (rim fit gave 4.56 and 7.24). Cubic grid: 0.36
  to 0.47 and anisotropic (26 %).
- **Reading.** No substrate tried gives Jacobson's ratio of 1, and on none is the ratio exactly mass-independent.
  Codex's view, that the ratio should be a test of a rule derived some other way and not a tuning target, is
  reinforced. The fixed mesh carries a genuine graviton mass of order 0.27 per volume. The mesh-free substrate is
  consistent with none, but more samples (or larger boxes) are needed to bound it below the curvature signal.

## Frozen forecasts (scored as registered, `EX-GC184_score.json`)

| forecast | result | verdict |
|---|---|---|
| V1 FEM U_exp/V > 0.1 at both masses | 0.275 ± 0.002 (m 0.5), 0.267 ± 0.003 (m 1.0) | PASS |
| V2 kernel mean U_exp/V within 3 SE of 0 | (5.3 ± 5.5)·10⁻⁵ (m 0.5), (4.4 ± 4.7)·10⁻⁵ (m 1.0) | PASS |
| E1 FEM m 0.5 η_flat within 10 % of 0.0330, direction spread < 3 % | 0.03493 ± 0.0003 (+5.8 %), spread 0.5 % | PASS |
| E2 (main) FEM \|R(m 1)/R(m 0.5) − 1\| < 10 % | 1.099 (entropy SE 0.018; with B errors about 0.026) | PASS (narrowly; see below) |
| E3 grid η_flat spread > 10 % | 26 % (100: 0.0196, 110: 0.0231, 111: 0.0255) | PASS |
| E4 kernel R within 15 % of 4.56 / 7.24, ratio > 1.3 | 4.89 (+7 %), 7.49 (+4 %), ratio 1.53 | PASS |

All six pass. E2 passes by its threshold, but the measured ratio sits 4 SE above 1. I read it as a real mass
dependence of about 10 %, not as mass independence.

## Readings (V3, not scored)

| substrate | old uniform term U_lin/V | pure shear U_exp/V | volume share | U_exp/(2Bk²), k = 2π/16 |
|---|---|---|---|---|
| FEM m 0.5 (6 boxes) | 0.563 | 0.275 | 51 % | 2600 |
| FEM m 1.0 (3) | 0.545 | 0.267 | 51 % | 3600 |
| cubic grid m 0.5 | 0.370 | 0.176 | 52 % | (grid B differs by polarisation) |
| kernel m 0.5 (3) | 4.5e-4 | 5e-5 ± 5e-5 | 88 % | 23 ± 24 (old: 197) |
| kernel m 1.0 (3) | 2.3e-4 | 4e-5 ± 5e-5 | 80 % | 90 ± 96 (old: 460) |

- **What the volume part is.** For a fixed number of points, D = dE0/d ln V. On the FEM mesh, D/V = −0.58 (random)
  and −0.39 (grid), close to −E0/(3V) = −0.60 and −0.41: the vacuum energy of a cutoff set by the point spacing scales
  like V^(−1/3). On the kernel, D/V is a few 10⁻⁴ (−3.5·10⁻⁴ in box s0, recompute), almost zero: there the cutoff is mostly the fixed proper width σ.
  Whether a uniform volume change at fixed point number is physical is the number = volume question (GC121, GC179).
  If points are created with volume, this part is a cosmological-constant-like term, not a graviton mass.
- **Curvature results are unaffected.** The volume change of the linear ripple is local (∝ f²) and cancels in the
  phase pair cos + sin − uniform, so B and the EX-GC182/183 ratios stand.
- **Entropy.** Slab and ball agree at m 0.5 (6 %). At m 1.0 they differ by 17 %, so the m 1.0 ball fit was biased low.
  The kernel slabs agree with its ball fit to 4–7 %. Direction spread: FEM 0.5 % (m 0.5) and 1.3 % (m 1.0), kernel
  0.3–0.6 %, grid 26 %.

## Separate recompute (`EX-GC184_recompute.json`)

Box by box, the identity U_exp = U_lin + D/2 is checked with U_lin from the EX-GC182/183 records (older engines,
linear path) and D from Hellmann–Feynman on eigenvectors with an analytic derivative of W (a different code path
from the engine's finite differences of eigenvalues). Shared: the box generator. Agreement is listed per case in
the JSON: within 1.7·10⁻⁴ of U_exp on the grid and FEM boxes and within 4·10⁻⁴ on the kernel boxes (the size of the
ε² remainder), in 5 boxes (grid, FEM m 0.5 s0, FEM m 1.0 s0, kernel s0 at both masses). D/V from the recompute: −0.389
(grid), −0.582 and −0.563 (FEM), −3.5·10⁻⁴ and −1.8·10⁻⁵ (kernel). The slab entropy for two boxes and one cut is
recomputed from Cholesky-symplectic eigenvalues of the covariance matrices and agrees to 1·10⁻¹³.

## Limits

- Three boxes each for the kernel and FEM m 1.0, all L 16. The kernel shear bound needs roughly 30× more samples or
  larger boxes to reach the curvature signal.
- B comes from the EX-GC182/183 records (same boxes). The E2 uncertainty with B errors is estimated, not scored.
- A uniform strain at fixed point number is our probe. A substrate that creates points with volume would treat the
  volume part differently.

## Next (not started)

- The question Codex put first is still open: what microscopic principle should fix the coupling, so that η·4G can be
  tested rather than tuned. A cheap related check: does the FEM ratio drift with mass because the stiffness picks up
  m-dependent finite parts (fit B vs m² at three masses)? That would separate the cutoff part from the IR part.

## Addendum 1 (2026-12-24, after the Codex review relayed by Richard)

- **Correction to the limits.** "Roughly 30× more samples" was wrong: I used the ratio of the standard error to the
  curvature signal (about 24 at m 0.5) instead of its square. The sample count needed to bring the standard error
  below 2Bk² at L 16 is about 24² ≈ 600 times the present 3 boxes at m 0.5, and about 96² ≈ 9,000 times at m 1.0, as
  Codex found. Larger boxes don't help either: the signal at the longest wave falls as 1/L². No such run is proposed.
- The mean pure-shear response of the mesh-free substrate is zero exactly, by symmetry. The couplings depend only on
  metric distances, and a volume-preserving uniform strain maps a Poisson set to a Poisson set of the same density.
  What remains in a single box is sample noise, not an extensive (graviton-mass) term.
- Codex's per-geometry check of the FEM mass dependence (the same three boxes at both masses: +10.6 %, +9.0 %, +10.2 %)
  supports reading E2 as a real mass dependence of about 10 %.

