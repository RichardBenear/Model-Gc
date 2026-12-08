# EX-GC127 Stage 2c note — the counted vacuum stays coordinate-free at large amplitude

2026-12-08 | EXPLORATORY | Claude | [Plan](../../../spec/EX-GC127_stage2c_plan.md) (committed before production) | PI chose "Run Stage 2c, cap 1.5" (22:42 UTC). Used **0.955 core-h** of 1.5. Cloud, Linux, Python 3.13.18, numpy 2.5.3 (in each record). PI CLOSED 2026-12-08 23:19 UTC ("I sign off on gc127"). CVM, our construction.

## Result first

**The gate and all three forecasts pass.** The test used the exact (nonlinear) Hodge-coupled counted vacuum (spectrum C, μ = 0.2), a planar wave of wavelength 64 cells (q = 0.49μ) and LNO by cell shape.

- **A large pure coordinate change costs essentially nothing.** The gauge deformation is a shear by up to A = 0.5, which is flat space in other coordinates. Its cost relative to a physical tensor wave of the same amplitude is R = +0.0003, −0.0001 and −0.0016 at A = 0.05, 0.2 and 0.5.
- **The breaking does not grow with amplitude.** It stays below 0.2% at A = 0.5.
- **The physical wave's cost has GR's form at nonlinear strength.** The cost per A² is 2.304, 2.300 and 2.276 (×1e-7) at A = 0.05, 0.2 and 0.5, so it changes by only 1.2% at A = 0.5. For waves exp(fσ) that depend on one coordinate, Einstein–Hilbert gives a cost exactly ∝ ∫f′², with no A⁴ term. This last point is reported, not scored.

## Scores (registered, not re-scored)

| | Forecast | Result | Verdict |
|---|---|---|---|
| G0c | TT stiffness from the planar engine within 5% of the linear engine (9.52e-5) | 9.568e-5 (+0.47%) | pass |
| N1 | \|R(0.05)\| ≤ 0.03 | 0.00030 | pass |
| N2 | \|R(A) − R(0.05)\| ≤ 0.02 | −0.0004 (A 0.2), −0.0019 (A 0.5) | pass |
| N3 | TT cost > 0 | all A | pass |

The **separate recompute** reproduces R(0.2) and R(0.5) to 3e-7 relative. R(0.05) agrees to 2.6%, and that difference is in the summation order of a gauge cost of 1.7e-13 per site, near round-off.

## Raw (nothing removed), reported

Without LNO both deformations cost negative action of similar size (gauge −4.2e-7, TT −3.3e-7 at A 0.5). That is the tachyonic uniform lattice term (Stage 1's desk check). It is removed cell by cell by LNO, and what remains is covariant.

## What this means for the mechanism goal

With Stage 1, the counted vacuum now does three things with nothing imposed but number = volume and LNO by cell shape:
1. It selects GR's static clock-to-space relation and one G (Stage 1, linear).
2. It keeps coordinate freedom at large amplitude (here).
3. It gives tensor waves GR's nonlinear cost form (here, unscored).

By Lovelock's theorem, a local, coordinate-free metric theory with two-derivative leading terms is Einstein–Hilbert (Λ is removed by number = volume). So at long wavelengths this vacuum's gravity is GR, including at strong amplitude.

## Caveats

- **Hodge-coupled vacuum.** The spinor coupling (ghost-free, GC116–126) has no nonlinear definition yet, and Stage 1 used the spinor design.
- **One wavelength, one profile, planar symmetry.** No strong-field body was tested directly.
- **LNO is still a rule we choose.** Under number = volume it removes only the lattice term.
- **The Stage 2 and 2b failures were grid artefacts** (Stage 2b note), and they stay on record.
