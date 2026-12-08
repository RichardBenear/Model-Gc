# EX-GC127 Stage 2 note — nonlinear covariance test FAILED as registered (bad control); post hoc, the pure-gauge cost does not grow with amplitude

2026-12-08 | EXPLORATORY | Claude | [Plan](../../../spec/EX-GC127_stage2_plan.md) (committed before production) | PI: "go ahead with the next stage" (21:46 UTC), default cap 2 core-h. Used **0.76 core-h** (124 jobs; gates 0.002). Cloud, Linux, Python 3.13.18, numpy 2.5.3 (in each record). PI CLOSED 2026-12-08 23:19 UTC ("I sign off on gc127"). CVM, our construction.

## Result first

- **All three registered forecasts fail (N1, N2, N3).**
- **The cause is a design error of mine, not a breakdown of covariance.** The control was a physical tensor wave, used as the yardstick for "what a real deformation costs". At these wavelengths the Hodge-coupled vacuum's tensor stiffness is near or past its zero, so the control is wrong:
  - **Lz = 16 (q = 0.39):** the tensor wave costs almost nothing (LNO 1.0e-10 per site at A = 0.05). The ratio R ≈ 1.6 is meaningless.
  - **Lz = 24 (q = 0.26):** the tensor cost is negative.

  Hodge-coupled fermions carry a Weyl² term of the wrong sign (GC114/115), so the Euclidean tensor kernel turns over at q of about 1μ. Here q ≈ 2.6–3.9μ. I noted in the plan that q was outside the Einstein–Hilbert regime, but did not check the sign of the control there.
- **The engine itself is validated.** It reproduces the exact uniform vacuum to 6.5e-16 (V1) and the linear engine to 7e-8 (V2).

## Scores (registered, not re-scored)

| | Forecast | Result | Verdict |
|---|---|---|---|
| N1 | \|R(0.05)\| ≤ 0.03, both Lz | 1.596 (Lz 16), −0.0056 (Lz 24) | **fail** (Lz 16) |
| N2 | \|R(A) − R(0.05)\| ≤ 0.02 | Lz 16: −0.026 … −0.62; Lz 24: ≤ 0.0053 | **fail** (Lz 16) |
| N3 | TT cost > 0 | Lz 24 negative at every A | **fail** |

The separate recompute (`src/exgc127s2_recompute.py`, with cube shapes regrouped and weights applied after LNO) reproduces every R to ≤ 1e-6.

## Post hoc reading (not scored)

Pure-gauge cost per unit A² (per site, PV-weighted):

| A | Lz 16 LNO | Lz 24 LNO | raw (both Lz) |
|---|---|---|---|
| 0.05 | 6.63e-8 | 3.05e-9 | −3.4e-8 / −2.9e-8 |
| 0.1 | 6.41e-8 | 2.77e-9 | same to 1% |
| 0.2 | 5.60e-8 | 1.99e-9 | same to 1% |
| 0.3 | 4.45e-8 | 1.14e-9 | same to 1% |
| 0.5 | 2.07e-8 | 0.16e-9 | same to 1.5% |

- **The breaking of coordinate freedom does not grow at large amplitude.** Per A², the pure-gauge cost falls as A grows: 3× at Lz 16 and 19× at Lz 24 by A = 0.5. So the nonlinear terms partly cancel the linear breaking rather than adding to it. That is the direction N2 was meant to test, but without a valid yardstick it is a reading, not a result.
- **The raw cost is the uniform lattice term.** It is the same per A² at both wavelengths and every amplitude (tilted cells cost energy, as in Stage 1's desk check). LNO removes it, which leaves a residue that falls steeply with wavelength, 22× from q = 0.39 to 0.26. That steep fall is typical of an (qa)ⁿ lattice effect.

## What it would take

- **A valid yardstick.** The obvious choice is the Einstein–Hilbert cost K₊q̂²A² from the same design's long-wavelength stiffness (GC113), with a convention check through the V2 path. A cleaner one would be wavelengths where the physical wave is in its normal-stiffness regime: Lz ≳ 64, about 1–2 core-h per box with this engine.
- **The physical (spinor) vacuum** needs a nonlinear definition of the spin-connection term first. Its tensor kernel stays positive (GC118, GC126).

## Caveats

- Hodge-coupled vacuum only (spinor term left out, disclosed in the plan).
- One profile shape, two boxes, a 12³ transverse grid.

## Addendum (2026-12-08, after Stage 2b): the diagnosis above is wrong

The failure was not the Hodge vacuum's tensor kernel turning over. A sub-threshold ghost makes the Euclidean kernel larger, not negative. The cause is the engine's **uniform 12-point transverse momentum grid**, which gets the sign of the balanced (PV-cancelled) stiffness wrong. With the linear engine at μ = 0.2 and q = 0.098, the stiffness per q̂² is −5.2e-4 on that grid, against +9.5e-5 on the mapped grid used in GC108–126; see the [Stage 2b note](../stage2b/EX-GC127_stage2b_note.md). The scores stand as registered. The post hoc amplitude reading above is also suspect, because it used the same grid.
