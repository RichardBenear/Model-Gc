# EX-GC127 Stage 2 plan — does the counted vacuum stay coordinate-free at large amplitude?

2026-12-08 | EXPLORATORY | Claude | Richard: "go ahead with the next stage" (21:46 UTC), after Stage 1 (all pass). Default cap 2 core-h, in-run stop 1.9, cloud, 4 workers. Estimate about 0.8–1.0 core-h. Committed before production; the engine gates (V1, V2) ran in development, before this plan (0.002 core-h, `results/EX-GC127/stage2/gates.json`). CVM, our construction.

## Question

Stage 1 showed, at linear order, that with everything free but number = volume (and LNO by cell shape) the vacuum selects GR's static clock-to-space relation and one G. For the answer to hold at **nonlinear** strength, the vacuum must stay coordinate-free there too. Then locality plus Lovelock's theorem fixes the long-wavelength theory as Einstein–Hilbert (with Λ removed by number = volume). The precise test: a large volume-preserving pure-gauge deformation, which is flat space in other coordinates, must cost essentially nothing, compared with a physical wave of the same amplitude.

## Why not the strong-field star directly

A strong-field body needs the vacuum on an inhomogeneous 3D metric with q ≪ μ, which means boxes of Lz ≳ 128 per direction in real space. That is beyond the current engines. Pure-gauge flatness is a clean nonlinear test at any wavelength, because any covariant action, including higher-curvature terms, gives zero on flat space.

## Design choice (deviation from the Stage 1 outline, stated plainly)

The spinor term V_R (GC116–126) has only a linearised definition (linearised spin connection), so its nonlinear form would be a new invention that no existing record can check. Stage 2 therefore uses the **Hodge-coupled Dirac–Kähler vacuum**, whose nonlinear form is fixed: S = M^½ d M^−½, with the exact Whitney Hodge mass matrix of each cube. The flavours are GC113's spectrum C at μ = 0.1:
- fermions 0.1, 0.2, 0.3 (+1);
- bosons √(7/3)μ (−2) and √(28/3)μ (−1);
- STr 1 = M² = M⁴ = 0.

Its linear covariance is known (GC113: axial gauge-mode stiffness ≤ 1.3% of the tensor stiffness). The ghost issue of Hodge coupling (GC114) concerns the Lorentzian spectral weight, not static coordinate freedom.

## Engine (new, `src/exgc127s2.py`)

- **Geometry.** Planar metric, constant within each cube, varying along z (dimension 0). The transverse dimensions 1, 2 (space) and 3 (Euclidean time) are Bloch momenta on a uniform 12³ grid; z is real space, periodic.
- **Assembly.** M is assembled cube by cube with exact Hodge factors (`exgc104.gexact`) and the same 1D Whitney weights as `exgc106.Bgen`.
- **Action.** W = −Σ log|det(S − S† + m)| per flavour.
- **Gates (development, passed before this plan):**
  - **V1:** a constant metric gives the Bloch formula's W to 6.5e-16 relative (two generic det-1 metrics).
  - **V2:** for a small-amplitude TT cosine, the second difference of W reproduces the perturbative engine `exgc108.respEw` (rule W, uniform grid) to 7e-8 relative (L 8, m 0.5).

## Deformations (amplitude A, profile f_c = A sin(2π(c + ½)/Lz), zero mean)

- **Pure gauge (shear):** y → y + s(z), s′ = f. The metric is (1 + f², f; f, 1) in (z, y), det 1, flat for every f. In the Euclidean hypercubic lattice this is the same as the time shift t → t + τ(z), the Painlevé–Gullstrand "flow" form.
- **Physical control (TT wave):** exp(f σ_xy), det 1. It has the same linear normalisation (|σ|² = 2) as the gauge mode.
- **Amplitudes:** A = 0.05, 0.1, 0.2, 0.3, 0.5.
- **Boxes:** Lz = 16 and 24 (q = 0.39 and 0.26).

## Readouts

Per site, weighted over flavours:
- ΔW_LNO = [W − Σ_c W_uniform(g_c)/Lz]/N, where each cube's uniform vacuum is computed on the same box. This is LNO by cell shape, as in Stage 1.
- ΔW_raw = [W − W_flat]/N.
- R(A) = ΔW_LNO(gauge)/ΔW_LNO(TT).

## Frozen forecasts

| | Forecast | Pass if |
|---|---|---|
| N1 | Linear limit: the gauge mode is nearly free | \|R(0.05)\| ≤ 0.03 at both Lz |
| N2 | Nonlinear covariance: the breaking does not grow with amplitude | \|R(A) − R(0.05)\| ≤ 0.02 for A = 0.1–0.5, both Lz |
| N3 | The physical wave costs positive action | ΔW_LNO(TT) > 0 at every A and Lz |

**Reported, not scored:**
- raw costs;
- ΔW_LNO(TT)/A² against A. This is not a GR test here, because q ≈ 3–4μ is outside the Einstein–Hilbert regime and higher-curvature terms are expected.

**Frozen reading.** If N1–N3 pass, the counted vacuum's coordinate freedom holds at large amplitude as well as at linear order. Together with Stage 1, its long-wavelength static gravity is then GR at nonlinear strength (Lovelock), for the Hodge-coupled vacuum; the spinor coupling stays to be done. If N2 fails, the lattice breaks coordinate freedom more strongly in strong fields, and strong-field gravity in the CVM would not be GR.

## Records and protocol

- Records: `results/EX-GC127/stage2/records/*.json`, each with per-flavour W and its platform.
- Scorer: `src/exgc127s2_score.py`.
- Recompute: `src/exgc127s2_recompute.py`. It regroups the cube shapes, applies the weights after LNO, and makes an R(A) = R0 + R2 A² fit as a cross-check.
- Closure by the PI only.
