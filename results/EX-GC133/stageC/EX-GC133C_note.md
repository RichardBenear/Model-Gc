# EX-GC133 Stage C: origin of the shared uniform-strain term — EXPLORATORY

Status: run 2026-12-09 (cloud, 0.17 of 0.2 core-h), **PI CLOSED 2026-12-10 13:59 UTC** (Richard: "close 129 and 133"); registered verdicts unchanged. Plan `spec/EX-GC133C_plan.md` (forecasts frozen
in 4b70ec0 before any computation). CVM, our construction. Claude: design, code, run, analysis.

## Conclusion
My Stage B post hoc reading ("a global O(1) term, not a graviton mass") was **wrong** and is withdrawn.
Exact momentum sums on the regular lattice, out to box size 96, show two parts:
1. **A finite-box tail** that decays exponentially, at rate κ = 0.51 (diag) and 0.55 (off), i.e. the lightest mass
   (0.5). That tail dominated Stage B's L 8–12 boxes: 0.0087 of the 0.0099 at L 8.
2. **An extensive density that stays**: a = 0.00122 (diag) and 0.00097 (off) per unit volume per strain². This is a
   genuine lattice graviton-mass-type term on the labelled lattice. It is anisotropic (ratio 1.26), and it is what is
   left after the PV sum cancels the per-flavour 5.4–7.9 to ~1.6 × 10⁻⁴.

C1, C2, C4 pass; C3 (|a| ≤ 5e-4) FAILS: the extensive term is 2–2.4× larger than I forecast.

## Scores
| | forecast | result | score |
|---|---|---|---|
| C1 | Bloch = sparse engine at L 6, 8 ≤ 1e-9 | 6.7e-16 | pass |
| C2 | \|K−a\| falls ≥ 10× from L 16→24 and 24→32 | factors 60/57 (diag), 78/74 (off) | pass |
| C3 | \|a\| ≤ 5e-4 | 1.22e-3, 0.97e-3 | **FAIL** |
| C4 | \|K(96)−K(64)\| ≤ 1e-6 | 1.4e-14, 3.2e-11 | pass |

K(L) per volume (diag / off): L 6 0.0189 / −0.0028; L 8 0.0099 / −0.0010; L 12 0.0026 / 0.0007; L 16 0.0014 / 0.00093;
L 24 0.001224 / 0.000968; L 32+ 0.001221 / 0.000968.

## What it means
- On the regular lattice the 3D Hodge vacuum does carry a small extensive uniform (graviton-mass-type) term after PV,
  as the 4D designs did. So Stage B's question (does randomness remove it?) is meaningful after all.
- Stage B's boxes (L 8, 10) were too small to answer it: the finite-box tail (0.009 at L 8) was 7× the extensive part.
  The Poisson means (0.0074, 0.0037 diag) are still consistent with almost any Poisson extensive density from 0 to the
  lattice value.
- The lattice finite-box tail is ~500× the continuum torus (Casimir) term at L 8, with the same decay rate. I have not
  explained the amplitude; it does not affect the extensive density.
- Settling the Poisson question needs boxes with tail ≪ a: L ≳ 16 with mass 0.5, or a heavier lightest flavour
  (e.g. 1.0 gives a tail ~e^{-L}). Cost estimate in sparse form: about 2–4 core-h for ~16 samples at L 14–16 with
  strains ±0.1 only.

Files: `src/exgc133c.py` (Bloch engine + scorer), `EX-GC133C_results.json` (all W records).
