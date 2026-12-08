# EX-GC127 note — with nothing imposed but number = volume, the counted vacuum selects GR's clock-to-space relation (once the lattice term is removed)

2026-12-08 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC127_plan.md) (committed before the run) | PI go-ahead on decision card 21:06 UTC ("Run Stage 1, cap 2.5"). Used **1.62 core-h** (42 jobs + 0.034 dev) of 2.5. Cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1 (in each record). PI CLOSED 2026-12-08 23:19 UTC ("I sign off on gc127"). CVM, our construction.

## Result first

**All gates and all five predictions pass.** Every static scalar metric component per cell was left free: the clock h_tt, the normal link h_nn and the transverse links h_⊥. The only constraint was number = volume. The design was GC118 A at s = 1/2, L 28, q = 0.1μ.

- **With LNO by cell shape** (the uniform response subtracted):
  - **clocks slow near a mass** (P1);
  - **light bends by GR's amount**, γ = **1.0070** (P2, ±0.02);
  - **one G**: G_clock/G_tensor = **0.9956** (P3);
  - **the planar number = volume cell pattern holds**: normal link ∝ N, h_nn/h_tt = 1.014 (P4, ±0.03).

  So γ is now an output of the vacuum, not put in through the GC37B family.
- **With nothing removed (raw)**, the uniform term on the clock-vs-space direction is 273× the q² part. The response to a mass is 150× weaker than Newtonian and has the **opposite sign**: clocks would run fast (P5). A freed clock rate is not long-range on the labelled lattice.
- **Post hoc (not scored):** the raw solution has γ = 0.334 and h_nn/h_tt = −0.331. Those are the **isotropic number = volume cells** of Part 0 (γ = 1/3, links N^(−1/3)). The lattice's uniform term forces the cells to stay isotropic, and isotropic cells are exactly the ones that bend light only 2/3 as much as GR.

## Scores (registered; G1 tolerance and P5 operational form amended before production, LOG)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G1 | t ↔ x mirror: per flavour ≤ 1e-12; balanced K_tt ≤ 1e-3 F(0) | 6e-15; 5.2e-6 | pass |
| G2 | Fierz–Pauli control gives γ = 1, h_nn = h_tt | 1 ± 1e-15 | pass |
| P1 | φ < 0 (as the control) | φ = −1653 (control −1661) | pass |
| P2 | \|γ − 1\| ≤ 0.02 | 1.0070 | pass |
| P3 | \|G_clock/G_tensor − 1\| ≤ 0.02 | 0.9956 | pass |
| P4 | \|h_nn/h_tt − 1\| ≤ 0.03 | 1.0141 | pass |
| P5 | raw uniform/q² ≥ 50 and raw response not Newtonian | 273; A_raw/A_LNO = −0.0066 | pass |

The **separate recompute** (`src/exgc127_recompute.py`) eliminates a different variable, writes the uniform matrix out by hand and solves the GR control in closed form. It reproduces every number to ≤ 1e-6 relative. Shared dependencies are the raw records and the engine.

## What this means for the mechanism goal

- **Light bending is no longer an input.** In GC37B, GC95 and GC96 the spatial links were tied to the clock by hand, which built in the ×2 bending. Here the vacuum chooses the relation itself: γ = 1 to 0.7%, with one G to 0.4%. Clock and space come out as GR's single field.
- **The clock rate acts as a constraint, not a free field.** The solution is a saddle of the vacuum's static energy, as in GR (lapse = Lagrange multiplier). Any rule that gives the clock rate its own uniform cost destroys long-range gravity. Here that cost comes from the lattice; in CDT (GC122) it came from entropy.
- **The remaining choice is LNO.** Under number = volume it removes only the non-covariant lattice term, because Λ is already gone (GC121). It is still a rule we chose. Removing it by symmetry instead, with random number = volume cells (causal-set-like), is the natural next design.

## Caveats

- **Linear order, one scale.** This is s = 1/2, momentum along [100], at q = 0.1μ. The [111] anisotropy is known to be about 0.5% (GC124). Nonlinear strength is Stage 2 (outlined, not run).
- **The 0.7% γ and 1.4% h_nn offsets** are of the size of GC124's covariance errors at this s (one G 0.2490). Their s-trend was not measured.
- **The planar source couples only to h_tt** (dust at rest). The knot case is argued in the plan (Laue-balanced, same at linear order), not run.
