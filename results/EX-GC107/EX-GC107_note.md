# EX-GC107 — is the varying-metric improvement a vacuum-energy leak? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC107_plan.md) (committed before the run). PI go-ahead 21:37 UTC ("run it"), cap 0.5 core-h; used 0.22 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 00:21 UTC.**

## Result in one paragraph

**My hypothesis was wrong.** Cancelling the sea's uniform tensor response with Pauli–Villars flavour sums does not remove the dependence on how the metric is placed in the cell. The smooth placement still gives speeds 5–20% higher than centre sampling (P1 fails), so Codex's smooth-metric pilot was not just a vacuum-energy leak.

Two other findings matter more:
- **Cancellation reshapes the tensor sector.** All stiffnesses stay positive (P2 passes). Under centre sampling the off-axis speeds move from 0.54–0.90 (single flavour) to 1.04–1.06 (regulator set R1) and 1.06–1.12 (R2). The cancelled stiffnesses are about 300 times smaller, so these are small differences of large numbers. They depend on the regulators and on the grid at the 1% level: S1(c) fails at 1.2%. P3 (1.00 ± 0.05) fails narrowly for R1 and clearly for R2.
- **The smooth placement has a wrong-sign mode the pilot did not sample.** For a single flavour, the × polarisation along [110] has a *negative* spatial stiffness (−0.0139 at m = 0.5), at every mass tested (0.5–2.5). So smooth placement on its own reintroduces an instability, like GC104's. It is stable only after the cancellation.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) pilot rows reproduced ≤ 1e-9; (b) combination uniform = 0 ≤ 1e-10; (c) R1 [111] × speed 12⁴ → 16⁴ ≤ 1e-3 | (a) 2.7e-11; (b) 3.9e-14; (c) **1.2%** (1.0557 → 1.0687) | **fail** (c) |
| P1 | after cancellation, smooth and centre speeds within 2% ([111], [110], both sets) | R1: +12.1% [111] ×, +13.2% [110] +, +4.8% [110] ×; R2: +15.8%, +19.8%, +4.9% (single flavour: +15.1%, +11.2%, and [110] × undefined) | **fail** |
| P2 | all cancelled secants positive | all 40 positive (6e-4 to 1.7e-3) | **pass** |
| P3 | cancelled centre speeds 1.00 ± 0.05 ([111], [110]) | R1: 1.056, 1.040, 1.050; R2: 1.122, 1.115, 1.058 | **fail** |

**About S1(c).** This is not a coding error. The cancellation removes about 99.7% of each stiffness, so grid errors that are 1e-4 in a single flavour become about 1% in the combination. P1's placement differences (5–20%) are about ten times that uncertainty, and the same at 16⁴ (11.2% against 12.1%), so P1's failure stands. P3's R1 values are within about 1% of the 5% boundary, so P3 is not settled at this grid. Under the frozen rule, S1 failing means "fix before reading". The readings below are therefore given with this caveat, not as scored results.

## Numbers (12⁴, |q| = 0.02; secants × 10⁴ for the combinations)

| sea | weights (c₁, c₂) | [111] × centre / smooth speed | [110] + | [110] × | [100] stiffness +, × (centre) |
|---|---|---|---|---|---|
| single, m = 0.5 | — | 0.742 / 0.854 | 0.897 / 0.998 | 0.537 / *spatial < 0* | 0.326, 0.108 |
| R1 (M = 1, 2) | −1.426, 0.443 | 1.056 / 1.183 | 1.040 / 1.177 | 1.050 / 1.100 | 5.7e-4, 6.7e-4 |
| R2 (M = 1.5, 2.5) | −2.049, 1.114 | 1.122 / 1.300 | 1.115 / 1.336 | 1.058 / 1.110 | 1.10e-3, 1.25e-3 |

- In the cancelled seas the two axial polarisations are nearly equal (5.7 against 6.7 × 10⁻⁴ for R1). In the single flavour they differ threefold. The anisotropy shrinks in every measure.
- Single-flavour uniform responses fall slowly with mass (−0.76 → −0.58 for [111] ×, m 0.5 → 2.5). So the flavour sum mostly cancels a lattice-scale piece common to all masses, together with most of the stiffness.
- A separate recompute fixes the weights from the two axial uniforms instead of the invariant shortcut. It gives the same weights and speeds to 1e-12 (`EX-GC107_recompute.json`).

## What it means

- **The leak hypothesis is out.** Placement dependence is a real property of the counted vacuum's O(q²) tensor response, not an artefact of an unsubtracted vacuum energy. My earlier objection to the pilot was wrong in its main claim. The smooth placement does carry independent information, as Codex suggested.
- **But the smooth placement is not simply better.** In a single flavour it makes × along [110] unstable. It needs the cancelled sea, or something else, to be healthy.
- **Vacuum-energy cancellation is the more promising lever.** With the cubic-lattice vacuum energy cancelled, centre-sampled speeds come within 4–12% of 1 in every tested direction, and the polarisations nearly equalise. That fits GC37A's hint that a Pauli–Villars-regulated induced action gives c = 1. The remaining spread depends on the regulator masses (R1 against R2), and the cancelled stiffness is about 300 times smaller, so the induced G is about 300 times larger.
- **For the mechanism goal.** These Pauli–Villars weights are negative (ghost regulators), so this is a diagnostic, not yet a substrate. The open question is whether a physical counted vacuum can cancel its own lattice-scale vacuum energy, for example through a balance of matter species (bosons against fermions, or several DK seas). If it can, the tensor sector may come out close to isotropic.

## Codex review corrections (2026-12-04, [review](../../review/EX-GC107_codex_review.md))

Scores stand. Codex rebuilt the weights and combinations from the records and agrees with them. Corrections to the reading:
- **What was cancelled is not vacuum energy.** Along the family g = exp(εh) with tr h = 0, the cell volume is constant, so a covariant cosmological term Λ√g has zero curvature there. The cancelled uniform TT response is the lattice vacuum's *uniform shear sensitivity*: a non-covariant, lattice-induced graviton-mass-like term. Every mention of "vacuum energy" above should be read in that sense. The lapse and trace responses were not cancelled.
- **The G statement is withdrawn.** "The induced G is about 300 times larger" does not follow: N's stiffness was not computed in the combinations.
- **The grid sensitivity sits in the coefficients, not only in the ratio.** With the 12⁴ weights held fixed at 16⁴, the R1 [111] centre ratio is 1.070 (refitted: 1.069). The temporal and spatial coefficients themselves move by 7% and 10% between grids, so they must converge before any speed ratio is read.
- **Smooth-placement sign.** The negative [110] × spatial secant is established at |q| = 0.02. Its limiting sign and any growing pole need a small-q and Lorentzian test.

Codex's follow-up: Y1-style metric placement with the DK vacuum still generating the action, gated first on the single-flavour [110] × channel at several small q. Keep R1 as a diagnostic, and converge each coefficient on denser grids.

## Possible next steps (not planned)

- **Regulator dependence and the continuum.** Use more flavours (cancel the uniform and the q²-anisotropic invariants together), heavier and more widely separated regulator masses, and larger grids, to see whether the cancelled speeds converge to 1.
- **Physical cancellation.** A boson–fermion counted sea (scalar plus DK) whose uniform tensor responses cancel with positive weights, avoiding ghosts.
- Smooth placement only in a cancelled sea, together with the gauge identity.

## Files

- `src/exgc107.py` (run → `records/`, `run.log`).
- `src/exgc107_score.py` → `EX-GC107_results.json`.
- `src/exgc107_recompute.py` → `EX-GC107_recompute.json`.
