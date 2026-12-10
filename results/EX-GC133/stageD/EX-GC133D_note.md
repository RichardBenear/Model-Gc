# EX-GC133 Stage D: the random substrate removes the lattice's extensive uniform term (2+1D) — EXPLORATORY

Status: run 2026-12-09/10 (cloud, 1.66 core-h in the ledger + up to ~0.3 lost to a cloud restart, of the 4 cap),
**PI CLOSED 2026-12-10 13:59 UTC** (Richard: "close 129 and 133"); registered verdicts unchanged. Plan `spec/EX-GC133D_plan.md` (frozen in 023e035 before production). CVM, our construction.
Claude: all roles.

## Conclusion
On the random intrinsic substrate (Poisson points, Delaunay in the metric), the PV-balanced 3D Hodge Dirac–Kähler
vacuum shows **no uniform-strain (graviton-mass-type) term**, within errors. The regular lattice has one, exactly
computed. F1–F3 pass, and the recompute agrees. F4 (noise scaling) failed narrowly in one channel.

| per volume, strain ±0.3 | Poisson mean ± SE | regular lattice (exact) | separation |
|---|---|---|---|
| off, L 10 (40 samples) | −0.00007 ± 0.00023 | 0.00397 | 17.7 SE |
| off, L 12 (16) | −0.00022 ± 0.00026 | 0.00399 | 16.0 SE |
| diag, L 10 | −0.00012 ± 0.00029 | 0.00136 | 5.1 SE |
| diag, L 12 | −0.00017 ± 0.00022 | 0.00117 | 6.1 SE |

So the extensive term on the regular lattice is a labelled-lattice artefact. A statistically isotropic substrate built
from the metric does not have it, as the desk argument said. This is the 2+1D answer to the main risk named for the
4D build.

## Scores (frozen)
- F1 |K_P(off)| ≤ max(3 SE, 0.0004): pass (0.00007, 0.00022).
- F2 |K_P(diag)| ≤ 3 SE + lattice tail: pass.
- F3 K_R(off) − K_P(off) ≥ 5 SE: pass (17.7, 16.0).
- F4 sd ratio L12/L10 in [0.5, 0.95]: **FAIL** (diag 0.48, just below; off 0.73).
Gate G1 (sparse regular lattice = Bloch at L 10): 1.1e-9, 4.7e-11, pass.

## Recompute (`src/exgc133d_recompute.py`)
Per-flavour sums redone from raw records; 10% trimmed means (off −0.00011, −0.00017; diag −0.00004, −0.00011) with
bootstrap SE 0.00022–0.00030 and medians. F1–F3 reproduce.

## Caveats
- 2+1D Hodge forms, not 4D spinors. The 4D build is still needed for the real question.
- Errors (~0.00025) bound any Poisson extensive term at about 6–15% of the lattice value. They don't prove it is zero.
- The cloud environment restarted mid-run. Four completed records were kept, the driver resumed, and the lost
  in-flight work is outside the ledger.

## Next (suggested, not requested)
The 4D random spinor substrate (Stage B's original target). It is a multi-day build: 4D periodic Delaunay, a spin
connection from simplex frames, PV spinor flavours, and GC132's measures. A cheaper first step is a 4D Hodge version
of this exact test (forms only), reusing this engine's structure, to check that the 2+1D result carries to 4D.
