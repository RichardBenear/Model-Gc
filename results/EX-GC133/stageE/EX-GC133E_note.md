# EX-GC133 Stage E: the random-substrate result holds in 4D (Hodge forms) — EXPLORATORY

Status: run 2026-12-10 (cloud, 1.89 core-h of the default 2 cap in the production ledger; development and gates,
about 0.5 core-h more, are outside it), **PI CLOSED 2026-12-10 13:59 UTC** (Richard: "close 129 and 133"); registered verdicts unchanged. Plan `spec/EX-GC133E_plan.md` (frozen in 9b2859c before
production). CVM, our construction. Claude: all roles.

## Conclusion
In 4D (3+1D Euclidean), the random intrinsic substrate (Poisson points, Delaunay in the metric) shows no extensive
uniform-shear (graviton-mass-type) term for the PV-balanced Hodge Dirac–Kähler vacuum. The regular lattice has one.
Both forecasts pass. This is the same result as Stage D in 2+1D.

| per volume, xy shear ±0.3, box 4 | value |
|---|---|
| Random substrate, mean of 48 | −0.0015 ± 0.0008 (sd 0.0058) |
| Regular lattice, exact, box 4 | 0.00978 (13.6 SE above the random mean) |
| Regular lattice, exact, large box (L 10) | 0.01137 |

- E1 (|mean| ≤ 3 SE + lattice box-4 tail 0.0016 = 0.0041): pass (0.0015).
- E2 (lattice − random ≥ 5 SE): pass (13.6 SE).
Gate G1 (direct = Bloch at L 4): 5.1e-10, pass.

## Caveats
- Only box 4 (about 256 points) and one channel (xy shear). The random mean is −0.13 of the lattice value at 1.8 SE,
  which may be a finite-box tail of the random substrate. Box 5 costs ~8× more per sample.
- Hodge forms, not the CVM's spinor design. The spinor version needs a spin connection built from simplex frames on the
  random complex: the multi-day build named in the Stage A plan.

## Recompute
`src/exgc133g_recompute.py`: per-flavour sums from raw records give a 10% trimmed mean of −0.0017 ± 0.0009
(bootstrap) and a median of −0.0015. E1 and E2 reproduce. Sample 0's W at strain 0 and +0.3 was recomputed with SuperLU
instead of CHOLMOD, a different factorisation library; the largest relative difference is 6.2e-15. The plan had named
the full block-matrix route for this check. It was too slow in 4D (the first attempt timed out), so the
factorisation-library swap replaced it.

## Engine notes
- `src/exgc133e.py` is dimension-general and reproduces the 3D engine (≤ 3e-11), which also re-validates Stages B and D.
- Development slips caught before production: element keys built from rounded coordinates broke d∘d on random
  complexes (now integer image offsets); a dev script set numpy's thread count after importing numpy.
