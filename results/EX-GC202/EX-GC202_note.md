# EX-GC202: the attraction found in EX-GC201 came from the cell volumes, not from the field

2026-12-26 | Claude | EXPLORATORY | Go-ahead: "go ahead with 4 core-hr cap" (Richard, 2026-12-26 16:09 UTC) |
**PI CLOSED on merge of PR #262** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 9bb7a439, before the run; amendment 1 (2+1), written after the 4D score and before its own run.
- **Code:** `src/exgc202.py` (engine), `exgc202_geo.cpp`, `exgc202_gate.py`, `exgc202_run.py`, `exgc202_score.py`, `exgc202_recompute.py`, `exgc202_2p1.py`, `exgc202_2p1_score.py`.
- **Cost:** about 3.5 of 4 core-hours, cloud, 4 workers (tests about 0.6, main run 2.64, 2+1 check 0.20).

> **Added after [EX-GC205](../EX-GC205/EX-GC205_note.md):** the attraction from the cell volumes alone came from building each cell in flat coordinates. With true curved cells it vanishes (−0.0015 ± 0.0012, post hoc). The lead that "roomy cells count more" could give gravity is withdrawn.
>
> **Added after [EX-GC206](../EX-GC206/EX-GC206_note.md):** the fermion's repulsion is confirmed on random 4-spheres, with the same strength as the shear ripple here (ratio 1.07 ± 0.16), so the one-G question left open below is answered for these cells. With true curved cells the repulsion is stronger (−0.035 ± 0.003).

## Conclusion

1. **EX-GC201's main claim was wrong.** One ordinary fermion field on the random network does not attract by itself. It gives weak **repulsion** in
   the shear ripple, at both lattice forms tested: κ = −0.0189 ± 0.0001 at Wilson r = 1 and −0.0127 ± 0.0001 at r = 0.5 (κ = 1/(16πG); positive would be attraction).
2. **Where the attraction came from.** The matrix our code builds is (cell volume) × (D + m). Its determinant therefore contains the product of all cell volumes, a
   purely geometric factor with no field in it. That factor alone gives +0.153, more than the whole +0.134 credited to the field.
3. **Why nobody noticed.** In every earlier study four fields were balanced so that this factor cancels exactly. EX-GC201 was the first to score one
   field alone. I did not check what else was in the matrix, and Codex's review did not catch it either.
4. **The "one G" test is unresolved.** The size ripple was too noisy at the longest wave for the pass rule I froze.

## Which determinant is the right one?

The number of quanta in a cell must not depend on how the cell's size is written down, so each cell's field value has to be scaled by the square root of its volume.
That gives det(D + m). It is also the usual choice in the continuum (Fujikawa's variable g^(1/4)φ). Dropping the scaling is
not inconsistent, since the factor treats all coordinates alike. But it is a separate rule about geometry, and its strength is free. A 2025 paper on
this question states the general point: the choice of measure changes only the power-law cutoff terms ([arXiv 2503.02941](https://arxiv.org/html/2503.02941v1)). Newton's
constant in our approach is exactly such a term, so for us the choice decides the sign.

I named det(D + m) as the primary quantity before the production run.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| U1 | one G passes for D + m at r = 1 | size/shear ratio −4.6 ± 3.9; interval ± 9 | **not passed, unresolved** |
| U2 | the same at r = 0.5 | −7.8 ± 7.0 | **not passed, unresolved** |
| U3 | det K at r = 1: shear κ(0) = 0.133 ± 0.02, ratio not failed | 0.1343 ± 0.0007; ratio 2.5 ± 0.8, unresolved | pass |
| U4 | cell volumes carry more than half of the det K shear value | 114% | pass |
| U5 | uniform shear costs nothing (3 errors) | −8 ± 10, 2 ± 11, −14 ± 11, −4 ± 11 | pass |
| V1 | 2+1: det K shear κ within 0.02 of 0.077 | 0.077 ± 0.005 | pass |
| V2 | 2+1: cell volumes carry more than half | 115% (0.089 ± 0.005) | pass |
| V3 | 2+1: D + m shear κ negative at r = 1 | −0.012 ± 0.004 (4 networks) | pass, modest |

U4 was shaped by the gate, which I had seen (disclosed in the row).

## Numbers (4D, box 6 × 6 × 16 × 6, 8 networks, mass 0.6)

κ by wave number (0.39, 0.79, 1.18 per spacing). Errors in brackets are in the last digits.

| Quantity | shear n = 1, 2, 3 | shear, long wave | size n = 1, 2, 3 |
|---|---|---|---|
| **D + m, r = 1** | −0.0189(1), −0.0187(1), −0.0185(1) | **−0.0189(1)** | 0.054(53), −0.014(11), −0.0135(52) |
| **D + m, r = 0.5** | −0.0127(1), −0.0126(1), −0.0123(1) | **−0.0127(1)** | 0.064(63), −0.007(13), −0.006(7) |
| det K, r = 1 (used in EX-GC201) | 0.1330(7), 0.1293(7), 0.1235(6) | 0.1343(7) | 0.277(80), 0.167(14), 0.176(7) |
| cell volumes alone | 0.1519(7), 0.1481(7), 0.1420(7) | 0.1532(7) | 0.223(50), 0.181(10), 0.189(5) |

- **A post hoc look at one G.** Weighting the three size values by their errors gives −0.013 ± 0.005 for D + m at r = 1, against −0.0189 for shear, and −0.006 ± 0.006
  against −0.0127 at r = 0.5. Both are compatible with one G, a negative one. This is not the frozen test.
- The shear value hardly changes with wavelength, so the 11% rise with box size in EX-GC201 also came from the cell volumes.
- The strength that EX-GC201 could not explain, 20 to 100 times a simple estimate, was mostly the cell volumes too. The field's own part is still about 18 times my smooth-cutoff estimate in 4D, with the opposite sign.

## What survives and what does not

| Earlier statement | Now |
|---|---|
| Only points random in time as well as space allow one speed for one field (EX-GC201, point 1) | stands; it rests on symmetry, not on the determinant |
| One field alone attracts, 2+1 and 4D (EX-GC201, point 2) | **withdrawn** |
| One positive G in 2+1 (EX-GC201) | **withdrawn** as a statement about the field; what was fitted is mostly the cell volumes |
| Rebuilding the network does by itself what EX-GC200's number-only phase does | **withdrawn** as evidence; it used the same numbers |
| Balanced four-field results (EX-GC137 to 158) | unaffected: the weights add to zero, so the factor cancels exactly |
| EX-GC196 (1+1, −1/(24π)) | long-wave value unaffected: a cell-volume factor has no Einstein term in 1+1, only shorter-wave corrections. I argued this, I did not rerun it |
| EX-GC198 to 200 | unaffected |

The "fermion alone" numbers of EX-GC174X and EX-GC174Y (regular 4D lattice: wrong sign at r = 1, attractive at r = 0.5) were not separated from the cell volumes either. I have not
checked how large the factor is there, so those single-field signs should not be relied on until someone does.

**Added after EX-GC203:** with a new noise reduction, the size ripple of this fermion is clearly negative too (−0.0218 ± 0.0015 at n = 3). Whether it shares one G with the shear ripple is still unresolved.

## A lead, not a result

The cell-volume factor is interesting in itself. It is a local rule of pure geometry, "roomy cells count more", and it gives an Einstein-type attraction in the shear ripple. Its size ripple
is compatible with the same G. But the exponent is free, so G would be put in by hand, as with the volume power that lattice gravity
already carries as a free parameter ([arXiv 0706.2342](https://www.arxiv.org/pdf/0706.2342)). It becomes interesting only if something fixes the exponent.

## Checks

- **Gate:** on a 4 × 4 × 8 × 4 box the fast engine against the original construction with its own geodesic code and exact determinants: shear within 1.3%, size within 1% and 5% (the
  probe scatter is 5 to 10%), cell volumes within 0.4%.
- **Recompute:** a single least-squares fit to all channel means, with bootstrap errors, gives the same long-wave values to 10 digits. The Einstein integrals (−k²/2 and +6k²) are reproduced by finite differences. Shared: the raw records.
- 2+1 uses the original code and exact determinants throughout, and reproduces the EX-GC201 value of 0.077.

## My mistakes

- EX-GC201: scored a determinant without checking that it was the field's alone.
- The pass rule here gave the noisiest wave the largest weight. The size noise grows roughly as wavelength squared; an error-weighted fit would have been better.

## Next (not approved)

The same network with **one ordinary scalar field**, scaled correctly. The continuum formula says a scalar should attract, and EX-GC182 found that on random space. It is much cheaper than the fermion. If
the scalar also repels here, ordinary matter alone does not give gravity on this network, and the geometry's own rule has to.
