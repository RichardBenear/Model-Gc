# EX-GC201: on fully random spacetime networks, one ordinary field already gives attraction, and in 2+1 a single G

2026-12-26 | Claude | EXPLORATORY desk (old records only) | Go-ahead: "go ahead with the desk check" (Richard, 2026-12-26 15:07 UTC) |
**PI CLOSED on merge of PR #261** (unless Richard writes "it's open"). CVM, our construction.

> **Correction, 2026-12-26 (EX-GC202).** Conclusions 2 and 3 and the "number-only" section are **withdrawn**. The determinant scored here contains the product of all cell
> volumes, which has no field in it and gives the whole attraction. With it removed, one fermion field weakly repels (4D shear κ = −0.019). Conclusion 1 stands.
> See [EX-GC202](../EX-GC202/EX-GC202_note.md). The text below is unchanged.

- **Forecasts:** LOG row, commit ae2ff390. The notes of the old studies were read before it was written; the per-field numbers were not.
- **Code:** `src/exgc201.py`, `src/exgc201_fit.py` (2+1), `src/exgc201_4d.py` (4D, post hoc), `src/exgc201_recompute.py`. Seconds of computing.

## Conclusion

1. **Only one kind of cell structure in our records can give gravity and light one speed for a single ordinary field: points random in
   time as well as space, with the network rebuilt for the geometry.** Every regular lattice misses, and so does random space with regular ticks.
2. **On that structure one ordinary field gives attraction by itself.** This is new, although the data are from 2026-12-11 to 12-17. In
   2+1 all five data points fit one positive Newton constant (22 standard errors from zero). In 4D the gravitational-wave type ripple
   has the attractive sign in every sample, and grows as wavelength^-2, as Einstein's action requires.
3. **We had missed it because only a balanced sum of four fields was ever scored.** That sum is built to cancel the leading term. The
   "wrong sign" of EX-GC147 to 149 is about 0.1% of what one field gives (0.8 against 840).
4. **Not shown:** the size-type ripple in 4D (so "one G" in 4D is untested), an ordinary scalar on these networks above 1+1, other lattice forms
   of the fermion, and anything in real time. No speed was measured directly; it follows from symmetry (below).

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| T1 | every single-field structure with a preferred direction misses equal speed by more than 5% | all those with a measured speed or one-G ratio do | pass |
| T2 | 2+1, per field: uniform shear costs nothing (3 SE) | −0.4 to −0.3 SE at all four masses | pass |
| T3 | 2+1, per field: the Newton coefficient is **not** resolved | resolved at 12 to 14 SE in each channel, attractive | **fail** |
| T4 | no record shows attraction for one ordinary field on a random spacetime network above 1+1 | wrong in 2+1 and in 4D | **fail** |

T3 and T4 failed because I assumed the lattice noise would swamp a single field, as EX-GC136 found for the uniform shear. For ripples the
single-field signal is about 100 times the balanced one in 2+1, so it stands out.

## What each structure does with one field

| Structure | Record | One speed? |
|---|---|---|
| Regular cells, ordinary time | EX-GC103, 105, 106 | No: gravity 2.2 to 4.9 times light, direction-dependent |
| Regular cells, time counted like space | EX-GC106 B, 117 | No: 0.55 to 0.89 off the axes; one-G ratio 0.11 instead of 0.25 |
| Regular 4D points, fermion plus 4 scalars, no balancing | EX-GC174Y | No: size/shear ratio −2.6 to −2.9 instead of −12 |
| Random space, regular ticks | EX-GC128 (S) | No: a clock-against-space change costs 0.489 per area (77 SE); it should cost nothing |
| Random space only | EX-GC182 to 184 | Unknown: only stiffness was measured, not inertia |
| **Random spacetime** | EX-GC128 (P), 133, 137, 141, 196, and below | Allowed: no preferred direction, relabelling exact for each field |

**Why one speed follows on the last row.** The network has no preferred direction, and flat space in wavy coordinates gives the same answer sample by
sample (EX-GC141, at most 9e-8 per field in the shift-type channel). So at long wavelength the response can only be Einstein's term plus a volume term and
smaller curvature-squared terms. A ripple that varies along the time axis costs the same as one that varies along a space axis, and gravity's speed equals light's. This is an argument from symmetry in
imaginary time, supported by the fits below. It is not a measured speed, and in 2+1 there are no gravitational waves to measure.

## 2+1: one Newton constant for one field (EX-GC140 records, 48 + 41 + 40 samples)

κ = 1/(16πG) in units of the point spacing; positive means attraction. The shear ripple and the size ripple have opposite signs of response, as Einstein's
action requires; dividing by its curvature integral gives the same κ.

| field mass | κ from shear ripple | κ from size ripple | one κ for all five points | fit probability |
|---|---|---|---|---|
| 0.3 | 0.071 ± 0.006 | 0.083 ± 0.006 | 0.0769 ± 0.0035 | 0.48 |
| 0.6 | 0.071 ± 0.006 | 0.082 ± 0.006 | 0.0759 ± 0.0034 | 0.55 |
| 0.9 | 0.072 ± 0.005 | 0.081 ± 0.006 | 0.0759 ± 0.0033 | 0.61 |
| 1.2 | 0.072 ± 0.005 | 0.081 ± 0.006 | 0.0763 ± 0.0032 | 0.66 |

- G is about 0.26 point spacings. The four masses use the same networks, so they are one test, not four.
- With curvature-squared terms added, κ = 0.057 to 0.060 ± 0.015 (4 SE). So the sign is firm and the size is known to about 25%.
- The two channels agree to about 15 ± 13%.

## 4D: shear ripple of one field (post hoc reading, LOG amendment 1; 4 samples per box)

| Network | n = 1 | n = 2 | ratio (4 if ∝ k²) | κ from the difference |
|---|---|---|---|---|
| Poisson, box 8 | −147 ± 21 | −568 ± 19 | 3.86 | +0.111 ± 0.001 |
| Poisson, box 12 | −392 ± 25 | −1442 ± 28 | 3.68 | +0.123 ± 0.001 |
| hard-core points, not rebuilt, box 8, mass +0.3 / −0.3 | +198 / +254 | −44 / +6 | | +0.064 / +0.065 |

- Mass 0.3; heavier masses agree within 3% on Poisson points. Uniform shear on Poisson points costs 32 ± 43, consistent with zero.
- κ from the longest ripple alone is 0.116 ± 0.017 and 0.138 ± 0.009. G is then about 0.15 to 0.18 spacings².
- The hard-core points were placed in coordinates and keep a preferred shape (EX-GC151). There the raw response has the wrong sign at the longer ripple:
  this is what a network that is not rebuilt does, as in EX-GC196.
- Changing the sign of the mass changes κ by 3%, so the odd-in-mass lattice term that upset EX-GC147 to 152 is negligible here.

## Is this the "number-only" rule of EX-GC200?

It looks like it. EX-GC200 needed a phase that depends only on how many cells are made, put in by hand, to give the size direction the opposite sign with the same G.
On the rebuilt random network, where number means volume, the 2+1 size ripple has that opposite sign with the same G, and nobody put it in.
The equivalence is shown in imaginary time only. EX-GC199 is still our only real-time rule, and there the phase is by hand.

## Limits

- **Lattice form of the fermion.** All numbers use one Wilson strength (r = 1). On a regular 4D lattice a fermion alone has the *opposite*
  sign at r = 1 and turns attractive at r = 0.5 (EX-GC174X, Y). So the sign for one field is not yet known to be independent of the lattice form.
- **The strength is unexplained.** A smooth cutoff at one spacing would give κ of about 0.004 in 2+1 and 0.001 in 4D (my estimate from the standard
  heat-kernel formula). The measured values are roughly 20 and 100 times larger, so they come from cell-scale detail. The size of G is not a prediction.
- The points are scattered at fixed number per volume by hand. Why nature's rule would do that is still open.
- Imaginary time only, small boxes, ripple wavelengths of 4 to 16 spacings.

## Separate check

`src/exgc201_recompute.py` uses leave-one-out errors, a closed-form fit and curvature integrals from computer algebra instead of the stored ones. The 2+1
values agree to 1e-8, the 4D values to rounding, and the 4D Einstein integral is −k²/2 per volume as used. Shared: the raw records. EX-GC140's own recompute
had already rebuilt two of the 2+1 samples from their seeds.

## Next (not approved)

The missing half of the 4D test: a **size-type ripple for one field on the same rebuilt random 4D network**. Einstein's action fixes it at −12 times the shear
ripple, with no free number. The same run should repeat both ripples at a second Wilson strength (r = 0.5). If the ratio fails, or the sign flips with r, this route is in trouble. A timing
test comes first; I expect about 2 to 4 core-hours, which may need a raised cap.
