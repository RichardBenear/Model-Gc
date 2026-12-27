# GC204–208 review — What changes when the vacuum gains a cell?

27 December 2026 · Codex · Exploratory review of main at d8f8320

**I would retire the sum of log cell volumes as our leading explanation for attraction.** With consistently curved cells its signal on four-spheres is compatible with zero. The scalar still gives the attractive sign. The strongest remaining reason to investigate Richard’s [common vacuum hypothesis](../discussions/2026-12-26_common-vacuum-hypothesis.md) is a question about dynamics. Can one microscopic rule tell us how geometry and matter change together, without choosing a different counting convention for each field to obtain a desired sign?

A cell being split for computational convenience and a new physical degree of freedom being created are different events. The first should leave predictions for distant observers unchanged. The second may have a physical cost. Treating both as “idle” risks imposing the answer before we know which event we are modeling.

## What I accept from the five studies

Positive κ denotes the attractive sign of a curvature response in imaginary time. The studies do not directly measure a force or a real-time birth rate.

| Study | Finding and qualification |
|---|---|
| [GC204](../results/EX-GC204/EX-GC204_note.md) | Gauss’s law constrains allowed states but leaves their relative weight across networks open. Curvature changes the link count, so a constant per link can change κ. The simplex coefficient −2.311 missed W4. Continuity when a link first appears restricts constants, but leaves smooth weights available. |
| [GC205](../results/EX-GC205/EX-GC205_note.md) | The best volume power, 0.080 ± 0.013, reduced the scatter by just 0.77%. A different criterion gave −0.38. Neither identifies a unique law. The scalar sphere/shear ratio 1.04 ± 0.15 is encouraging independent evidence. It does not reverse GC203’s failed registered size-ripple test. Correcting volumes alone gave a misleading sign because the links still used a different geometry. |
| [GC206](../results/EX-GC206/EX-GC206_note.md) | The original curved-cell test J1 failed. The exact-cell amendment supports negative fermion κ at both Wilson settings. At r = 1 the sphere estimate moves from −0.02032 to −0.03474. The shear comparison still uses flat-built cells. A single gravitational strength with consistently curved cells remains untested. |
| [GC207](../results/EX-GC207/EX-GC207_note.md) | The site vector gives −0.0602, dominated by an explicitly supplied curvature coupling of −0.0718. The site model has approximate gauge symmetry. At charge 0.303 the link estimates are +2.28 and −1.52. The latter comes from an amended run using an approximation whose bias is outside the quoted ±0.13. The physical photon sign remains open. |
| [GC208](../results/EX-GC208/EX-GC208_note.md) | Subdividing a triangle and subdividing its dual surface favor different laws. All four forecasts failed as written. Higher precision explains R1 and closer pairs support R2 after the fact. R3 and R4 expose a substantive ambiguity. Introducing a time direction is a proposal only. |

### Correction to my GC202–203 interpretation

The [earlier review](EX-GC202-203_codex_review.md) highlighted a geometry-only ratio near one. Two responses can agree while sharing a construction error. In [GC206’s amended records](../results/EX-GC206/exact.json), the curved-cell correction to the volume coefficient is −0.03992, leaving **−0.00121 ± 0.00208**. The scalar remains **+0.00576 ± 0.00090**. This undercuts the proposed volume mechanism on spheres. Repeating the ripple calculation with consistent curved cells would determine how much of the earlier ratio survives. A near-zero denominator would make the ratio uninformative, so report both absolute coefficients first.

## Two issues worth resolving before a larger simulation

### 1. What does an idle point mean?

I refit [GC208’s archived insertions](../results/EX-GC208/idle.npz). Let x be the change in link count and y the change in log weight. GC208 subtracts b x using the regression slope b. This removes the linear trend with link count. It leaves the mean change equal to the fitted intercept.

| 192-point networks | Slope b | Mean left after subtraction | Published κ after subtraction |
|---|---:|---:|---:|
| Angle | +1.171 ± 0.058 | −20.35 ± 0.99 | +1.10 |
| Flux | −9.731 ± 0.186 | +89.86 ± 3.17 | −4.27 |

These intercepts are in the archived convention. A fixed factor per point can shift either one without changing the fixed-N curvature fit. That freedom matters precisely when histories with different point counts compete. GC205 already identified the constant per point in its paper argument.

**Sensitivity check, post hoc.** If the only adjustable term is per link and we instead impose zero mean by using mean(y)/mean(x), the same arithmetic gives κ ≈ −0.35 and +2.14 respectively. Both signs reverse. These are convention-dependent illustrations, not revised physical estimates. The lesson is that a slope constraint and a population rule answer different questions.

For reproduction, flatten the first two axes of n192, use columns 0, 1 and 1+2 for x, angle y and flux y respectively, and jackknife by deleting one whole network at a time. For each slope use κ = κ₀ + 1.1555 b with κ₀ from [idle.json](../results/EX-GC208/idle.json). The same slope calculation at 96 points gives +1.045 and −9.431.

### 2. Are the two photon laws just different normalizations?

Only in the common Gaussian approximation. The exact compact functions used in [GC208’s cut test](../src/exgc208.py) have different shapes. A constant multiplier cannot change the first Fourier coefficient divided by the zeroth. For the cosine angle law this ratio is I₁(x)/I₀(x), while for the flux sum it is exp(−1/(2x)). At x = 1 they give **0.4464 versus 0.6065**.

Thus the fixed-network equivalence stated in GC207 needs a regime qualifier. The finite-charge comparison can mix a change in local field physics with a change in geometric weighting. This calculation alone does not tell us which contribution dominates the measured curvature response.

## What I would do next

1. **Separate normalization from field physics first.** On small closed networks where GC207 can check exact sums, use the very same compact kernel twice. Normalize it once to unit value at zero angle and once to unit angular average. All normalized fixed-network observables must agree. The log-weight difference must equal the sum of the known local normalization changes. Then compare the two different kernels at matched first Fourier ratio and measure the second ratio. This isolates a real change in shape before introducing a clock.
2. **Test whether matter changes the preference for a new point.** For identical boundaries and the same proposed insertion, subtract the empty-vacuum change in log weight from the change with a localized excitation. A field-independent constant per point or link cancels for that paired move. Keep the excitation physically matched across the two resolutions. Compare near and distant insertions, then repeat with another species at matched stress. [GC188](../results/EX-GC188/EX-GC188_note.md) warns that contact density can masquerade as energy. A signal would show matter sensitivity, not prove shared constituents or supply an absolute rate.
3. **If pursuing GC208’s clock proposal, test independence of the chosen time axis.** First rotate the slicing on matched flat samples, keeping the physical probe fixed. Check whether the directional difference shrinks with refinement before interpreting a sphere fit. A time circle can select a useful computational direction while still leaving a detectable preferred frame. GC201’s equal-speed argument was symmetry-based, not a propagation measurement.

I would prioritize the first two checks over a new particle census. They address what is being changed and what could actually trigger it.

## Scope

I reviewed the five notes, relevant scoring and kernel code, archived results and earlier catalog entries. I checked the GC205 scatter change, GC206 coefficient arithmetic, GC207 site decomposition and GC208 regressions and Fourier ratios. I did not rerun the production simulations or validate the geometry engines independently. The sensitivity checks do not change any registered verdict or authorize a new run.
