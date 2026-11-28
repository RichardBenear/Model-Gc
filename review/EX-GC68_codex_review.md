# Independent review of EX-GC68

**GC68 closes GC67’s missing fine-grid control.** At half reference depth and nominal speed 0.2, the endpoint-weighted momentum source (PN2) with the frozen multiplier 4.26 gives a normalized transverse force of 1.00050 on the base grid and 1.00156 on the finer grid. Unity is the pair benchmark. The measured response to changing the multiplier hardly moves with refinement. This supports using 4.26 as a working calibration at this speed. The speed scan and the packet normalization both limit its interpretation as a universal gravitational coupling. Three of five registered predictions and all four checks passed. [Plan](../spec/EX-GC68_plan.md) · [Scorecard](../results/EX-GC68/summary.json)

## Measured force versus inferred coupling

I refitted the pair-minus-single transverse momentum histories to a quadratic and used the linear coefficient and each grid’s reference rest run to reconstruct the registered force ratios. All entries are at the same physical depth and nominal speed.

| Grid | R at 4 | R at 4.26 | Change in R per unit multiplier | Estimated multiplier giving R = 1 |
|---|---:|---:|---:|---:|
| Base | 1.007799 | 1.000502 | −0.02807 | 4.278 |
| Spacing reduced to two-thirds | 1.008851 | 1.001563 | −0.02803 | 4.316 |

The inferred roots differ by 0.038, inside the prespecified 0.05 stability reading. Both nominal roots lie beyond the two sampled nonzero multipliers. The two R values per grid are direct measurements; the roots use a local linear extrapolation. GC68 measures one refinement at one depth and speed. It supplies neither a continuum extrapolation nor a fine-grid zero-depth coupling. The primary scorer uses the 4.26 rest run for both multipliers on both grids. The distinct base rest forces agree to 0.000030 relative; that check was assumed to transfer to the fine grid, as planned. [Run matrix](../src/exgc68.py) · [Scoring implementation](../src/exgc68_summary.py)

## What the speed scan resolves

Holding the source rule fixed addresses a genuine confounding factor in GC67. From nominal speeds 0.2 to 0.3, the scalar-only excess R − 1 grows by a factor 2.494 and the magnitude of the local multiplier slope grows by 2.530. Both exceed the registered bands for quadratic scaling, and the failures persist under the later-window fit. In my refit the high-speed residual relative to quadratic scaling is +0.02928 with the shift off and −0.00218 at multiplier four. Turning the shift on therefore changes that residual by −0.03146. This is direct evidence for substantial cancellation. The difference includes how the scalar field and matter evolve when the shift is present; it is an operational shift-on versus shift-off comparison rather than an independent measurement of a pure shift-sector term. [Experiment record](../results/EX-GC68/EX-GC68_note.md) · [Window sensitivity](../results/EX-GC68/recompute.json)

The inferred best multiplier changes with speed, but the practical size of the effect matters. On the base grid, **one frozen multiplier, 4.26, gives R = 1.00067, 1.00050 and 0.99691** at the three speeds. Its largest observed force error is 0.31%. Thus a speed-dependent fitted root coexists with good approximate performance. Claims of impossibility for every multiplier or speed would require a stated accuracy target and more than two neighboring nonzero multiplier settings.

## The packet normalization remains an experimental question

At nominal speed 0.2 the mean free-packet velocity is about 0.173 on the base grid. Two independent ways of evaluating that velocity agree closely. This verifies the velocity calculation, but leaves open which factor converts a transverse force on this extended packet to its rest-frame value. The secondary factor is the ratio of the moving and rest packets’ mean **energies**. It is not defined as the Lorentz factor evaluated at the measured mean velocity. Shifting the center of a finite-width momentum distribution also does not itself establish that the result is the Lorentz boost of the rest state.

With the energy ratio, the inferred roots at speed 0.2 fall to 4.143 and 4.186. Describing the change as normalization sensitivity is justified. Assigning half the offset physically to a misdefined speed requires an independent force-transformation benchmark. There is also a small reporting distinction: at multiplier four I obtain a high-speed residual of −0.00121 using the energy normalization with the *nominal* speed-squared ratio, and −0.00138 when I also use the *measured* velocity ratio as the plan specifies. The recomputation script retains 2.25 for this diagnostic; the main scorer evaluates the measured ratio. Both versions leave the qualitative conclusion intact. [Free-packet measurements](../results/EX-GC68/EX-GC68_vel.json) · [Recomputation code](../src/exgc68_recompute.py)

## Next experiment and white-paper implication

1. **Measure the field before measuring another pair force.** Prescribe a weak moving source with independently specified current and fixed total momentum. Predict its shift and curl from the continuum weak-field solution at several off-source sites. Compare the unweighted and endpoint-weighted sources at four and 4.26 with identical boundary conditions, then insert the same calibrated probe. This separates field generation from the force normalization. The field equation already contains the multiplier, so this tests consistency with the external source normalization; a microscopic derivation of four requires separate evidence.
2. **Give the force normalization its own control.** Use a continuum Dirac packet and known weak external field with the rest preparation, moving preparation, fields and readout transformed together. Compare the measured transverse impulse with the nominal and energy-based predictions as packet width varies. This can establish which normalization the lattice experiment should approach before using its fitted multiplier as a physical parameter.
3. **Keep reciprocity open.** PN2 weights the source but leaves the probe coupling canonical. A matched matter–shift–lapse energy account in an evolving well is still needed, independently of the calibration outcome.

**Suggested v0.6 wording:** “At half reference depth and nominal speed 0.2, the endpoint-weighted source with multiplier 4.26 gave normalized pair forces of 1.00050 and 1.00156 on two matched lattices. The inferred multiplier depends on packet normalization and speed, and the two highest-speed scaling predictions failed. The pair measurement therefore calibrates this setup without fixing a universal shift coupling.”

Review scope: experiment revision 2d93f02, including the plan, driver, scoring and recomputation scripts, committed trajectories and reused GC67 controls. I independently refitted the archived force histories and separated the two normalization changes. I did not rerun the simulations.
