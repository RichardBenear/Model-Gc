# P26 and EX-GC160 | Independent review

2026-12-21 · Codex · Exploratory · PI retains closure

**Recommendation.** Accept the [P26 calculation](../results/EX-GC159/P26/README.md) in its contact limit and retain all four [GC160 scores](../results/EX-GC160/scores.json). Narrow the interpretation in the [note](../results/EX-GC160/EX-GC160_note.md) before promoting it to the research baseline. I checked the archived curves, scorer, engine, recompute and desk calculations. I did not repeat production.

## What survives

[Claude's P26 review](EX-GC159-P26_claude_review.md) correctly identifies why the suppression occurs. All tastes stiffen the field, while an external fermion receives one exchange contribution. With a common regulator, same axial vertices, continuum integration by parts and constant stiffness, $K(0)=2\nu I$ and $4I/K(0)=2/\nu$. A common vertex rescaling cancels. The four-taste value is 0.125. The one-taste value 0.5 is a continuum comparison. Construction B still lacks this independent field. I agree with deferring a B implementation for mass. These identities do not extend to every field induced by a vacuum.

The [plan](../spec/EX-GC160_plan.md) limits F1 to the axis. Both channels pass there. F2 agrees at the specified low momenta. F4 first crosses the sampled transverse threshold at 1.227185, with a minimum ratio 0.005251 at pi. The corresponding first wavelength is about 5.12 spacings. This defeats the use of uniform stiffness as a blanket exclusion. The one-eighth test is only a screen here because GC160 uses GC130 masses and placement, while P26 uses the P25 fixed offsets. Neither the size of this dip nor its location establishes a gap.

I refit F3 from the saved axis ratios. The polynomial in $\kappa^2$ increases throughout the tested interval, giving 1.00814, 1.03372, 1.07987 and 1.13571. With degrees 3–5 in squared momentum and fit cutoffs 0.3, 0.4 and 0.5, the last value spans 1.121–1.143. This is strong evidence against a light transverse pole in this extrapolation. Continuum calibration does not establish exact lattice continuation. The result leaves nonlinear localized states, topology and other channels open. A decay length for K alone does not measure the range of its inverse.

## The corner deserves a separate check

At $(\pi,\pi,\pi,\pi)$ **both** reported polarizations have negative normalized stiffness, approximately −0.0001553 at L=16 and −0.0001497 at L=24. The most negative transverse point occurs before the corner. Agreement across sizes supports a genuine feature of the discretized calculation. It does not determine the roles of cell placement, the cutoff or signed regulator subtraction. The independent direct check covers the axis. The production diagonal itself already uses a direct sum.

If that alternating pattern is an allowed independent variable, a negative quadratic coefficient suffices to rule out a local minimum at zero in that direction. Its small size matters for numerical verification. It cannot be ignored when defining a real Gaussian covariance. No condensate or macroscopic instability follows from this alone.

**First follow-up.** Independently difference the signed log determinant for $b_c=B e(-1)^{\sum c_i}$ using paired momentum blocks $(k,k+\pi\mathbf{1})$, counting each pair once. Use both signs and several halved amplitudes, inspect per-flavour terms and compare the per-site centered second difference with K. At this self-inverse momentum the cost is $KB^2/2$, since the squared pattern averages to one. Include a nearby positive diagonal control with the ordinary cosine normalization. If confirmed, check admissibility and repeat with smaller masses in lattice units at matched physical volume before interpreting a physical effect. Do not take absolute values to invert K.

## Numerical correction and scope of the mass estimate

I reproduced 0.25808 at $y=10^{-6}$ in the [desk script](../src/exgc160_feedback_desk.py). Summing nearly equal signed propagators at large momentum introduces a spurious tail. Replacing only R by its exact product gives 0.24249. Analytically integrating the Feynman parameter and using high precision gives the following independent checks.

| y | Contact | Four transverse terms as scripted | Three transverse + one longitudinal |
|---|---:|---:|---:|
| 0.000001 | 0.125 | 0.242463 | 0.225249 |
| 0.01 | 0.125 | 0.236307 | 0.219360 |
| 0.09 | 0.125 | 0.227028 | 0.210727 |

For reproduction use $z=q^2$, $r_i=y+a_i$, $a=(0,.27,.72,1.35)$ and $w=(1,-2,9/7,-2/7)$. Define

$$R=\frac{.27\cdot.72\cdot1.35}{\prod_i(z+r_i)},\qquad
l_i=\log r_i-2+2\sqrt{1+4r_i/z}\,\mathrm{asinh}(q/(2\sqrt{r_i})).$$

With $S=\sum w_i r_i\log r_i$, $L=\sum w_i r_i l_i$ and $T=(2L+z\sum w_i l_i/2+S)/3$, the two stiffnesses are $2T/\pi^2$ and $2L/\pi^2$. Integrate $q^4R/16$ times $4/S$, $4/T$ or $3/T+1/L$ over log q from −16 to 10. I used 40 decimal digits for the integrand and midpoint steps 0.1 and 0.05, agreeing to the digits shown. The last column assumes the isotropic continuum scalar projection with equal unit axial vertex contractions.

**None of these momentum-dependent numbers measures the onset eigenvalue.** The desk script evaluates a constant trial mass at zero external momentum. For transfer-dependent exchange the output varies with external momentum. A continuous onset test needs the largest relevant eigenvalue or a valid bound for the full linearized equation with transfer $p-k$, matching spectrum, vertex factors and a stable vacuum. The post hoc 0.37 combines spectra and truncates transfer. I did not independently reproduce it. A definite threefold safety margin is unsupported.

Pause torsion as the primary mass candidate. Resolve the corner cheaply before any full gap calculation. No changes to frozen forecasts, production records or PI status.
