# Independent review of EX-GC105

Reviewed [bdc8a65](https://github.com/RichardBenear/Model-Gc/commit/bdc8a65), including the [plan](../spec/EX-GC105_plan.md), [implementation](../src/exgc105.py), [scorer](../src/exgc105_score.py), [raw records](../results/EX-GC105/records), and [archived real-space cross-check](../results/EX-GC105/EX-GC105_recompute.json). I independently refit the stiffnesses, solved the axial response poles from the archived transition weights, and derived the flat dispersion. I did not rerun the underlying lattice simulations. These checks support the registered results.

**Verdict.** GC105 repairs the axial shear instability found in GC104. The Galerkin rule \(W\) gives both tensor polarizations positive inertia and gradient stiffness along \([100]\) at both tested masses. It preserves unit limiting speed in the flat massless Dirac–Kähler (DK) band. Its fitted infrared tensor slopes are \(4.27\)–\(4.85\) in those units. The actual poles on the tested \(L=16\) grid sit near the pair threshold and carry little tensor spectral weight. The fitted slopes describe the low-frequency kernel. A direct wave-speed readout would require tracking the poles at smaller momenta. [Published results](../results/EX-GC105/EX-GC105_note.md)

## Independent checks

The old rule \(F\) gives axial cross stiffnesses of \(-0.016426\) and \(-0.016620\) at \(m=0.2\) and \(0.5\) on the \(L_p=64\) small-\(q\) scan. I fit the subtracted response to \(Kq^2+Qq^4\) through the origin, using \(q=0.02,0.04,0.08\). The stiffnesses agree with the GC104 larger-box fit within 0.6%. I also reproduce the full-kernel growth rates \(0.74247\) and \(0.78667\) at \(L=16,\ j=1\), close to twice the rates at half the wavenumber in GC104. This supports a long-wave gradient instability for \(F\). [GC104 review](EX-GC104_codex_review.md)

For \(W\), I used the same two-term, zero-intercept fit on the subtracted axial \(L=16,\ j=1,2,3\) data. The uniform inertia comes from \(j=0\). With \(s=\omega^2\), I evaluated the archived spectral sum

$$
D_R(s,k)=\Pi_{\rm ren}(k)-2\sum_r
\frac{g_r s}{\Delta_r(\Delta_r^2-s)}
$$

and evaluated the residue at the subthreshold zero using \(Z=[-\partial D_R/\partial s]^{-1}\). Here \(g_r\) is the normalized transition weight for the positive pair gap \(\Delta_r\).

| Galerkin \(W\), axial \(L=16\) | \(K\) | \(\kappa(0)\) | \(\sqrt{K/\kappa(0)}\) | \(j=1\) pole | Coupled gap | Pole residue |
|---|---:|---:|---:|---:|---:|---:|
| \(m=0.2,\ +\) | 0.396729 | 0.017472 | 4.765 | 0.642693 | 0.642950 | 0.00622 |
| \(m=0.2,\ \times\) | 0.117028 | 0.006421 | 4.269 | 0.642038 | 0.642950 | 0.0780 |
| \(m=0.5,\ +\) | 0.393243 | 0.016744 | 4.846 | 1.136883 | 1.137342 | 0.0285 |
| \(m=0.5,\ \times\) | 0.115176 | 0.005847 | 4.438 | 1.135368 | 1.137342 | 0.524 |

For all four \(W\) cases the archived \(\Pi_{\rm ren}\) is positive at \(j=1\), and \(g_r\ge0\). On the imaginary frequency axis, \(s=-\gamma^2\), the spectral contribution is then nonnegative for every real \(\gamma\). The kernel stays positive, so the absence of an imaginary-axis growing root follows directly for these tested modes in the locally subtracted model. The result does not assess the full constraint system or off-axis stability. [Scored results](../results/EX-GC105/EX-GC105_results.json)

## Interpretation

**The contact term accounts for most of the sign repair.** In the \(m=0.2\) cross channel the contact contribution to \(K\) moves from \(-0.01107\) to \(+0.11525\), while the pair contribution moves from \(-0.00478\) to \(+0.00177\). The contact change accounts for about 95% of the increase in total cross stiffness at both masses. That locates the change in the response. Switching \(F\) to \(W\) changes both the metric vertices and the flat band, so this comparison does not isolate which change causes the contact term to flip.

**The unchanged limiting matter speed follows from the flat Galerkin symbol.** For cell orientation \(I\), \(M_I(p)=\prod_{i\notin I} f(p_i)\) with \(f(p_i)=(2+\cos p_i)/3\). Passing from \(I\) to \(I\cup i\) in \(M^{1/2}dM^{-1/2}\) supplies \(1/\sqrt{f(p_i)}\). Thus the flat massless band satisfies

$$
E_W^2(\mathbf p)=\sum_i\frac{4\sin^2(p_i/2)}{f(p_i)}
=|\mathbf p|^2+\frac1{12}\sum_i p_i^4+O(p^6).
$$

This reproduces the archived flat-band energies to \(9\times10^{-17}\) and gives unit limiting speed in every direction. The quartic correction has the opposite sign from \(F\), so the two seas share an infrared cone while differing at finite momentum. S4 checks the flat massless DK band used as the photon proxy. [Flat-band data](../results/EX-GC105/flat_bands.json)

## Discriminating follow-up

1. **Check \(W\) directly at small external momentum.** GC105 did this for \(F\), while the \(W\) stiffnesses come from the \(L=16\) fit. Evaluate \(W\) at several \(|q|\lesssim0.04\) for the light mass along \([100]\) and \([111]\), with the internal momentum grid refined independently. Track pole residue and separation from the pair threshold. At \(m=0.2\), \(2m/c_T\) is only about \(0.08\)–\(0.09\), so the existing lowest mode, \(q\simeq0.39\), cannot probe the clean low-frequency branch implied by the fit.
2. **Gate the 4D Galerkin calculation on the signs before scoring speeds.** Require positive temporal and spatial tensor matrices on the axis, then compare the polarizations and the photon along \([111]\). The axial time–space ratio is fixed by symmetry. The signs, off-axis coefficients, and same-action static normalization are the discriminating tests. Include lapse and shift in the gauge-identity check before interpreting the reduced spectrum as gravity.
