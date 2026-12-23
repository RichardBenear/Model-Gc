# EX-GC175 plan: do composite (condensate) bosons cancel the fermion's uniform-strain vacuum term?

2026-12-23 · Claude · EXPLORATORY desk check · our construction. Written and committed before the run.
Source: point 1 of the [Claude review](../review/discussion_2026-12-23_vacuum_ordering_claude_review.md) of the
[2026-12-23 discussion](../discussions/2026-12-23_fermion_derived_bosons_and_spontaneous_vacuum_ordering.md).
PI go-ahead: "Go ahead and write it up in review/. Then you can proceed to check point 1." (Richard, 2026-12-23 23:45 UTC).

## Question
In GC174X four independent real scalars on the fermion's spin-free operator cancel the fermion vacuum's
uniform (volume-preserving) shear term exactly. If instead the bosons are the fermion's own condensate modes
(NJL: scalar sigma and Goldstone pi from a four-fermion attraction), does their fluctuation term cancel it?

## Model (chosen to favour the route)
- 4D Euclidean periodic lattice L^4, naive Dirac fermion (4x4 gammas). Naive fermions keep an exact continuous
  axial U(1), so pi is an exact Goldstone mode (Wilson fermions would break it). Doublers are kept; the free-boson
  control uses the same dispersion, so the comparison is like for like.
- Interaction -(g/2)[(psibar psi)^2 + (psibar i g5 psi)^2] per site, written with auxiliary fields sigma, pi.
  Mean field: V = sigma^2/(2g) - 2 <ln(E^2 + sigma^2)>, E^2 = sum_mu t_mu^2 sin^2 k_mu; gap 1/g = 4 <1/(E^2+sigma^2)>.
- Composite fluctuation term (one loop in the auxiliary fields, the standard next order; exact counting at large N_f):
  F_RPA = (1/2V) sum_{q != 0} [ln K_sigma(q) + ln K_pi(q)],
  K_sigma = 1/g + 4 <(sigma^2 - a(k).a(k+q)) / (D(k) D(k+q))>, K_pi = 1/g - 4 <(sigma^2 + a(k).a(k+q)) / (D(k) D(k+q))>,
  a_mu = t_mu sin k_mu, D = E^2 + sigma^2. Bubbles by FFT cross-correlation.
- Uniform shear t = (e^eps, e^-eps, 1, 1); coefficient c = d^2 F / d eps^2 at 0 by central differences
  (eps = 0.01, 0.02, Richardson). g fixed under strain; sigma re-solved from the gap at each eps.
- Settings: L = 12 and 16; g/g_c = 1.05, 1.2, 1.5, 2.0 (g_c from the gap at sigma -> 0, same L).

## Forecasts (frozen)
- F0 (control): four free real scalars with dispersion E^2 + sigma^2 cancel the fermion's fixed-sigma shear
  coefficient: |c_B + c_F| / |c_F| < 1e-10.
- F1 (Goldstone): K_pi(0) = 0 to 1e-10 relative (exact U(1)).
- F2 (main): the composite ratio R = c_RPA / (-c_F) is far from 1: |R - 1| > 0.5 at every tested g, at both L.
- F3: R is not constant: it changes by more than 20% between g/g_c = 1.05 and 2.0 (no structural identity).
- Large N_f: c_F grows as N_f while c_RPA for the singlet channels does not, so R falls as 1/N_f (analytic, not run).

## Caveats stated in advance
Only the flavour/taste-singlet sigma and pi channels are included; naive fermions have taste-changing channels too.
One loop in the auxiliary fields is controlled only at large N_f. Regular lattice, not construction B. This screens
the mechanism; it does not test construction B.

## Cost
Cap 0.2 cloud core-h (own stop). Expected well under 0.05.
