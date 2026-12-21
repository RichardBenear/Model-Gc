# EX-GC159-P20 — Can the counted fermions generate mass?

2026-12-20 · EXPLORATORY · ChatGPT / Codex · one local worker

**Yes for an added interaction in a finite-cutoff model. The existing counting prescription has yet to supply that interaction or select the scale.** Starting with zero bare mass, the fermions favor a nonzero collective field above a calculable threshold. A light excitation resists acceleration and responds to a change of clock rate by nearly the same amount. Allowing the field to adjust lowers the cost of adding matter. Geometric ripples already cost action in the massless case. Generating mass reduces that cost slightly in the two examples checked.

[P19](../P19/README.md) · [P16 engine](../P16/check.py) · [Code](gap.py) · [Results](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## What was supplied

Use the flat spin-free [GC129](../../../src/exgc129.py) Whitney form operator in the orthonormal cell basis. With $N_f$ identical copies, add an attraction $-g(\sum_a\bar\psi_a\psi_a)^2/(2N_f)$ per cell. Equivalently integrate over a real variable $\sigma$ with cost $N_f\sigma^2/(2g)$ and mass insertion $\sigma\sum_a\bar\psi_a\psi_a$. Completing the square recovers the attraction. The added cost alone favors zero. The form parity $\Gamma=(-1)^{\rm degree}$ anticommutes with the massless operator. The transformation $\psi\to\Gamma\psi,\ \bar\psi\to-\bar\psi\Gamma,\ \sigma\to-\sigma$ preserves the action and forbids a bare mass. Locality in the orthonormal basis is a choice.

This uses the [discrete chiral auxiliary-field idea](https://arxiv.org/abs/hep-th/9507131) in a different dimension and lattice model. We assume an infinite flat lattice, leading large-flavor saddle, unit spacing and an unsigned fermion determinant with the lattice as cutoff. No Higgs potential, target mass, Einstein equation, entropy extremum or gravitational constant enters. The switch from P19's Wilson probe allows exact form parity. No finite-flavor phase transition or real-time particle spectrum has been established.

## Flat test and stability

Write $d(p)=6(1-\cos p)/(2+\cos p)$, $D=\sum_{\mu=1}^4 d(p_\mu)$ and average over the Brillouin zone. The 16 form components give eight conjugate pairs. Per cell per copy,

$$V(m)-V(0)=m^2/(2g)-8\langle\log(1+m^2/D)\rangle,\qquad m=|\sigma|.$$

The nonzero solution obeys $1/g=16\langle1/(D+m^2)\rangle$. The right side decreases strictly from $1/g_c$ to zero. Thus the minimum stays at zero up to $g_c$, then splits into two degenerate signs. The threshold is **0.71691619**. Replacing $d$ by $2(1-\cos p)$ gives **0.40339916**. At the same bare $g=0.5$ the two models even disagree about whether mass forms. A common low-momentum dispersion cannot fix that scale.

At the broken saddle the quadratic kernel for a real field perturbation is

$$H(q)=8\left\langle\frac{4m^2+\sum_\mu |b_\mu(p+q)-b_\mu(p)|^2}{(D(p)+m^2)(D(p+q)+m^2)}\right\rangle>0,\qquad b_\mu=(e^{ip_\mu}-1)/\sqrt{(2+\cos p_\mu)/3}.$$

Indeed the two propagators in the determinant variation give numerator $16(m^2-\mathrm{Re}\,b^*b')$. Combining with $1/g$ from the gap equation and shifting the integration variable gives the displayed square. This excludes infinitesimal instabilities in this scalar channel at every momentum. It leaves other channels and distant minima open.

## What that mass does

| $g/g_c$ | Gap parameter | Rest energy | Kinetic mass | Clock derivative |
|---|---:|---:|---:|---:|
| 0.90 or 1 | 0 | 0 | — | — |
| 1.001 | 0.040550 | 0.040553 | 0.040542 | 0.040559 |
| 1.01 | 0.154601 | 0.154755 | 0.154138 | 0.155065 |
| 1.10 | 0.648068 | 0.659972 | 0.613160 | 0.684963 |
| 1.50 | 1.847999 | 2.284956 | 0.902359 | 3.784656 |
| 2 | 2.858927 | — | — | — |

Continue the fourth momentum to $iE$. For a uniform volume-preserving deformation with lapse $N=e^{3v}$, set $r=N^2(m^2+e^{2v}d(p))$. The low pole satisfies $\cosh E=(6+2r)/(6-r)$ for $r<6$. Above that range the positive real branch is unavailable. At rest and unit lapse $M_{\rm kin}=(6-m^2)^2\sinh E/36$ from the momentum curvature and $Q=\partial_{\ln N} E=m^2/M_{\rm kin}$. Re-solving the gap gives zero first derivative of the vacuum mass at isotropy by axis permutation symmetry. Separate finite differences verify the formulas. All three approach $m$ for small $m$. This agreement is a consequence of the shared low-momentum operator. The clock derivative measures sensitivity to prescribed geometry. It gives no field equation for how much curvature a source produces.

### Including the energy of collective readjustment

As a uniform source diagnostic add $\rho E(m,v,p)$ to the per-copy vacuum potential at fixed coordinate weight $\rho=10^{-5}$. Follow the nearby positive local minimum, subtract the unloaded minimum at the same geometry, and divide by $\rho$. The code integrates the vacuum derivative between the two saddles by Simpson's rule and repeats the operation for clock and momentum shifts. This is a weak external occupation weight, without Fermi filling or a localized bound state.

| $g/g_c$ | Adjusted gap | Total energy per weight | Inertia | Clock derivative | Energy saved per weight |
|---|---:|---:|---:|---:|---:|
| 1.001 | 0.035709 | 0.038281 | 0.035703 | 0.035712 | 0.002272 |
| 1.01 | 0.154160 | 0.154535 | 0.153702 | 0.154619 | 0.000221 |
| 1.10 | 0.648009 | 0.659941 | 0.613111 | 0.684892 | 0.000031 |

At 1.001 the energy saved is 5.60% of the original rest energy. The low curvature of the potential makes this case especially sensitive. The leading saving $\rho(\partial_m E)^2/[2H(0)]$ predicts 0.002038 here, with better agreement farther from threshold. The clock variation includes spatial strain at fixed volume. The total energy per weight and clock response differ appreciably near threshold. An independent pressure calculation would be needed to interpret that difference. All three clock derivatives remain positive. [P18's mean stress problem](../P18/README.md) is still open.

## Geometry and the subtraction problem

Use P16's periodic $v_j=b\cos(2\pi j/n)$ metric with the flat gap held fixed. Subtract the mean of the corresponding uniform determinants at each local shape. Report the difference per cell divided by $b^2[2\sin(\pi/n)]^2/4$. This diagnostic removes the uniform shape cost. The auxiliary cost at fixed field cancels. It does not measure the fully relaxed metric Hessian.

| Period | Massless with connection | Change at 0.04055 | Change at 0.15460 | Change at 0.64807 |
|---|---:|---:|---:|---:|
| 8 | 15.74776 | −0.00143 | −0.02286 | −0.43467 |
| 16 | 16.74101 | −0.00167 | −0.02702 | −0.46767 |

These are paired differences at transverse order 20 and amplitude 0.005. All signs persist at amplitude 0.01, at order 12 with amplitude 0.01, and without the connection. For the smallest gap the order change shifts the paired differences by less than 0.00010 even though the absolute costs move more than the signal. Only two periods were sampled. This is an unsigned, cutoff-sensitive response and cannot be identified with Newton's constant.

**The key restriction.** With the [P19 signed design A scaling](../P19/README.md), each nonzero mode's action increases with the common mass scale. Adding the positive quadratic cost then leaves the minimum at zero. Subtracting the uniform reference at the same field everywhere would also erase the very uniform determinant contribution that drives this solution. P20 uses the raw unsigned potential for the gap and a subtraction only to diagnose ripples. These two measurements do not yet define one consistent regulated CVM action.

**Next decision.** First derive the interaction between two long-wavelength fermion disturbances from the existing geometric fluctuations. Project that interaction onto the scalar channel, checking its sign, range and strength with the same subtraction used for geometry. A momentum-dependent interaction requires a linearized gap eigenvalue test rather than direct comparison to the contact threshold. If no attractive instability survives, the extra attraction remains a separate assumption. Defer larger ripple runs.

## Reproduction

Run **python results/EX-GC159/P20/gap.py** from the repo with **src** on PYTHONPATH. NumPy 2.2.4 and SciPy 1.16.1. The fourth angle was integrated analytically, the other three by Gauss–Legendre quadrature with $p=\pi t^2$. Orders 40 to 64 changed both thresholds by less than one part in a billion. Ripple quadrature uses reflected midpoint momenta mapped by $u-0.9\sin u$ to avoid the massless zero mode. JSON ripple rows are connection on and off, columns in table mass order. Final numerical pass 10.05 process seconds plus 5.44 for the preliminary flat pass, within the logged 0.10 local core-hour cap. No cloud runs or prior rescoring. PI closure open.
