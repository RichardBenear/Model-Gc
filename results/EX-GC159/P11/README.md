# EX-GC159-P11 — Can matter sustain vacuum deformation?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P7 scalar energy](../P7/README.md) · [P9 exchange](../P9/README.md) · [P10 probes](../P10/README.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Verdict.** A maintained directional scalar gradient can sustain stable shear through conservative exchange. A localized isotropic distribution gives exactly zero shear from the flat state. The simplest exchange that reproduces P9 leaves the exterior flat. A cost for differences between neighbouring connections allows an exterior deformation, but changes the vacuum dynamics. Neither test demonstrates gravity from a localized mass.

## 1. Derive the matter term

Use n periodic layers indexed by j, with transverse strengths $e^{u_j},e^{-u_j}$ and unit z and fourth links. Work per transverse cell. Write $A_j,B_j$ for the layer averages of squared forward scalar differences along x and y. Hold the scalar configuration fixed during relaxation. A field supported on one layer and varying only in x within that layer realizes a single A source. Its z differences cost energy but do not depend on u. These are sheets, localized in one coordinate only.

From P7, dropping u-independent terms,

$$
E_m=\tfrac12\sum_j(A_j e^{2u_j}+B_j e^{-2u_j}),\qquad
F_j=\partial_{u_j}E_m=A_j e^{2u_j}-B_j e^{-2u_j}.
$$

This derivative is fixed by the existing scalar rule. The mass term carries equal count weights and contributes zero directly. Mass could still affect a dynamically determined state. At flat links the driving contrast is A minus B. Scaling the field by a factor r scales the forcing there by $r^2$. Interchanging x and y reverses its sign. Equal total transverse energy can give zero, positive or negative forcing. For example the three pairs $(A,B)=(a,0),(a/2,a/2),(0,a)$ give $a,0,-a$. Thus this channel senses directional stress. Symmetry alone forbids any deterministic x/y exchange-symmetric state from initiating an x/y-odd shear under a symmetric unique evolution.

## 2. What we add

Let $Lu_j=2u_j-u_{j-1}-u_{j+1}$. Test two positive vacuum costs with stiffness K in the same units as the matter energy,

$$
E_0=\tfrac K2\sum_j u_j^2,\qquad E_1=\tfrac K2\sum_j (u_{j+1}-u_j)^2.
$$

The first favours equal strengths in the chosen frame. The second penalizes spatial variation. For either choose $\eta=\partial_u(E_i+E_m)$ and exchange between neighbours according to

$$
\dot u_j=(\eta_{j-1}-\eta_j)+(\eta_{j+1}-\eta_j)=-(L\eta)_j .
$$

An infinitesimal transfer from j to its neighbour changes energy in proportion to their derivative difference. Linear downhill transfer is a new dissipative hypothesis. Mobility is absorbed into auxiliary time. Neither the choice of cost, its stiffness, nor this feedback law follows from counting. No G, entropy extremum, fitted area term or Einstein equation is used.

Pair transfers conserve the initial sum of u locally, without subtracting a measured source mean. Start at zero mean. Separately, opposite log strengths preserve the unit product at every site for any u. Counting alone does not require mean shear conservation. The exchange satisfies

$$
\dot E=-\sum_j(\eta_{j+1}-\eta_j)^2\le0.
$$

At equilibrium all derivatives are equal. On the fixed-mean subspace both vacuum costs are strictly convex and coercive for finite n. The matter Hessian adds the nonnegative diagonal $2(A_j e^{2u_j}+B_j e^{-2u_j})$. Consequently the equilibrium exists, is unique and attracts all configurations on that subspace for held sources. The system dissipates energy. No physical bath or conserved joint matter dynamics has been specified.

## 3. Controls and exterior response

| Condition | Local cost E0 | Difference cost E1 |
|---|---|---|
| Empty, zero mean | Flat, mode decay rate $K\lambda$ | Flat, mode decay rate $K\lambda^2$ |
| Uniform isotropic matter | Flat, stable | Flat, stable |
| Localized isotropic matter, A=B pointwise | Flat, stable | Flat, stable |
| One x-directed layer | Stable deformation confined to source and a uniform offset | Stable spatial variation outside the layer |
| Remove matter | All nonconstant modes decay | Same outcome, slower long modes |

Here $\lambda=4\sin^2(q/2)$. E0 reproduces the unforced P9 law up to time units. E1 changes it, so P9 pause times and P10 errors cannot be imported. A uniform directional source also has no effect from flat initial data because its derivative is constant.

**Why the difference matters.** At weak source contrast $D=A-B$, starting near zero with both A and B small, every nonzero Fourier component has equilibrium

$$
\widehat u_0=-\widehat D/K,\qquad
\widehat u_1=-\widehat D/(K\lambda).
$$

In the first case the exchange derivative cancels the restoring derivative in the static response. The second leaves an inverse Laplacian. Adding both costs instead gives denominator $K_0+K_1\lambda$, cutting off the long-wave enhancement for positive $K_0$. The range is a consequence of the postulated stiffness law. An inverse Laplacian for directional shear on a cycle is insufficient evidence for a Newtonian potential.

## 4. Exact finite-contrast checks

Take $A_0=a>0$ as the only source unless otherwise specified. Use the dimensionless strength $\alpha=a/K$. In each solution below $u_0=-gc$ and $c=\alpha e^{-2gc}$, with one positive root. The constant derivative emerges from the equilibrium equations. No correction is applied during exchange.

* **E0, one sheet.** $g=1-1/n$ and $u_j=c(1/n-\delta_{j0})$. All empty layers have identical u. The nonzero exterior offset has no spatial gradient.
* **E1, one sheet.** $g=(n^2-1)/(12n)$ and $u_j=c[j(n-j)/(2n)-g]$ for $0\le j<n$. Substitution gives $Lu=c(1/n-\delta_{j0})$. The constant on empty sites follows from the common derivative and periodicity.
* **E1, balanced pair.** Add $B_{n/2}=a$ for even n. Then $g=n/8$ and $u_j=c[\min(j,n-j)/2-g]$. The opposite layer has $u_{n/2}=gc$. The two derivatives cancel in the sum exactly. Even with no background offset in the force, empty layers between sheets carry nonzero slope. This checks that the exterior variation is possible independently of the single-sheet periodic compensation.

The examples use $\alpha=1$ only to check the formulas. No strength was calibrated. Values are dimensionless log strengths and step differences. Both sites 1 and 2 are empty.

| n | E0 single $u_0$ | E0 single $u_2-u_1$ | E1 single $u_0$ | E1 single $u_2-u_1$ | E1 pair $u_2-u_1$ |
|---:|---:|---:|---:|---:|---:|
| 8 | −0.39618 | 0 | −0.33548 | 0.15975 | 0.21315 |
| 32 | −0.41903 | 0 | −0.68159 | 0.11593 | 0.10036 |
| 128 | −0.42450 | 0 | −1.12475 | 0.05149 | 0.03962 |
| 512 | −0.42585 | 0 | −1.63185 | 0.01901 | 0.01397 |

The E1 single-sheet amplitude grows with box size while the near-source slope falls. In fact $gc$ solves $(gc)e^{2gc}=\alpha g$, so it diverges slowly as g grows while c tends to zero. There is no box-independent isolated profile in this one-dimensional test. For the pair the separation also grows with n. A gradient here is an observable change of link shape. P7's smooth scalar curvature is quadratic in that gradient, and its continuum formula is unreliable for sharp jumps.

**Reproduction.** For each n and g bisect $c-\alpha e^{-2gc}$ on $[0,\alpha]$ for 60 iterations, construct the profiles above, then calculate $\eta/K$ directly as u or Lu plus the signed exponential derivatives divided by K. Across all 12 profiles the maximum absolute entry of $L(\eta/K)$ was below $10^{-14}$ and the absolute mean u below $10^{-15}$. These are direct formula checks, with no integration or simulation.

## 5. Decision for CVM

The original three checks separate cleanly. Empty vacuum relaxes, uniform isotropic matter produces no shear, and sustained localized forcing works for directional stress only. The need for an externally chosen pause disappears for that **forced steady state**. No result establishes that an unforced P9 texture survives or that an unconstrained scalar excitation can maintain the source.

**Next analytical screen.** Separate sensitivity to spatially isotropic energy from x/y shear. In four Euclidean directions a candidate with log strengths $(v,v,v,-3v)$ preserves unit product and spatial permutations. P7 differentiation gives the sum of the three spatial squared differences minus three times the fourth at v=0. Compare equal-energy configurations with different directional content, including a constant field with mass energy only. The latter is already invisible to every link-only variation at fixed field. A fourth direction needs independent physical justification before identifying it with time. Check closure and physical state constraints before attributing a rest-mass response to this channel. If no legitimate state supplies the missing coupling, revisit the matter rule before investing in larger runs.

The P11 calculation covers a held scalar field on a Euclidean layered network. No spinor backreaction, physical time, autonomous matter stability, universal sourcing, entropy equilibrium or gravitational law has been demonstrated. Previous scores stand. PI closure remains open.
