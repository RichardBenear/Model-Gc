# EX-GC159-P8 — Shared transport before matter propagation

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P7 construction](../P7/README.md) · [Plan](../../../spec/EX-GC159P_plan.md) · [Prior entry](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** Keep reciprocal averaging as a candidate when two length scales are well separated. Reject a fixed four-step average as a universal solution. Two independently defined fields recover the same leading geometry and the counted volume on the two- and four-layer tests, including unequal populations and rotated transverse axes. Eight layers suffice to defeat the same rule. The obstruction extends to any fixed finite averaging range within the class below.

## 1. What changes physically

Retain P7's equal event weights, commuting neighbour maps, common frame, periodic closure tests and Euclidean probes. Each event contributes one unit of four-volume. The new hypothesis is that neighbouring relations jointly set the amplitudes that matter uses. Apply the operation once to the raw relations, before constructing either matter operator. No matter field, wave number or measured response enters the operation.

For positive strengths a and b imagine an equal-count combination M. Assume symmetry, common rescaling M(ca,cb)=cM(a,b) and reversal M(1/a,1/b)=1/M(a,b). Then

$$
1/M(a,b)=M(b,a)/(ab)=M(a,b)/(ab),
$$

so positivity forces $M(a,b)=\sqrt{ab}$. Recursively combining equal-sized groups gives the exponential of the mean log for powers of two. Unequal group sizes require weighting the logs by event count to reproduce this result when regrouping. Reversal is an added physical hypothesis motivated by reciprocal x and y deformations. Counting alone gives no such law.

**Specific range.** Use a four-event running mean of logs along z and its backward counterpart in succession. This is the shortest uniform box covering both proposed periods an integer number of times. The second pass removes the directional offset. It counts overlapping paths with multiplicity. The choice is deliberate, so passing those periods is a design check. For $s_z=\log t_x(z)=-\log t_y(z)$ define

$$
u_z=\frac{s_{z-3}+2s_{z-2}+3s_{z-1}+4s_z+3s_{z+1}+2s_{z+2}+s_{z+3}}{16},
\qquad T_x=e^{u_z},\quad T_y=e^{-u_z},\quad T_z=T_w=1.
$$

Equivalently apply the same separable operation along all four neighbour maps to each log strength. The other passes act as identities on this family. This makes the rule covariant under permutations and reversals of the supplied axes. It uses step counts only. Each direction is constant along its own links, so the scalar kills constants, the spinor forward and backward amplitudes cancel on constants, and the positive Wilson term kills constants. The pointwise product remains one because the sum of logs was zero. A uniform product error would survive. No determinant division, mass adjustment or calibration by species is used.

## 2. Independent propagation test

Use P7's scalar edge energy with $T_a^2$ and its massless spinor with $T_a$ in the antisymmetric difference and Wilson term. Take momenta to zero at fixed finite period. The z constant mode is isolated from the other layer modes by the periodic Laplacian for the scalar and by the Wilson difference operator for the spinor. The scalar transverse perturbation starts at second order and the spinor at first order. Projecting at those orders gives

$$
Q_s=\mathrm{diag}(\langle e^{2u}\rangle,\langle e^{-2u}\rangle,1,1),\qquad
Q_f=\mathrm{diag}(\langle e^u\rangle^2,\langle e^{-u}\rangle^2,1,1).
$$

Here brackets average the layers in one period. The z and w first derivatives of the spinor preserve the constant subspace, and the gamma anticommutation removes mixed terms. The volume per event is $v=1/\sqrt{\det Q}$ in common step units. For **any** nonconstant residual u, the x coefficient difference is $\mathrm{Var}(e^u)>0$, and Cauchy-Schwarz gives both volumes strictly below one. This supplies a sharp pass condition for this family.

Write A for $s=+a$ and B for $s=-a$. One forward pass through any complete period dividing four produces the same mean at every start. The backward pass preserves it.

| Raw pattern | Resulting u | Scalar and spinor leading $(Q_{xx},Q_{yy})$ | Both volumes |
|---|---|---|---|
| All A | a | $(e^{2a},e^{-2a})$ | 1 |
| AB, ABAB or AABB | 0 | $(1,1)$ | 1 |
| AAAB, any shift | $a/2$ | $(e^a,e^{-a})$ | 1 |
| Any four log strengths | $\bar s$ | $(e^{2\bar s},e^{-2\bar s})$ | 1 |

These identities hold at every finite contrast including zero. With $a=\log 2$, AAAB keeps a directional difference of 2 versus 1/2. AB gives unit coefficients for both fields. In contrast, actually propagating through the raw AB links gives 17/8 and 25/16 in x, with volumes 8/17 and 16/25 as in P7. **This changes the microscopic law.** Taking the long-wave limit of the old law cannot give the new answer.

## 3. Rotation beyond relabelling

A rotation mixing the x and y axes requires richer relation data than P7's diagonal amplitudes. Allow a symmetric positive transverse frame matrix E of determinant one on each layer. Use the same kernel on the entries of the symmetric matrix log and exponentiate. This is an extra matrix extension, not uniquely fixed by the two-number argument. A common orthogonal change of transverse frame conjugates the result. Trace zero of each log preserves determinant one even when the input matrices do not commute.

For a concrete discrete realization use the transverse forward difference pair D and scalar energy $\|EDf\|^2/2$ summed over sites, plus the unchanged z and w energies. Use $\sum_{b,j=x,y}\gamma_b E_{bj}\nabla_j^{\rm central}$ for the spinor transverse derivative and positive Wilson link weights $E_{jj}$ in these directions. Keep z and w as before. These prescriptions reduce to the diagonal rules, preserve constant fields, and give $E^T E$ for both leading transverse symbols when the filtered E is constant. The Wilson weights affect higher orders. Full lattice rotation symmetry at finite momentum is not assumed.

Take alternating raw frames with logs $aZ$ and $aX$, where $Z=\mathrm{diag}(1,-1)$ and X exchanges the two axes. This rotates the principal axes by 45 degrees between layers. The logs do not commute for nonzero a. The filtered frame is $\exp[a(Z+X)/2]$ everywhere. Both fields therefore give

$$
Q_\perp=\exp[a(Z+X)]=\cosh(\sqrt2 a)I+
\frac{\sinh(\sqrt2 a)}{\sqrt2}(Z+X).
$$

Since $(Z+X)^2=2I$, the eigenvalues are $e^{\pm\sqrt2 a}$ and the volume is one. A nonzero off-diagonal response survives. This tests physical changes of anisotropy in a shared frame. Comparing independent local frames without a prescribed identification still needs a connection.

## 4. Smooth curvature and the failure at longer periods

For a width L forward box followed by its reverse, the amplitude transmitted by a log-strength Fourier mode of step frequency q is

$$
H_L(q)=\left[\frac{\sin(Lq/2)}{L\sin(q/2)}\right]^2
=1-\frac{L^2-1}{12}q^2+O((Lq)^4).
$$

This follows by multiplying a finite geometric sum by its conjugate and dividing by $L^2$. For L=4 a slow envelope $b\cos(qz)$ superposed on any period-four texture survives with amplitude $bH_4(q)$ plus the texture's constant mean. In the smooth P7 readout $R=-2(u')^2$, the curvature relative to that of the envelope is multiplied by $H_4(q)^2$ wherever the original curvature is nonzero. Thus slow curvature survives to leading order. This is a **local** geometry for wavelengths long compared with the texture and short compared with the envelope. Probing across many envelope cycles would average that geometry again.

**Failure control.** AAAABBBB gives the cyclic list

$$
u/a=(1/4,1/2,1/2,1/4,-1/4,-1/2,-1/2,-1/4).
$$

Hence $Q_{s,xx}=[\cosh(a/2)+\cosh(a)]/2$ and $Q_{f,xx}=[(\cosh(a/4)+\cosh(a/2))/2]^2$. The y coefficients equal the x coefficients by sign symmetry. Each volume is the reciprocal of its x coefficient. At $a=\log 2$ the figures are given below.

| Pattern and rule | Scalar x | Spinor x | Scalar volume | Spinor volume |
|---|---:|---:|---:|---:|
| AB raw | 2.12500 | 1.56250 | 0.47059 | 0.64000 |
| AB filtered | 1 | 1 | 1 | 1 |
| AAAABBBB filtered | 1.15533 | 1.07715 | 0.86555 | 0.92838 |

**Range obstruction.** Any fixed finite stencil preserving constant inputs leaves the interiors of sufficiently thick A and B slabs distinct. If the output still consists of reciprocal transverse strengths with unit z and w and the same P7 propagation laws, the variance test forces failure at wavelengths much longer than the slab period. This also holds for nonlinear local averaging in this class. It does not rule out other propagation operators, internal relaxation modes or a dynamical connection.

## 5. What would make the mechanism predictive?

There is a conditional limit that avoids knowing the exact period. A bounded zero-mean texture of period p and maximum absolute log strength C contributes at most $Cp/L$ after a box average, since only an incomplete period remains. The reverse average cannot increase this bound. For a smooth envelope with bounded second derivative M, symmetry and the kernel variance $(L^2-1)/6$ bound its change by $M(L^2-1)/12$. Thus both errors vanish if $p/L\to0$ and $ML^2\to0$ for bounded C. For a pure periodic residual bounded by $\epsilon=Cp/L$, the x coefficient gap is bounded by $e^{2\bar s}\sinh^2\epsilon$ from the range of the exponential. The volumes approach one. These are bounds on coefficients in the specified ordered limits, with no general disordered-network or curvature-convergence claim.

**Next test.** Ask whether an internal relaxation process on relations can set a range without reading the pattern period or probe wavelength. A possible starting point is nearest-neighbour exchange of log strengths with equal and opposite increments. Check conservation of the log sum, preservation of reciprocal links, survival of slow curvature, and whether any intrinsic stopping time exists. Unrestricted diffusion on a connected finite periodic graph eventually flattens every nonconstant mode. Choosing a time by hand merely replaces the free range. Require the same dynamics and parameters across patterns, including a long slab and overlapping scales. Reject a rule that only succeeds when the observer picks the range.

The three starting principles have not selected a range, a common frame, reciprocal anisotropy or matter feedback. This screen establishes no uniform vacuum cancellation, physical entropy, gravitational dynamics or Jacobson stationarity. No Einstein equation, entropy extremum, G or fitted area coefficient entered. No simulation ran, no prior result was rescored and closure remains with the PI.
