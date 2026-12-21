# EX-GC159-P15 — Reconnecting the occupied mode to the induced vacuum

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P14 question](../P14/README.md) · [Arithmetic](determinant.js) · [Controls](controls.csv) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** The earlier vacuum gives positive long-wave stiffness in the restricted P12 channel after the prescribed shape subtraction. The full static kernel has a saddle. In a minimal spatial control the nonlinear vacuum **lowers** the energy of a sharp defect and a short ramp at depth 0.7 in the long-time limit. This removes the basis for assuming a stabilizing positive cost at every scale. It does not establish collapse or rule out a finite core in the full model.

## 1. Match the deformation before comparing stiffness

[P12](../P12/README.md) uses inverse lengths $(e^v,e^v,e^v,e^{-3v})$. Thus the log metric is diagonal $(-2v,-2v,-2v,6v)$. In [GC127 scorer](../../../src/exgc127_score.py) coordinates (tt, nn, normalized transverse pair), use $d=(6,-2,-2\sqrt2)$ per unit v. This is exactly GC129's CI direction with amplitude $6v$. It is **not** the freely responding GC127 solution, where the normal spatial component also adjusts.

Direct contractions of the [GC127 archive](../../EX-GC127/EX-GC127_results.json) at $q=0.005$, $\hat q^2=4\sin^2(q/2)$, in the scorer's quadratic convention give

| Quantity | Value |
|---|---:|
| $d^T K_{\rm raw}d$ | −0.00002050042738 |
| $d^T K_{\rm LNO}d$ per unit $\hat q^2$ | +0.003015622273 |
| Subtracted response at this q | +0.00000007539040 |
| Continuum control $40F_0$ | +0.003010764520 |

LNO means local normal ordering by cell shape. The projected subtracted result is 0.16% above the control. This is a check at one mode. The P12 illustrative K of 0.25 was not inferred from the vacuum. Do not add that cost on top of the determinant.

The other trace-free direction $u=(0,-\sqrt2,1)$ has $u^T K_{\rm LNO}u=-0.00007429130$. The opposite signs prove that the two-variable static form is indefinite, as anticipated by the [GC127 plan](../../../spec/EX-GC127_plan.md). Solving the u stationarity condition first changes the d coefficient to $d^TKd-(d^TKu)^2/(u^TKu)=0.00544348$. A descent in both variables would not implement this condition.

**Independent archive context.** [GC129](../../EX-GC129/EX-GC129_results.json) at CI amplitude 0.05 reports raw −1.373e−8 and subtracted +2.090e−9 per site. Its large-amplitude static runs were CN and NI, not CI. [GC134](../../EX-GC134/EX-GC134_results.json) estimates CI/tensor = 0.55977 against linear 0.56082. The [registered limitations](../../EX-GC134/EX-GC134_note.md) remain. GC127 used half-scale masses, while GC129 and the control below use full scale. No interchange of absolute stiffnesses across those settings is assumed.

## 2. Nonlinear determinant and a general limit

Use the [GC129 operator](../../../src/exgc129.py), [Whitney construction](../../../src/exgc127s2.py) and [GC118 design A](../../../src/exgc118.py). The 16-component anti-Hermitian operator is $A=S d_{\rm ext}S^{-1}-\mathrm{adjoint}+V_R$, with $S=M^{1/2}$ for the Whitney matrix. The exterior derivative here is unrelated to the vector d above. Use $m_i=0.1i$, $i=1,\ldots,6$ and weights $(55,55,55,-594,610,-181)/55$. The first three are physical and the others are signed Pauli–Villars partners. For eigenvalues of $iA$ write $x=(\lambda/0.1)^2$. The contribution per eigenvalue to the negative weighted log determinant is

$$
P(x)=-\tfrac12\sum_i w_i\log(x+i^2),\qquad
P'(x)=-\frac{29604960+14275800x+1302840x^2}{110\prod_{i=1}^6(x+i^2)} .
$$

The derivative follows by putting the six fractions over one denominator. Thus $0\le P(x)\le P(0)=1.22660758$ with zero limit at infinity. The leading common logarithm cancels. Making some eigenvalues enormous does not create an unlimited positive penalty. The sign of a **difference** depends on the entire spectrum.

This bound holds for arbitrary finite defect depths and ramp widths. For V spatial sites, per unit fourth step, the absolute difference between the vacuum and either flat or averaged uniform references is at most $16V P(0)$. It is a loose fixed-box bound, not a uniform refinement estimate. A bounded positive difference could still stabilize a state. P14's local-cost proof cannot simply be applied to this nonlocal spectrum.

## 3. A finite determinant control that can be evaluated directly

Use a periodic $2^3$ spatial box and Fourier transform along the fourth direction. Extend the diagonal Whitney cell assembly to the three spatial axes by tensor products. On two sites the forward and backward neighbours coincide, so every centred difference entering GC129's spin connection vanishes. **This is the main limitation.** The result is an exact small-box control of that stencil, not a production rerun or a resolved spin-connection calculation.

The fourth derivative after whitening and rephasing has magnitude $t=2\sin(p/2)/\sqrt{(2+\cos p)/3}$ for $0\le p\le\pi$. For orientation mask a, the diagonal cell factor is $\exp[(2|a_{\rm spatial}|-6a_4)v]$. Unspanned spatial directions use local Whitney weights 1/3 on equal ends and 1/6 on opposite ends. Spanned directions use the edge itself. Congruence by S reduces each determinant to

$$
\log|\det(mM+Md_{\rm ext}-d_{\rm ext}^TM)|-\log\det M .
$$

The last term cancels in the weighted sum. The code evaluates real 128 by 128 blocks and compares uniform cases against the momentum formula with spatial squared momenta 0 or 12 per direction. Checks at three uniform strains and three temporal frequencies agree within $10^{-8}$. Reversing the defect location and temporal sign changed three test blocks by less than $10^{-11}$.

For distance j from the origin, compare the mean-zero profiles

* **Site** with $v_0=-b$ and $v_{j>0}=b/7$.
* **Ramp** with $v_j=b(2j/3-1)$ for j from 0 to 3. This spans the box and has a positive opposite peak. It is not P14's asymptotically wide ramp.

Raw subtracts the flat determinant. LNO subtracts the mean of eight uniform-box determinants, one at each cell's shape, as in GC129. All table energies are totals for eight spatial sites per fourth step. Use a single P12 occupied scalar with $\mu=1$, unit multiplicity, on the same profile. The scalar gap is measured above its vacuum. Its vacuum determinant is not added. This hybrid choice is an assumption.

## 4. Results and boundary sensitivity

At b=0.7, integrate over temporal momentum using $p=u-0.98\sin u$ and its Jacobian with midpoint sums. The last two resolutions agree within $1.4\times10^{-6}$ in the four vacuum differences.

| Temporal treatment | Raw site | Raw ramp | LNO site | LNO ramp |
|---|---:|---:|---:|---:|
| Two steps periodic | +0.000376 | +0.000585 | −0.000099 | −0.083090 |
| Two steps antiperiodic | +0.002820 | +0.007798 | −0.004053 | −0.837331 |
| 16 nodes | −0.143384 | −0.267103 | −0.369852 | −1.249158 |
| 32 nodes | −0.144198 | −0.267989 | −0.371736 | −1.250903 |
| 64 nodes | −0.144199 | −0.267990 | −0.371735 | −1.250903 |

Two temporal steps even reverse the raw sign. Only the momentum integral is appropriate here for combining with the long-time gap. The spatial grid is still extremely coarse.

For the occupied mode, the positive ground vector is invariant under axis permutations. Reduce the P12 generalized eigenproblem to four distance shells with multiplicities 1,3,3,1. For $c_j=\exp(v_j+v_{j+1})$ the diagonal is $1+2jc_{j-1}+2(3-j)c_j$, omitting missing neighbours. The squared off-diagonals are $4(j+1)(3-j)c_j^2$ and the fourth weight is $e^{-6v_j}$. Bisection of the positive-definiteness boundary gives the lowest gap without assuming a one-site eigenvector.

| Shape | Occupied gap | Gap + raw change | Gap + LNO change |
|---|---:|---:|---:|
| Flat | 0.962424 | 0.962424 | 0.962424 |
| Site | 0.215785 | 0.071586 | −0.155950 |
| Ramp | 0.198940 | −0.069050 | −1.051962 |

Negative entries are relative to the chosen vacuum reference. They are not negative particle masses. The ramp wins this comparison even before subtraction. These are three prescribed shapes, not a search for a stable radius. In particular a broad response on two spatial sites per axis cannot distinguish a physical core from a box effect.

Run **node determinant.js** to reproduce the CSV. P and AP denote two-step controls. Numeric labels are integration node counts. The trial columns retain the one-site upper bound for comparison. No stochastic simulation, field evolution or cloud run was performed.

## 5. What should happen next

Use the existing GC129 planar engine with several distinct spatial layers so the spin connection is active. First reproduce the archived CI amplitude 0.05 calculation. Then compare a compensated single sheet and widening smooth profiles at equal depth, with and without the spin connection, checking transverse integration and box-size convergence. Report raw and LNO separately. A sheet is a test of the vacuum sign and range, not a three-dimensional particle. Only if a restoring cost survives should a larger three-dimensional stability study follow. Separately enforce stationarity in the extra metric direction before any claim of a self-consistent solution.

No Einstein equation, entropy constraint or fitted gravitational constant entered the control. Prior verdicts remain unchanged. PI closure remains open.
