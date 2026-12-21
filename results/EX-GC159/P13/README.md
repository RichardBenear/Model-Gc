# EX-GC159-P13 — Finite size or concentration at the event scale?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex · 0 simulation core-hours

[P12](../P12/README.md) · [Trial sums](trials.js) · [48 cases](trials.csv) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

**Decision.** At P12's illustrative parameters, a smooth extended ground state fails a concentration check. On the 64³ box every global minimum has at least 21% of the normalized scalar weight on a single site. A field outside the core is compatible with this result. A separate refinement test shows that the minimum energy in physical units tends to zero under the smooth-action scaling below. Neither result excludes a metastable broad state or a different microscopic vacuum law.

## 1. Two distinct size questions

First hold the event spacing, mass parameter $\mu=1$ and stiffness $K=1/4$ fixed and increase the periodic spatial box. Then shrink the spacing at fixed physical mass, smooth vacuum stiffness and physical box. The first asks whether more room cures the P12 instability. The second asks whether the energy of a smooth object can survive removal of the cutoff. A fundamental nonzero event size need not allow the second limit.

Use P12's one occupied adiabatic scalar mode, not the full vacuum determinant. With V sites, mean-zero log deformation v, positive unit Laplacian L and edge conductances c, evaluate

$$
\mathcal F(v,f)=\frac K2 v^T L v+2\,\mathrm{asinh}(\sqrt{\lambda}/2),\qquad
\lambda=\frac{\mu^2\sum f_i^2+\sum_{ij\ {\rm edges}}c_{ij}(f_i-f_j)^2}
{\sum_i e^{-6v_i}f_i^2}.
$$

Edges are counted once. The mode weights are $\rho_i=e^{-6v_i} f_i^2/\sum_j e^{-6v_j}f_j^2$. They sum to one and are distinct from event volume and energy density.

## 2. A broad state has a possible size balance

At weak deformation and low gradient, expand about the flat rest gap. Put $D=1/(\mu\sqrt{4+\mu^2})$, $g=6\mu^2D$. To leading order the change is $D\int|\nabla f|^2+g\int v f^2+(K/2)\int|\nabla v|^2$ for unit norm. Eliminating v on a large box gives a negative interaction with the inverse Laplacian. For density proportional to $\exp(-r^2/R^2)$ the infinite-space estimate is

$$
\Delta\mathcal F\simeq\frac{3D}{2R^2}-
\frac{g^2}{8\pi K}\sqrt{\frac2\pi}\frac1R .
$$

The first term grows faster on compression. The formal minimum at P12 parameters is **R = 1.47 steps**, outside the required broad, slowly varying regime. This approximation cannot settle the question. Larger stiffness could move the weak-field balance to larger R.

## 3. Finite lattice comparison without a weak-field expansion

Use a one-site vector or $f_i=\exp[-r_i^2/(2R^2)]$ with shortest periodic distances. For each vector choose a trial shape $T=L^+(f^2/\sum f^2)$ using the mean-zero inverse. Set $v=-dT/T_0$ for d from 0 to 1 in steps of 0.05. This is a variational family motivated by section 2. It does not impose the exact self-consistent solution. Evaluate the **full exponential** functional for each trial. The original rule is $c_{ij}=\exp(v_i+v_j)$.

| Side n | One site | R=1 | R=2 | R=4 | Uniform flat | Lower bound on true peak weight |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.50080 | 0.74098 | 0.94520 | 0.96911 | 0.96242 | 24.48% |
| 16 | 0.48240 | 0.68980 | 0.84105 | 0.93926 | 0.96242 | 22.60% |
| 32 | 0.47393 | 0.66606 | 0.79092 | 0.87824 | 0.96242 | 21.58% |
| 64 | 0.46988 | 0.65479 | 0.76908 | 0.84821 | 0.96242 | 21.06% |

Energy columns are upper bounds, minimized only over the listed depths. Bounds on weight are rounded down. At n=64 the trial root-mean-square radii in steps are 0, 0.908, 2.174 and 4.596, with respective peak weights 100%, 44.69%, 3.87% and 0.379%. The true radius was not determined. The lowest eigenvector on a connected finite graph with positive hoppings can be chosen strictly positive, so a literal delta function is a comparison only.

## 4. Bound independent of trial shape

Normalize the denominator to one. Let $G=L^+$, $G_0=G_{ii}$ and $p=\max_i\rho_i$. The largest off-diagonal entry is at a nearest neighbour by the discrete maximum principle since $LG$ away from its source is $-1/V$. Cubic symmetry gives $G_1=G_0-(1-1/V)/6$. Therefore

$$
\rho^T G\rho\le G_1+(G_0-G_1)\sum_i\rho_i^2\le C(p)=G_1+(G_0-G_1)p .
$$

Cauchy-Schwarz on the mean-zero subspace bounds $|\rho^Tv|^2\le C(p)v^TLv$. Dropping positive gradient energy in the numerator and using convexity gives $\lambda\ge\mu^2\sum_i\rho_i e^{6v_i}\ge\mu^2 e^{6\rho^Tv}$. Thus any profile with peak at most p obeys

$$
\mathcal F\ge\min_{x\ge0}\left[\frac{Kx^2}{2C(p)}+2\,\mathrm{asinh}(\mu e^{-3x}/2)\right].
$$

Here x bounds the magnitude of a negative weighted mean strain. Positive mean strain already costs at least the flat gap. At n=64, $G_0=0.24920328$. Equating the lower bound to the one-site upper bound gives p about 0.21061. Every smaller p is excluded for a global minimum. This argument permits a concentrated core with an extended tail. It does not equate the core with an entire particle.

**Interpolation check.** Replace the geometric mean of $e^{2v_i},e^{2v_j}$ by their arithmetic or harmonic mean. Both leave the lower-bound derivation intact. At n=64 the corresponding upper bounds are 0.47846 and 0.46186, forcing peak weights of at least 17.74% and 24.32%. The tendency persists.

## 5. Exterior response and local compatibility

At a constrained stationary point of the original rule, $v=-GJ/K$ with $J_i=\partial_i E$ from P12. This follows from stationarity on the fixed-mean subspace. The zero mode is absent automatically. The total derivative is positive and lies between $6\sqrt{\lambda/(4+\lambda)}$ and $8\sqrt{\lambda/(4+\lambda)}$ by summing P12's formula and bounding the kinetic numerator by $\lambda$. For a localized source and distances much larger than the core but much smaller than the box, the small-momentum symbol $L(k)\simeq |k|^2$ gives the leading continuum form

$$
v(r)\simeq-\frac{\sum_i J_i}{4\pi K r}+\text{box offset}.
$$

It follows by integrating the radial flux of the three-dimensional Laplacian. A one-over-distance exterior can accompany a microscopic core. This is a conditional field profile, not a measured gravitational force. The trial shapes themselves use G and cannot independently verify that prediction.

For the original midpoint log links the geometric incident-product error is $-(Lv)_i/4$ in logs. Defining the temporal log amplitude as $-3v_i+(Lv)_i/4$ cancels it exactly without fitting. This changes B and the energy, so the table cannot be transferred to that version. In the unmodified P7 spinor operator each spatial direction separately requires equal incoming and outgoing strengths for constant-spinor closure. With midpoint links this requires $v_{i+a}=v_{i-a}$ on every axis. A smooth localized nonconstant profile fails. Changing the temporal link alone cannot fix it. A different spin connection or a different free-state criterion is needed.

## 6. Fixed physical units and the cutoff

Let h be the common step in fixed reference units and $V\propto h^{-3}$. Take $\mu=mh$ for fixed m and divide the step energy by h. Since $v^TLv\sim h^{-1}\int|\nabla v|^2$, holding the smooth physical gradient cost fixed requires $K=\kappa h^2$. This is one explicit scaling assumption, not a determination of the microscopic stiffness.

Choose one site at $-b$ and all others at $b/(V-1)$, with a one-site test vector. All three edge means above remain bounded. The physical vacuum cost is $3\kappa h b^2[V/(V-1)]^2$. The physical gap is bounded by a constant times $e^{-3b}/h$. Taking $b=2\log(1/h)$ for small dimensionless h sends both to zero. Even the incident-product correction above gives temporal log strength about $3b/2$ at the centre, still sufficient for the bound to vanish.

All costs are nonnegative. Hence the physical global minimum tends to zero. A uniformly bounded deformation cannot achieve this because the mass contribution gives a physical gap bounded away from zero for m positive. The result is a runaway toward unbounded strain under this refinement, not a proof of an exact single-site minimizer or an argument that CVM must take a continuum limit.

## 7. Reproduction and next decision

Run **node trials.js**. The CSV uses R=0 for the one-site vector and edge 0, 1, −1 for geometric, arithmetic and harmonic means. The code evaluates cosine sums using reflection symmetry and checks the discrete Poisson residual against $10^{-10}$. It uses bisection for the convex scalar bound. As an independent check, with $r=G_1/G_0$ the one-site original energy is $Kd^2/(2G_0)+2\,\mathrm{asinh}(\sqrt{(1+6e^{-d(1+r)})e^{-6d}}/2)$ at unit mass. It reproduces the four d=0.7 results within $5\times10^{-14}$. No evolution, optimization of a free lattice field or simulation ran.

**Next analytical question.** Can the microscopic counting rules themselves limit the contrast between adjacent connections or make sharp changes sufficiently costly? Look for a derivation before introducing a new parameter. Compare the cost of the shrinking trial above with that of an extended smooth state. Keep the weak-gradient response fixed. A hard cap chosen to obtain a preferred radius would supply the answer by hand. If no such rule follows, retain the concentration result as a limitation of this model. No Einstein equation, entropy extremum or fitted gravitational constant was used. PI closure and prior verdicts are unchanged.
