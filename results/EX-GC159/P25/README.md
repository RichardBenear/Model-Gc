# EX-GC159-P25 — What makes a counted contact gravitate, and can a signed vacuum generate mass?

21 December 2026 · EXPLORATORY · ChatGPT / Codex · Analytical only · 0 simulation core-hours · PI closure open

**Result.** Counting fixes how an assumed contact responds to clock and volume changes. It does not fix its strength. P20's uniform calculation cannot distinguish a local proper-density contact from a naive site rule. The signed common scaling tested in P19–20 still gives no gap. A different, explicitly specified signed regulator extension admits a stable mass-generating phase in a flat comparison model. The interaction and the regulator prescription are supplied. We have not derived a mass for the intrinsic CVM vacuum.

[Baseline](../../../CVM_research_status.md) · [Claude review §7](../../../review/CVM_research_status_claude_review.md) · [P20](../P20/README.md) · [P21](../P21/README.md) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. Count a density twice, integrate the cell once

[GC97](../../EX-GC97/EX-GC97_note.md) found a mismatch for the rule that counts a tick once per distinct site. [GC99](../../EX-GC99/EX-GC99_note.md) included the extra density. [GC100](../../EX-GC100/EX-GC100_note.md) tested two spatial dimensions, where three ticks or the covariant weight worked. [GC101](../../EX-GC101/EX-GC101_note.md) and [GC128](../../EX-GC128/EX-GC128_note.md) show why proper densities and integration volumes matter. GC128 explicitly limits the simplex prescription to labelled lattices.

Take a spatial cell of proper volume $v$, lapse $N$ and canonical cell spinor $c=\sqrt v\,\psi$ in a local orthonormal frame. Let $B=\sum_a\bar c_a c_a$, so the scalar density is $B/v$. A proper-density attraction with strength $g>0$ and $N_f$ copies has coordinate-time contribution

$$H_{\rm int}=-Nv\,\frac{g}{2N_f}(B/v)^2=-\frac{gN}{2N_f v}B^2.$$

Equivalently use the auxiliary terms $N[\sigma B+N_f v\sigma^2/(2g)]$. Eliminating the real field gives the same contact. The linear insertion and the auxiliary cost have different volume factors. At fixed canonical variables the coefficient obeys $\delta\ln(N/v)=\delta\ln N-\delta\ln v$.

| Comparison | Proper contact coefficient relative to flat | Meaning |
|---|---|---|
| GC97–100 isotropic family with $v=N^{-d}$ | $N^{d+1}$ | Four powers in three space dimensions. Counting one tick misses $N^3$. |
| P20 unit four-volume deformation, $Nv=1$ per unit coordinate time | $N^2$ | The time slice shrinks as the lapse grows. Importing $N^4$ here double-counts the strain. |
| Pure clock change at fixed spatial volume | $N$ | One tick suffices on this path only. |

These are different paths through the metric. The same proper-density rule generates all three. For a Euclidean four-cell of weight $w$ and cell-normalized field $\chi=\sqrt w\,\psi$, the action instead reads $-g(\bar\chi\chi)^2/(2N_f w)$ and the auxiliary cost is $wN_f\sigma^2/(2g)$. At $w=1$ their coefficients are constant. Conversion to a time-slice Hamiltonian changes the normalization. On a nonuniform Whitney complex the square root of the mass matrix can mix neighboring coefficients. A local product after that transformation need not equal a local product of interpolated proper fields.

**Verdict on P20.** The flat unit-cell formula is compatible with correct counting. Its homogeneous determinant and clock derivative do not establish the spatial normalization, localization or free fall of a bound object. A literal one-tick Hamiltonian contact fails when v changes. A four-site interaction is not required on intrinsic cells. An interaction that merely averages B over neighbors with weights summing to one has the same uniform mean field. A new form factor that modifies fermion propagation would be a different model. No change in placement alone has established a gap.

## 2. What the archived signed theory can decide

The archived [GC118 design A](../../../src/exgc118.py) and [GC153 prescription](../../../src/exgc153_run.py) specify mass parameters. Neither supplies P20's dynamical scalar. Pairing $+m,-m$ cancels odd terms in a measured response. Signed Pauli–Villars (PV) weights cancel spectral moments. These are separate operations. Neither operation creates an attraction.

For the explicit P19 control $m_i=0.1i|\sigma|$, the contribution of a nonzero eigenmode is $P(\lambda^2/(0.1\sigma)^2)$ with $P'<0$ from [P15](../P15/README.md). It therefore increases with $|\sigma|$. Adding a positive quadratic cost cannot favor a nonzero field. If local normal ordering subtracts the complete uniform determinant at the same field, no uniform determinant force survives. This excludes that specific route. The raw unsigned P20 threshold 0.716916 cannot be carried over.

## 3. A signed counterexample with an explicit price

Can signed weights alone forbid a gap? Consider the four masses from [GC147](../../../src/exgc147_run.py) and their weights

$$b=(0.3,0.6,0.9,1.2),\qquad w=(1,-2,9/7,-2/7).$$

**New hypothesis.** Hold the squared mass differences $a_i=b_i^2-b_0^2=(0,0.27,0.72,1.35)$ fixed and set $m_i^2=a_i+y$ with $y=\sigma^2$. At zero field the first species is massless. At $|\sigma|=0.3$ the original masses reappear. Nothing selects that value. The offsets carry an imposed scale. A parametrically small gap relative to the fixed offsets requires approaching the critical coupling from above. No natural hierarchy follows. The spectrum obeys $\sum w_i(a_i+y)^k=0$ for $k=0,1,2$ by the binomial theorem. This is a new family through the archived spectrum, not an existing CVM rule.

First use a flat, translation-invariant anti-Hermitian comparison operator D with $D^\dagger D=F(p)I_\nu$, the P20 choice having $\nu=16$. Work per copy, with normalized zone average and a field-independent reference. The regulated mean-field potential relative to zero is

$$V(y)=\frac{y}{2g}-\frac{\nu}{2}\left\langle\sum_i w_i\log\frac{F+a_i+y}{F+a_i}\right\rangle.$$

The decisive calculation is the partial fraction identity

$$R(x)=\sum_i\frac{w_i}{x+a_i}=\frac{0.27\cdot0.72\cdot1.35}{x(x+0.27)(x+0.72)(x+1.35)}.$$

Multiplication by the denominator cancels the top three powers by the moment identities. Evaluating at zero fixes the numerator. Hence $R>0$ and $R'<0$ for $x>0$. The equation $2V'(y)=1/g-\nu\langle R(F+y)\rangle$ has a unique positive root exactly when

$$g>g_c=\frac{1}{\nu\langle R(F)\rangle}.$$

The integral is finite in the four-dimensional infinite-volume Whitney example since $F\sim p^2$ near zero. Omit an exact zero on a finite grid by an antiperiodic boundary condition before taking the limit. The derivative increases strictly to $1/g$. Above threshold the minimum is lower than zero and has two signs of $\sigma$. The signed factors suppress the susceptibility compared with P20 since $0<R(x)<1/x$. One can bound the difference without simulating it.

**Size check for this comparison model.** In P20 lattice units the Whitney symbol satisfies $F(p)\ge |p|^2$ on $[-\pi,\pi]^4$. In one direction the linear interpolant between 1 and $e^{ip}$ has derivative norm squared $2(1-\cos p)$ and norm squared $(2+\cos p)/3$ on the unit interval. Its Rayleigh quotient is the Whitney symbol. Its quasiperiodic Fourier frequencies are $p+2\pi n$, all with squared magnitude at least $p^2$. Sum the four inequalities. Since R is positive and decreasing, extending the momentum integral to all space gives

$\langle R(F)\rangle < \int_{\mathbb R^4}\frac{d^4p}{(2\pi)^4}R(p^2)=\frac{\sum_{i>0}w_i a_i\log a_i}{16\pi^2}.$

The radial integral is $\int_0^\infty xR(x)\,dx$ times $1/(16\pi^2)$. The first two moment cancellations remove the upper endpoint terms. The numerator is 0.28718446. For $\nu=16$ this implies **$g_c>34.36$** in the stated normalization, more than 47 times P20's unsigned threshold. This is a lower bound on a toy-model critical coupling, not a measured CVM interaction. The comparison changes both operator context and regulator assumptions relative to intrinsic B. No threshold was fitted or numerically integrated.

### Check beyond the uniform variation

Specify the extension to nonuniform fields as $L=(D+\Sigma)^\dagger(D+\Sigma)$, $\Sigma$ a real site-diagonal scalar, with determinant cost $\tfrac12\mathrm{Tr}\,f(L)$, $f(x)=-\sum_i w_i\log(x+a_i)$. The auxiliary cost is $\sum_x \sigma_x^2/(2g)$. For the P20 parity-symmetric D the two signs are equivalent. This particular prescription regulates the squared operator. Its homogeneous determinant is the one above.

At a broken solution m, $L_0=D^\dagger D+m^2$. The trace of a convex spectral function is bounded below by its tangent. To see this, expand the two eigenbases against one another, weight the scalar tangent inequality by squared overlaps and sum. Here $f'=-R$ and $f''>0$. In the tangent term, $\mathrm{Tr}[R(L_0)[\Sigma,D]]=0$ by cyclicity. Translation invariance makes the site trace of $R(L_0)$ constant, equal to $1/g$ by the gap equation. Thus the tangent from $\Sigma^2-m^2$ cancels the auxiliary cost exactly. **No real site-diagonal scalar profile lowers the action below this uniform solution** under the stated assumptions. This bound concerns a Euclidean scalar mean field on fixed flat geometry. It does not prove a propagating particle, gravitational stability or positivity of regulator states.

## 4. What changes for the actual point-set operator?

[Construction B](../../../src/exgc155.py) includes a Wilson term. Write its mass insertion as $D+mM$ with positive cell-volume matrix M and let $B=M^{-1/2}DM^{-1/2}$ in this section. Averaging the two log absolute determinants at opposite masses gives, up to mass-independent constants,

$$\tfrac12\log|\det(B^2-m^2 I)|.$$

This follows by multiplying the two commuting factors. For anti-Hermitian B, $-B^2=B^\dagger B$. With a Wilson term the equality generally fails. Replacing one by the other would change GC153. On a fixed background away from determinant zeros, the proposed shifted spectrum and the actual paired prescription give

$$2V'_B(y)=1/g-\chi_B(y),\qquad
\chi_B(y)=\mathrm{Re\,Tr}\,R(yI-B^2)/\mathcal V,$$

where $\mathcal V$ is the volume used to normalize the auxiliary term. Here the rational identity still holds but positivity does not follow. In particular, a real eigenvalue with square larger than zero samples a negative argument at $y=0$. Pairing makes the averaged determinant even by construction. It does not restore microscopic chiral symmetry to Wilson fermions. The shifted family alone also does not define their nonuniform coupling.

**Decision.** The signed comparison establishes mathematical possibility under additional assumptions. The actual intrinsic vacuum has no demonstrated spontaneous gap. Neither a contact strength nor a physical reason to hold the squared offsets fixed has emerged. Retaining a flat scalar potential while subtracting only geometric terms also needs a common action and a justified subtraction convention. Subtracting the entire potential at equal field would erase the effect.

## 5. Next discriminating check, subject to PI decision

Before a large run, identify a symmetry or microscopic interaction that would make the scalar variable legitimate on the intrinsic operator. Then compare the actual paired Wilson susceptibility above with the positive squared-operator control on identical small geometries. Preserve cell weights, boundary conditions, moment cancellations and the flat reference. Check for determinant zeros and explicitly separate finite-volume sensitivity. A positive susceptibility would allow a threshold for an added coupling. It would not supply that coupling or demonstrate mass generation. A negative initial susceptibility would exclude a continuous onset for positive g at that geometry and box size, while a first-order transition would still require a global potential check.

Do not use the P21 positive-sector projection as an established attraction. Do not infer Newton's constant from the gap alone. The spectrum, geometric response and regulator prescription would have to be recomputed together. The first physical test after any viable gap remains a localized excitation with independently measured inertia, clock response and sourced exterior geometry.
