# EX-GC159-L — Do counted clocks give a common fractional gap response?

EXPLORATORY. ChatGPT / Codex, analytical phase, 0 simulation core-hours.
[Plan](../../spec/EX-GC159_plan.md) · [GC159-K](quadratic_amplitude_test.md) ·
[GC128 counting derivation](../EX-GC128/EX-GC128_note.md) ·
[GC127 clock and spatial links](../EX-GC127/EX-GC127_note.md) ·
[CVM v3.4, sections 2 and 5 and Methods](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex)

## Result

At fixed proper state, the universal proper-unit rule gives unit fractional clock response.
At fixed lattice mode the counted mass and kinetic terms give different responses.
For a complete, localized, stationary system at rest, stress conservation gives a
conditional reason for the kinetic and binding contributions to combine into the
unit response in a slowly varying field. The clock-to-curvature response requires
a separate calculation.

## Direct calculation from the existing weights

Use positive lapse N, zero shift, and energies in coordinate time. Define

$$
q_n=\frac{\partial\ln\Omega_n}{\partial\ln N}.
$$

For a spatially uniform N the arithmetic and geometric cell means agree. In the
regular Dirac–Kähler construction the mass carries one factor N. A hop between
degrees j and j+1 carries $N^jN^{2-j}=N^2$. The mass matrix anticommutes with
the hopping matrix, whose unweighted square gives the lattice momentum squared.
Thus the positive frequency (or half the particle–hole gap) satisfies

$$
\Omega^2=N^2m^2+N^4\hat p^2,\qquad
q_{\hat p}=1+\frac{N^2\hat p^2}{m^2+N^2\hat p^2}.
$$

The same square root appears in the paper's uniform sea energy. A common
state-independent vacuum subtraction drops out of level differences on the same
geometry. The calculation uses the prescribed spatial scaling of this construction.

| Fixed lattice mode | Fractional response |
|---|---:|
| Rest, nonzero mass | 1 |
| Kinetic and mass terms equal | 3/2 |
| Massless, nonzero momentum | 2 |

For an explicit equal-gap check at N = 1, compare a rest mode of mass M and
a massless mode at allowed lattice momentum magnitude M. Both have gap M,
yet the derivatives are M and 2M. These modes have different stress. This
comparison tests the all-mode claim and carries no equal-stress inference.

## Which quantity stays fixed?

In this dispersion relation set $p_{\rm eff}=N\hat p$. Holding this effective
proper momentum fixed gives $\Omega=N\sqrt{m^2+p_{\rm eff}^2}$ and $q=1$.
Holding it fixed across lattices may require mode interpolation or a physical
change of the state. The force calculation for an individual discrete level
must track that level. The two derivatives answer different questions.

More generally a clock transition with invariant proper gap has
$\Omega=N\Omega_{\rm proper}$ from $d\tau=N\,dt$. GC128 assumes common
proper-unit laws, one event per unit proper four-volume and summation over
events. The common time factor follows conditionally from those assumptions.
The event count alone constrains a volume and leaves cell shape undetermined.

For example, in the long-wave free-particle approximation let $b_i$ be
proper spatial scale factors and hold coordinate momenta $p_i$ fixed. Write
$\alpha_i=d\ln b_i/d\ln N$. Then

$$
\Omega=N\sqrt{m^2+\sum_i(p_i/b_i)^2},\qquad
q=1-\sum_i\alpha_i\frac{(p_i/b_i)^2}{m^2+\sum_j(p_j/b_j)^2}.
$$

With fixed coordinate cells and fixed proper four-volume,
$N\prod_i b_i=$ constant, so $\sum_i\alpha_i=-1$. Isotropic cells give
$q=1+v^2/3$ in three spatial dimensions. The prescribed $b_i=N^{-1}$
family gives $1+v^2$ and has a different volume prescription at fixed
coordinate cells. GC127's approximate planar pattern
$(\alpha_n,\alpha_{t1},\alpha_{t2})=(1,-1,-1)$ gives massless slopes
0 along the normal and 2 across it in the idealized local limit.
Those are coordinate-mode derivatives along distinct deformations.
The GC127 pattern is conditional on the reported subtraction and regime.

## Complete bound matter gives a sharper test

A small static orthogonal strain does work against the total stress.
With the convention of positive pressure for compression resistance, write
$E$ for the proper energy and $\Pi_i=\int T^{ii}\,d^3x$ in the unperturbed
local orthonormal rest frame. To first order in a nearly uniform deformation,

$$
\delta\Omega/N=E\,\delta\ln N-\sum_i\Pi_i\,\delta\ln b_i,\qquad
q=1-\sum_i\alpha_i\Pi_i/E.
$$

This continuum stress-work assumption reproduces the free-mode result above.
For an isolated static system in a locally flat reference, conservation
$\partial_j T^{ji}=0$ gives, by integrating the product derivative,

$$
\int T^{ki}d^3x=\oint x^k T^{ji} n_j\,dA .
$$

The surface term vanishes for sufficiently localized total stress. Each
integrated diagonal stress then vanishes separately. Both stationary levels
of an isolated clock obey the same identity under these assumptions, so
their nonzero energy difference has $q=1$ as well. For bounded periodic
motion the corresponding time average requires the average derivative of
the momentum moment to vanish. External supports, omitted binding fields,
momentum flux through a finite boundary, lattice errors and appreciable
lapse gradients require separate checks. A cavity photon by itself and
the entire free-standing cavity with its wall stresses are different systems.

This is a conditional continuum argument. The earlier [exploration history,
sections 11.9–11.10](../../paper/Exploration_History_v0.8.md) identifies
surface transfer and internal stress as live issues in the knot model.
The discrete conservation law and surface balance for the chosen CVM
Hamiltonian would have to be checked to promote the argument to a lattice result.

## Implication for the quadratic channel

For an isolated population perturbation with probability
$p=\sin^2\epsilon$, $\Delta E=p\Omega$. On a pure clock variation with
unchanged proper Hamiltonian, the added load conjugate to $\ln N$ equals
$\Delta E$ exactly, since $\partial_{\ln N}H=H$. It has no off-diagonal
matrix element between distinct energy eigenstates. This explains how
a quadratic amplitude response can arise for that force without a phase
choice. Combined geometry variations also couple to stress.

For GC159-K's one-coordinate static response, if the only first-order
dependence of a complete rest gap on geometry is through the clock, then

$$
\frac{\Delta D}{\Delta E}\ \longrightarrow\
\frac{4\pi}{K}\frac{d\ln N}{du}.
$$

Here $K$ is the positive reference energy Hessian in K's perimeter coordinate
$u$. Neither its value nor the lapse slope follows from this gap derivative.
A global time rescaling does not create intrinsic curvature. In a pure
clock rescaling the vacuum eigenvectors are also unchanged, so it supplies
no fixed-cut entropy response by itself. The sign and magnitude of physical
curvature and Jacobson stationarity remain open.

## Disposition

The unconditional common fractional response fails for fixed lattice modes.
It holds for unchanged proper clock transitions and, subject to conservation
and boundary control, for complete localized rest systems. A direct check
would compare two stationary bound configurations in the same matter sector,
measuring the energy derivative, total stresses and boundary flux independently.
The quantity to challenge is the predicted stress cancellation including
binding energy. No coefficient was fitted and no numerical run was performed.
