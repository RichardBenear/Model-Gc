# EX-GC159-P22 — Does adding the electromagnetic vacuum stabilize flat CVM?

2026-12-20 · EXPLORATORY · ChatGPT / Codex · one local worker · PI closure open

**No. At the longest period the photon contribution reduces both responses by about 45% while retaining opposite signs.** More importantly, a positive minimum in both static directions conflicts with the earlier clock and spatial response in this sector. Whether the negative direction becomes a constraint in real time remains unresolved.

[P21](../P21/README.md) · [P17](../P17/README.md) · [GC129](../../../spec/EX-GC129_plan.md) · [Code](vacuum.py) · [Results](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## A. Which directions are free?

Use the P17 log metric $h=(B,C,C,A)$ along normal z, two transverse axes and clock, with $C=-(A+B)/2$. For a nonzero planar Fourier mode a coordinate change of flat space has $\delta h_{ij}=\partial_i\xi_j+\partial_j\xi_i$ and cannot change the transverse block. Here $R_{zizi}^{(1)}=-\partial_z^2 h_{ii}/2$ for each transverse index, including the clock. Vanishing linear curvature therefore forces $A=C=0$, hence $B=0$. The same test with the nearest second difference has symbol $4\sin^2(q/2)>0$. Thus the negative direction is not a flat coordinate relabeling in this test. This does not prove full lattice diffeomorphism invariance.

Define $T=A+B/3$ and $S=B$. The transverse traceless pattern is $(0,-1/2,-1/2,1)$ and the scalar pattern is $(1,-1/3,-1/3,-1/3)$. Transverse permutation symmetry separates them, giving a quadratic cost

$$2W=tT^2+sS^2.$$

The measured cross term is retained in the numerical solve. Ignoring tiny numerical mixing, a clock source $+JA$ gives $T=-J/t$, $S=J/(3s)$ and

$$A=-J[1/t+1/(9s)],\qquad \gamma=-C/A=(1+B/A)/2.$$

**A positive definite quadratic cost with clock slowing forces $\gamma<1/2$ in this sector.** For $t,s>0$ a positive source makes A negative and B positive. Conversely the earlier target $\gamma=1$ requires $B=A$ and $s=-4t/9$. At that ratio rewriting the cost in A,C cancels its $A^2$ term exactly. A then enters linearly, consistent with a constraint in this static approximation. Neither that ratio nor a constraint was imposed. This algebra explains why forcing a minimum could spoil the earlier response. It cannot establish a dynamical constraint, positive physical Hamiltonian, or real-time instability. No independent time evolution or constraint algebra has been derived.

## B. One Maxwell field

Use real link amplitudes $a$, incidence maps $d_0,d_1$ and the existing Whitney inner products $M_0,M_1,M_2$. The flux is $d_1a$. Its squared norm divided by two is unchanged by $a\to a+d_0\lambda$ because $d_1d_0=0$. With adjoints in these inner products, $\Delta_0=d_0^\dagger d_0$, $\Delta_1=d_1^\dagger d_1+d_0d_0^\dagger$. Use the [gauge-fixed Maxwell determinant](https://arxiv.org/abs/1209.2677)

$$W_M(u)=\tfrac12\log\det(\Delta_1+u)-\log\det(\Delta_0+u).$$

The scalar determinant accounts for gauge redundancy. At zero mass and flat nonzero momentum this leaves $(4/2-1)\log D$, the cost of two real polarizations. A midpoint transverse grid avoids the isolated zero mode. Only $u=0$ is a photon. Apply the same spectral shifts to both determinants as a regulator convention. For masses 0, 0.4, 0.5, 0.6 the weights $1,-5,64/11,-20/11$ cancel moments 0, 2 and 4. The heavy scales are borrowed from design A. The separate unregulated photon control keeps only the first term and leaves the fermions regulated. These shifts are neither extra physical particles nor a unique prescription for electromagnetic vacuum energy.

The code evaluates the second derivative at transfer q minus the uniform derivative, implementing local shape subtraction. In the flat orthonormal basis write $Q=d_1^*M_2d_1+M_1d_0d_0^*M_1+uM_1$ with $M_0=1$ for unit volume. Use $\log\det Q-\log\det M_1$ for the vector log determinant. Local second derivatives of individual metric weights cancel in the subtraction. The product of the two first derivatives of $M_1$ remains. The independent check constructs the full cell matrices without this expansion.

## C–D. Composition and gravity diagnostics

Fundamental periodic mode. All stiffness entries are in millionths per cell. The TT column uses $4t/3$ to match squared tensor norm two. It is a diagonal transverse traceless polarization, distinct from GC129's off-diagonal wave. The scalar column is s. F denotes the P17 fermion determinant and M denotes the regulated Maxwell addition.

| Period | F TT | M TT | Sum TT | F scalar | M scalar | Sum scalar | Sum $\gamma$ | Clock slows |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 16 | 38.661 | −40.901 | −2.239 | −147.437 | 23.813 | −123.624 | 0.498 | No |
| 24 | 30.013 | −19.277 | 10.736 | −35.200 | 8.625 | −26.575 | 0.552 | Yes |
| 32 | 19.831 | −10.790 | 9.041 | −12.317 | 4.176 | −8.141 | 0.653 | Yes |
| 64 | 5.735 | −2.567 | 3.167 | −1.942 | 0.865 | −1.077 | 0.987 | Yes |

At period 64 the combined inverse clock response $-A/J$ increased from 175302 to 317815. The product of that response and the normalized diagonal TT cost is 1.007, compared with 1.005 before. This product is algebraically linked to $\gamma$ in this two-channel reduction, so it is not an independent verification of one gravitational constant. The coarser 64-layer run gives 0.982 and $\gamma=1.037$. Precision at the percent level is unresolved. No continuum extrapolation, propagating-wave test or prior gate rescore was made.

At 16 layers all eight independent transfers were checked. The sum has two negative eigenvalues for modes 1 through 4 and a saddle for modes 5 through 8. With the lattice cutoff alone for the photon, both eigenvalues are negative at every fundamental tested. Removing the partner subtraction only from the photon leaves unlike ultraviolet treatments and large cutoff terms. This is a sensitivity check. The model has yet to explain the regulator prescription. A positive unweighted photon action for fixed geometry does not dictate the sign of its determinant's second derivative with respect to geometry.

## E. Can the field itself follow from counting?

The existing cell complex supplies vertices, links, faces, exact cancellation of a gradient around a face and a norm for flux. It therefore supports a Maxwell field naturally. The same rules also allow zero or multiple independent link fields. Neither the number of fields nor a fluctuating electromagnetic amplitude follows from event volume alone. A concrete obstruction is that the original real positive link lengths cannot encode an independent oriented phase around a loop. One possible extension is to transport complex fermion phases with unitary links. Requiring local phase covariance forces the endpoint transformation law. A closed loop phase then survives that freedom. A free photon would still need a dynamical weight and two physical propagating modes. This check did not introduce charged matter, an interacting QED vacuum or a Higgs sector.

**Next test.** Investigate the clock constraint before changing field content again. Include time-dependent perturbations and the time-space metric components, check the discrete coordinate identities, then determine which scalar combinations require independent initial conditions. A negative static action coefficient by itself does not establish a negative-energy particle. The P21 Gaussian on all static variables is still unjustified.

## Verification and reproduction

Run **python results/EX-GC159/P22/vacuum.py** with **src** on PYTHONPATH and the archived P17 model17.py and longmodel.py. Output is one JSON object per line, grouped in results.json as validation and runs. L and J label fermion and photon transverse grids respectively, j is normal mode number. Periods 16 and 24 use impulse gradients. Longer periods project a cosine of amplitude 0.002 using half-period symmetry. H is ordered A,B. The photon transverse quadrature uses mapped reflection-symmetric midpoints.

The dense check initially exposed a missing relative Fourier phase for z-spanning cells and an axis-order mistake in its uniform reference. Both were corrected before the full rerun. Discarded preliminary numbers were excluded. At period 8 and transverse momentum (0.34,0.58,0.29), both patterns and all four masses agree with the direct calculation to 5.1e−8 at amplitude 0.004 and 1.2e−8 at 0.002. Changing the massless gauge parameter from 1 to 2.3 with normalization changed the result by less than 2e−14. The flat two-polarization check agreed within 4e−15. These tests address electromagnetic gauge freedom separately from coordinate freedom.

Final pass 69.70 process seconds. Including the discarded pass and development checks the investigation remained within 0.35 local core-hours. No cloud runs.
