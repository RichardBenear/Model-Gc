# EX-GC159-P19 — One field for rest mass, inertia and geometric response?

2026-12-20 · CVM · EXPLORATORY · ChatGPT / Codex designed, implemented and ran the checks · One local worker

**A common mass parameter works, but its origin remains open.** A Higgs-like field gives a fermion with zero bare mass a rest gap, a kinetic mass and a response to clock changes. They agree to leading order at small mass in step units. In all 16 static checks the field adjusted around the excitation, reducing the total energy. It could not supply the forces needed to free P17's average geometry. The field's nonzero vacuum value and its coupling were supplied. Scaling the entire existing regulated mass spectrum with that field does not generate a nonzero minimum by itself.

[P7 operator](../P7/README.md) · [P12 gap](../P12/README.md) · [P18 balance](../P18/README.md) · [Code](coupled.py) · [Full results](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. What was added

Take a real scalar order parameter with potential $U(\phi)=\lambda(\phi^2-f^2)^2/4+U_0$, and replace the bare mass of a P7 Wilson probe by $m_j=y\phi_j$. Set f=1 in lattice units, choose the positive branch, and take no independent fermion mass. This is a classical static mean field coupled to a single occupied mode per transverse cell. It is not the electroweak Higgs doublet. It leaves the P17 regulated vacuum operator unchanged. No fit to gravity, entropy balance or Einstein equation enters.

With no occupied mode, $\phi=f$ minimizes the scalar energy for positive stiffness and any static geometry. A constant contributes $U_0$ per event, so its variation with respect to either volume-preserving shape is identically zero. The flat, unoccupied P17 shape-subtracted vacuum therefore remains stationary in this extension. The new potential needs no offset subtraction. P17's original vacuum subtraction is still present. A constant offset cannot support the missing shape force.

## 2. Three measurements from the same fermion equation

On flat links, let $m=yf>0$, $r=1+m$. The P7 Wilson pole at spatial momentum p obeys

$$
2\cosh E(p)=R+\frac{1+\sum_i\sin^2p_i}{R},\qquad R=r+\sum_i(1-\cos p_i).
$$

This follows by inserting imaginary fourth momentum into the free Wilson symbol and taking its zero determinant. At rest, a uniform lapse $N=e^{A/2}$ gives $E(0,N)=\ln(1+Nm)$ since the spatial differences vanish. Define kinetic mass from $E(p)=E_0+p^2/(2M_{\rm kin})+\cdots$ and clock load from $Q=\partial_{\ln N}E(0,N)|_{N=1}$. Then

$$
E_0=\ln r,\qquad M_{\rm kin}=\frac{\sinh E_0}{1/r+(1-r^{-2})/2},\qquad Q=\frac m{1+m}.
$$

| Generated m | Rest gap | Kinetic mass | Clock load | Q / kinetic mass |
|---:|---:|---:|---:|---:|
| 0.001 | 0.000999500 | 0.000999501 | 0.000999001 | 0.999500 |
| 0.01 | 0.00995033 | 0.00995098 | 0.00990099 | 0.994976 |
| 0.1 | 0.0953102 | 0.0958506 | 0.0909091 | 0.948445 |
| 0.3 | 0.262364 | 0.272644 | 0.230769 | 0.846411 |
| 1 | 0.693147 | 0.857143 | 0.500000 | 0.583333 |

All three start at $yf$ for small m. The unity limit is a property of the supplied dispersion and clock rule. At y=0 the rest gap and its rest load vanish. Moving massless modes can still carry energy. Q is the derivative that enters a geometry equation. It is not a measurement of gravitational acceleration. Neither a physical time direction nor the origin of f or y follows from this test.

## 3. Let the field respond to an occupied state

Use each archived [64-layer P17 profile](../P17/results.json) with normal and clock log metrics B and A, at zero transverse momentum. Put $s_j=e^{-(B_j+B_{j+1})/4}$, $t_j=e^{-A_j/2}$, and let $\Delta$ be the periodic forward difference. The scalar contribution is

$$
E_\phi=\tfrac12\sum_j s_j^2(\Delta\phi_j)^2+\sum_j U(\phi_j).
$$

Use the P7 spatial Wilson term $W=\Delta^T s\Delta/2$ and skew difference $D_{j,j+1}=s_j/2=-D_{j+1,j}$. Diagonal arrays act by multiplication. For $L=W+y\phi+t$, $l=t^{-1/2}Lt^{-1/2}$ and $d=t^{-1/2}Dt^{-1/2}$, the positive transfer matrix of one spin block is

$$
T=\begin{pmatrix}l-dl^{-1}d&dl^{-1}\\-l^{-1}d&l^{-1}\end{pmatrix}.
$$

For positive masses it is positive definite by the Schur complement. Interchanging the two blocks conjugates it to its inverse. The first eigenvalue $z>1$ gives $E=\ln z$. For eigenvector $(u,v)$ set $x=t^{-1/2}u$ and $w=zt^{-1/2}v$. The code checks both pole equations $Lx+Dw=ztx$ and $Dx+Lw=tw/z$.

Relax $E_\phi+E$ by recomputing this state at each trial field. Test y=0.1, 0.3 and $\lambda=0.5,2$ on each of four geometries. These are illustrative parameters. Two initial fields agreed within 6e−9. The numerical search interval [0.01,2] was inactive. All minima were at layer zero in the sense of the smallest field value. Global uniqueness was not tested.

| P17 amplitude | Minimum field for y=0.3, λ=0.5 | Total energy reduction | Mean clock / harmonic | Mean normal / harmonic | Normal required by P18 |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.993875 | 0.0004861 | 1.546 | −0.01157 | +0.01142 |
| 0.15 | 0.991151 | 0.0006606 | 0.820 | −0.02688 | +0.03440 |
| 0.30 | 0.990016 | 0.0007193 | 0.694 | −0.03945 | +0.06950 |
| 0.50 | 0.989788 | 0.0006894 | 0.651 | −0.05066 | +0.11680 |

Energy reduction compares the relaxed configuration with the same occupied mode calculation at $\phi=1$. The denominators are each case's positive clock cosine coefficient, and J for the P18 targets. No population was fitted. The other 12 cases have the same directional failures.

## 4. Why the extra potential cannot fix the clock deficit

At a stationary scalar profile its implicit derivative drops out of the total first variation. With $Z=\sum_j t_j(z x_j^2+w_j^2/z)$ the exact local derivative at fixed B is

$$
F_{A,j}=\frac{t_j}{2Z}\left[(z-1)x_j^2+(1-1/z)w_j^2\right]\ge0.
$$

The static planar field has no explicit A term at fixed B and fixed four-volume. Its normal gradient contributes negatively to the B derivative. In all cases the combined mean B derivative was negative. For any nonnegative A load the mean is at least half the magnitude of its cosine coefficient. [P18](../P18/results.json) requires at most 0.00655 times that coefficient. The clock test fails independently of the chosen couplings as long as the positive pole and this static coupling apply. The old profiles cannot become free stationary solutions just by adding this sector. New self-consistent geometries or changes of physical reference state remain open.

The field also mediates a separate attraction in weak response. Linearizing about f gives the positive operator $L_\phi=\Delta^T\Delta+2\lambda f^2$ on flat links. For a prescribed small scalar source j the relaxed change is $-j^TL_\phi^{-1}j/2$. For two like sources the cross term is negative and decays with separation, with inverse range $\mathrm{acosh}(1+\lambda f^2)$ in the one-dimensional infinite lattice. This comes from solving the homogeneous difference equation outside a source. It depends on the Yukawa couplings and has finite range. It must not be mistaken for universal long-range gravity.

## 5. Can the counted vacuum generate f without the double well?

As a separate analytical control, replace the six [P15](../P15/README.md) mass scales by $0.1i\,|\phi|$ for $i=1,\ldots,6$, keeping the signed design A weights. This preserves the three regulator moment cancellations. On a fixed uniform field each nonzero spectral mode contributes $P(\omega^2/(0.1\phi)^2)$ to the raw vacuum action. P15 showed $P'(x)<0$ for $x\ge0$. Consequently every nonzero mode increases the action with $|\phi|$. Exact zero modes give a constant for nonzero field. The massless endpoint is understood by a limit. This prescription does not select a nonzero scale. Subtraction against a uniform reference at the same field also cannot generate a uniform potential on a uniform geometry.

The regulator masses are mathematical controls. Scaling them is a test choice, not physical Higgs dynamics. Holding them fixed and varying only the physical masses spoils the second and fourth moment cancellations away from the reference value. A field-dependent renormalization prescription would be necessary before attributing a condensate to such a change. Neither calculation rules out other mechanisms of mass generation.

## 6. Reproduction and decision

Run **python coupled.py** with NumPy 2.2.4 and SciPy 1.16.1. The input matched the archived P17 JSON. All 16 cases passed the 1e−7 checks. Largest scalar stationarity residual was below 2.3e−8, pole residual below 2e−15 and directional derivative error below 1.3e−8. The potential offset test adds 3.25 per event. The energy shift agreed to 3e−14 and the field derivative was unchanged. Five uniform masses were checked against the transfer matrix. About 0.52 process seconds inside the calculation, below the 0.10 local core-hour cap. No cloud jobs. No prior result was rescored. PI closure open.

**Next discriminating test.** Separate the generation of a mass scale from its geometric effect. Test whether a symmetry-preserving interaction among the counted fermions can produce a nonzero gap without specifying f, first in flat space. Identify any new interaction strength, critical threshold and dependence on regulator choice. Only then test the clock and inertial response of the resulting excitation including binding. This would still require a separate explanation of the mean stress in a closed system.
