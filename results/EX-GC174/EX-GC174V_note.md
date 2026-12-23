# EX-GC174V — Common-strain compatibility and signed registry transport

2026-12-23 · EXPLORATORY · ChatGPT/Codex · CVM, our construction; PI closure pending. 
[Plan](../../spec/EX-GC174V_plan.md) committed before the controls at 86ebfab; [source](../../src/exgc174v.py), [record](EX-GC174V_desk.json).

**Conclusion:** The four scalar volume modes and the four true Dirac spinor components cannot carry the same general S5 registry as an independent internal symmetry at the existing mode count. A spinor neutral to that registry is compatible with the GC171 operator and preserves the GC174C common strain on the trivial-transport flat sector. It retains the bosonic preference for consistent transport in the exact single-cycle calculation and every small full-Wilson flux control tested. The other simple Clifford-compatible possibility, a spinor sensitive to permutation parity, fails as a universal selector: it makes odd local flux defects favorable in the signed vacuum, and on a cylinder often prefers a nontrivial global loop. No regulator, tuning or loop penalty was added. There is a second independent limitation: noncommuting links generate genuine spin-dependent terms in the squared Dirac operator, so the GC174C flat spectral match is not an operator identity on an arbitrary curved/fluctuating connection. Retain the neutral registry as an explicitly conditional candidate; do not infer correct gravity, zero total stress or dynamical selection.

## 1. Prior work and scope

GC174B/T/U derive local rank four, shared-face holonomy, and a strict positive-harmonic bosonic energy preference for flat independent registry. This last proof was for a weighted connection Laplacian, not the GC174C full Wilson strain. GC174C derives the flat commuting common squared symbol using the actual GC171 code; GC170/171 establish the true spinor winding sign. GC164/170-D0 already show the fermionic internal-ring twist preference; GC172 found negative gravitational stiffness for the simple paired ring towers. GC128 proper counting, GC137 random substrate uniform shear and GC141 relabelling tests do not answer independent internal registry coupling. Catalog/body searches and original records read are in the plan. This is a new *external registry and signed strain* screen, not another ring mass or uniform shear test.

## 2. Representation obstruction: four is not four

The bosonic q is the four-dimensional real subspace sum(q_i)=0 of the five child-volume coordinates. The permutation matrix rho(P) is the standard representation of S5 restricted to that subspace. Dirac spinors have four complex components, and the four Euclidean matrices gamma_mu generate the full complex 4x4 matrix algebra. An **independent internal** transformation U on a spinor in a fixed tangent frame must commute with all gamma_mu, preserving the physical Dirac principal symbol for arbitrary external momentum. Hence U=z I_4, |z|=1. This follows directly because the 16 Clifford products span the matrix algebra (trace orthogonality); commuting with all implies commuting with all matrix units and therefore scalar. The dimension of the commuting algebra is one, not four.

The standard S5 representation is faithful and includes a transposition with eigenvalues (-1,+1,+1,+1). Such a matrix is not scalar in any basis, so it cannot serve as this independent transformation on the existing spinor. A same-dimension comparison of two arrays would be misleading. The numerical commutator linear-system check gives complex nullity 1 using the GC171 gamma matrices. Among all 120 rho(P) in the chosen bases only identity commutes; an invariant basis-independent reason is that a scalar standard-rep element must be identity (not -I; the trace of a standard-rep permutation is fixed labels minus one, >=-1). The numerical nonidentity commutator magnitudes are basis dependent, not physical observables.

For an ordinary one-dimensional unitary representation of S5, all transpositions are conjugate and square to identity; they generate the group. Thus there are exactly two scalar characters: trivial 1, or sign(P). No fitted phase needed. These are **candidate actions of the independent registry**, not new physical conclusions about the spin connection:
- N (neutral): fermion has no independent registry coupling; retains GC171 genuine spin connection. The parent metric can still affect both sectors with the same proper strain weights. At trivial registry this is the natural existing operator, conditional on registry being distinct from tangent orientation.
- S (sign): fermion uses sign(P) I_4 on the same link, reacting to an odd registry permutation on all four spinor components. Algebraically Clifford-compatible but a new postulate. Parity is multiplicative, so local vertex relabeling can be absorbed by the corresponding fermion sign convention.
- Full rho acting on a separate four-dimensional flavor space would be Clifford-compatible on 4 spin x 4 flavor =16 complex components, but changes the determinant multiplicity from four to sixteen and violates the GC174 four-real-scalar vs one-Dirac cancellation count. We do not introduce these flavors.
- Treating rho as an actual orthogonal tangent-frame rotation rather than an independent internal symmetry is a different theory. It needs transformed gamma matrices and a spin lift; determinant -1 is improper orientation, not Spin(4), and even rotations have double-cover ambiguity. The GC171 spin phase demonstrates why the vector return and spinor phase cannot be treated as one representation. This screen does not rule out a future intrinsic geometric spin/Pin construction; it rules out the simple identification of the two four-dimensional spaces at fixed Clifford coefficients. None of the two permissible characters is derived from child-volume counting.

## 3. Common strain when shifts do not commute

Use GC174C notation with r=1. In the GC171 consistent frame the internal antiperiodic Fourier mode k has R=1-cos k and K=i sin k. For external unitary shifts (transport plus translation) define C_mu=(T_mu-T_mu^dagger)/2 and W=sum(1-(T_mu+T_mu^dagger)/2). The ring and external operators commute here because the registry is independent of internal j. For each k set
     
    B = W+t R,
    A = sum_mu gamma_mu C_mu - t gamma5 K,
    D = B + A,  B^dagger=B,  A^dagger=-A.

GC174C scalar squared strain on a specified representation is

    P_B = sum_mu C_mu^dagger C_mu + (W+tR)^2 + t^2 K^dagger K
        = sum_mu C_mu^dagger C_mu + W^2 + t(t I+W) lambda(k).

The second equality needs W to commute with the ring, but not commuting external shifts. It is a positive sum of squares. Holding common external representation fixed formally (e.g. the scalar central-sign diagnostic on both sectors), the exact difference is

    D^dagger D = P_B tensor I_4
       - sum_{mu<nu} [C_mu,C_nu] tensor gamma_mu gamma_nu
       + sum_mu [W,C_mu] tensor gamma_mu .

Here P_B in this expression acts on the external scalar link space only; the physical four bosonic components are *not* four extra spinor flavors. The mixed Clifford terms come from -A²; the [B,A] term arises from multiplying (B-A)(B+A). Ring terms commute with external shifts and gamma5 anticommutes with gamma_mu, so ring commutator terms vanish under our assumptions. Equal twists and commuting shifts give the GC174C equality. On noncommuting links the two remaining terms are generally nonzero, even if a pair is assigned the same central connection. This is precisely why scalar and spinor gauge/curvature spectra need not coincide. Their spin trace vanishes term by term but this is not a log determinant cancellation. In particular one cannot declare paired spectra at finite flux on the strength of the common squared potential. For a real curved spin connection there are additional frame and metric issues beyond this unit regular reference.

GC174U's positive scalar graph trace proof also cannot simply be applied to the full W² term: on a flat multidimensional grid the cross term 2W_mu W_nu includes positive off-diagonal coefficients connecting diagonally separated sites, and cI-P_B need not have nonnegative scalar walk coefficients. The positive energy (sum of squares) does not prove a positive holonomy preference. Below we give an exact restricted case and numerical examples for local noncommuting flux.

## 4. Exact signed holonomy on one external cycle

Take one external direction as a cycle of length L, the other three transverse directions flat and infinite (continuous lattice momenta p_perp on the Brillouin zone). Place total H in S5 on the closing link, hence zero local plaquette flux and a possibly nontrivial global Wilson line. This is a conditional cylinder reference, not the earlier internal ring (n) and not a local defect. Let k=2 pi j/n for B, k=(2 pi j+pi)/n for F (GC171/172), lambda=2(1-cos k). At fixed p_perp the GC174C common squared eigenvalue is a+b*2(1-cos p_x), where

    a=S_perp+W_perp^2+t(t+W_perp)lambda,
    b=1+W_perp+t lambda/2 > 0.

Indeed sin²p_x+(1-cos p_x)²=2(1-cos p_x), and the cross term of W_perp with 1-cos p_x and the mixed ring give b. A holonomy eigenangle theta shifts p_x=(2 pi m+theta)/L. Factor the eigenvalue as (b/rho)(1-2rho cos p_x+rho²), rho=exp[-2 asinh sqrt(a/(4b))]. Product over L allowed external roots of unity gives the difference from theta=0:

    delta_L(theta;k,p_perp)
      = log[(1-2z cos theta+z²)/(1-z)²]
      = log[1+2z(1-cos theta)/(1-z)²],   z=rho^L.

Strictly positive if theta not 0 mod 2pi and a>0. At p_perp=k=0 there is a scalar zero mode, retained in the analysis; the log singularity is integrable in the transverse three-dimensional integral, not removed by a regulator. For the finite blocks below use nonzero spectator momentum and positive a.

Bosonic holonomy eigenangles: for each cycle of permutation length m, its m roots of unity, then remove one trivial eigenangle (sum-zero subspace). Fermion neutral has all angles zero; parity has four theta=pi angles when H is odd. In the same normalization as GC171 use the *real part* of the signed Euclidean Gaussian effective action Gamma=+1/2 logdet P_B - log|det D| = 1/2 logdet P_B - 1/2 logdet(D^dagger D). Thus

    Delta_B(H) = (1/2) sum_{k periodic, alpha=1..4} delta_L(theta_alpha;k,p_perp),
    Delta_F(H) = -2 indicator_odd(H) sum_{k anti} delta_L(pi;k,p_perp).

Both differences are relative to identity holonomy in their own ring sector. Do not compare raw actions in different boundary sectors or declare a true Lorentzian energy. N has Delta_Gamma=Delta_B>0 for every nonidentity H on this cylinder regardless of n,L and p_perp. S gives Delta_B+Delta_F, sign not fixed. At *equal* internal twists, a transposition acts on only one of the four boson components but on all four spinor components through sign. Its signed excess is exactly -3 Delta_B in the commuting sector. For the other two odd classes (4-cycle, 3+2) at most three boson angles are nontrivial, each delta<=delta(pi); hence also negative at equal twists. Even permutations leave F neutral and cost positive. This is not exact cancellation; opposite determinant weight lets the fermionic sign-selective rule overpower the one- or few-mode bosonic penalty. The opposite internal twists of the actual comparison reduce the fermion preference at large L: at fixed n the B k=0 sector is gapless, a~|p_perp|², with positive integrated leading behavior proportional to L^-3 per transverse volume, while theta=pi internal F has finite gap and exponentially suppressed external-loop dependence. This gives eventual positive parity defect excess for this global cycle, not a claim about local contractible flux at long distance or gravitational stiffness.

### Controls and transverse integral

Use t=.5 and r=1 throughout, as actually used in GC171, no mass shift. Three nonzero p_perp probes × n=4,8,12 × L=3,5,9,16,32 × seven cycle classes. Exact product agrees with direct finite momentum sums to 2.06e-14. For transverse integral on [0,pi]^3 normalized by pi^3 (even in each momentum), Gauss-Legendre orders 16,32,64. Report sum over L sites and n internal modes **per unit transverse 3-volume**, not per full 4-volume and not a curvature result. All nonidentity N cylinder differences positive analytically; S shows sign changes, not stable preference across lengths. Table uses order 64, representative transposition:

| n | L | Bosonic excess (=neutral total) | Sign-coupled F excess | Sign-coupled total |
|---:|---:|---:|---:|---:|
| 4 | 3 | .103137 | -.409126 | -.305989 |
| 4 | 9 | .000451768 | -.00105339 | -.000601623 |
| 4 | 16 | .0000540395 | -.0000203367 | +.0000337028 |
| 8 | 3 | .205419 | -.821433 | -.616014 |
| 8 | 5 | .0184690 | -.0736420 | -.0551730 |
| 8 | 16 | .0000591237 | -.000126192 | -.0000670685 |
| 8 | 32 | .00000637892 | -.00000147311 | +.00000490581 |
| 12 | 32 | .00000645604 | -.00000653326 | -.0000000772129 |

Absolute max total change over all integrated cases 16->64: 4.17e-7; 32->64: 6.61e-9. The small n12,L32 crossing is barely negative relative to the two nearly cancelling contributions (Q32 -7.56e-8, Q64 -7.72e-8); no fitted crossover scale inferred. Among 15 (n,L) cases per class, transposition 12 negative/3 positive, 3+2 9/6, and 4+1 11/4. All even nonidentity classes positive. Example n8,L5 class table:

| Cycle type | Bosonic excess | Sign-coupled total |
|---|---:|---:|
| identity | 0 | 0 |
| 2+1+1+1 | .018469 | -.055173 |
| 2+2+1 | .036938 | +.036938 |
| 3+1+1 | .0279913 | +.0279913 |
| 3+2 | .0464602 | -.0271818 |
| 4+1 | .0373597 | -.0362823 |
| 5 | .0467107 | +.0467107 |

A nontrivial global Wilson line is not local curvature. This calculation alone would not rule out local triviality on a simply connected substrate, hence the following controls.

## 5. Tiny full-Wilson noncommuting flux controls

Two active 3x3 periodic directions and two spectator momenta (0.1,0), (pi/2,0), (pi/2,pi/2); n=4 or 8. Direct matrices using actual GC171 gamma constants and t, external links in rho for B and scalar neutral/sign for F. Seven link patterns including gauge-flat chart changes, a global seam, noncommuting flux from one or two swapped links, an even 3-cycle link and seeded random permutations. Each ring mode evaluated independently; no spectator integral for these local-defect controls. All shifts unitary, all scalar spectra positive at the chosen nonzero spectator momenta. The sign-linked spinor has precisely the parity Z2 image of the registry, not the same S5 matrices as B.

Representative n=8, spectator (pi/2,0); dimensionless sum of half logdet differences over two active directions and ring, **not** divided by volume:

| Registry pattern | Nontrivial plaquettes | Delta_B = neutral total | Sign F | Sign total |
|---|---:|---:|---:|---:|
| pure site gauge | 0 | 0 (roundoff) | 0 (roundoff) | 0 |
| global transposition seam | 0 | .961470 | -3.84584 | -2.88437 |
| one local transposition | 2 | .338978 | -1.00306 | -.664084 |
| one local 3-cycle | 2 | .514795 | 0 | +.514795 |
| two transposed links | 4 | .641266 | -1.92475 | -1.28349 |
| random link pattern | 9 | 4.16131 | -1.95339 | +2.20792 |

N: all 30 nontrivial case x n x spectator combinations gave positive bosonic excess (neutral F difference exactly zero); 12 identity or gauge-flat controls zero. S: 18 negative (all the seam / single transposition / double transposition controls), 12 positive (all single 3-cycle / chosen random controls). Thus S fails a general requirement of preferring consistent registry **even for local flux**, not just global winding. This is a pointwise finite-matrix counterexample rather than a full signed energy density/local defect integrated over spectator momenta. N survives these controls, not a proof of positivity for every Wilson graph or physical configuration. At fixed true spin-frame geometry the neutral spinor really does not see independent registry; in an actual moving geometry the two might interact through changes to the metric, coefficients or spin connection. No dynamics inferred.

Gauge-flat scalar excess <=1.99e-13; seam matches exact cylinder formula summed over the second periodic momentum to 1.62e-13. Same-central-representation equal-twist control (one scalar spatial block times I_4; only an auxiliary sign-link identity, **not** changing the bosonic S5 representation) has squared spectrum match <=4.27e-14 for flat links. Nontrivial Z2 plaquette flux produces discrepancy up to .505854 in squared eigenvalues. The explicit spin commutator expansion matches matrices to 3.56e-15. Note a 3-cycle bosonic flux is even and invisible to the sign spinor; the central-only control then has no mismatch, not proof of scalar/spinor equality for a 3-cycle.

## 6. Decision and next gate

The simple historical flat four-mode pairing **can coexist with independent registry** on the consistently transported sector if the spinor is registry-neutral, with the shared GC174C coefficients. It is unnecessary that actual spinor and volume elements exchange labels in the same way merely to share their geometry (metric and proper count). A neutral spinor still has its real tangent spin connection and internal winding; not turning it into a scalar. This is the minimal extension of the actual GC171 spinor, not dialing a free fractional coupling. But whether this independence is natural in a common microscopic geometry remains a **hypothesis**. We cannot use direct parity coupling as a universal vacuum-driven consistency mechanism; a cheap odd defect is a counterexample. We cannot use the identical 4x4 permutation as a general independent spinor transformation; adding four flavors defeats the no-tuning count. We have not proven N globally prefers flatness for the full Wilson operator, nor integrated local defect selection, physical time/registry rearrangement, the signed metric-dependent vacuum energy, the graviton mass, binding or induced G.

Next gate, before D/E or breather production: write one explicit minimal proper-count local action on the existing intrinsic simplex geometry with the neutral independent registry (state exactly which subelements can reconnect; shared parent geometry/clock, same event weights, distinct scalar and spinor transport, local permutation update with no bare energy subtraction). Derive the scalar and spinor operators including noncommuting commutator terms, proper-time kinetics and a signed local-defect cost, rather than assume the Wilson stencil or global energy minimization. If this cannot be done without inserting arbitrary new structure, pause this route. If it can, do a deliberately small matched metric/connection response test before committing to expensive simulations; **GC172's wrong-sign result remains binding for its own construction**, and nothing here establishes a different sign. Do not deduce attractive gravity from the sign of an internal transport defect. The neutral registry does not abolish absolute vacuum stress or automatically supply a localized massive excitation. Regulator-free same-mode count remains a design constraint, not a proven particle theory.

Compute: one process and numerical thread; 6.046875 CPU seconds (0.001680 core-hours) Windows 11, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1. All seven preplanned algebraic/numerical checks passed; sign failures of S are findings, not failed validation. No production gravity run. Reproduction: `python src/exgc174v.py results/EX-GC174/EX-GC174V_desk.json` from repository root; imports existing exgc171 gamma matrices and exgc174t permutation basis/helpers. Full compact numerical record includes all pointwise and quadrature comparisons and matrices' diagnostics. No criteria changed after output. PI closure pending.
