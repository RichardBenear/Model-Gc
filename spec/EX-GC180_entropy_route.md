# EX-GC180: the entropy (Padmanabhan / Jacobson) route mapped onto the counted vacuum (desk note, no run)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

Date 2026-12-24. Request: "The Padmanabhan entropy idea is interesting. Go ahead and check that." (Richard, 15:57 UTC).
CVM, our construction. This note checks each ingredient of the argument against committed records. Most were already
tested; no new run was needed to find that out.

## Conclusion first

- **On this route the sign problem disappears and is replaced by a covariance problem.** Padmanabhan's (and
  Jacobson's) G is set by the entropy per area, which is positive for physical positive-norm fields with no PV partners.
  The obstruction of R0–R0d (negative conformal term needs negative weights) does not arise.
- **The physical entropy per area is not isotropic on our lattices, and it doesn't match the induced G.** GC38A found
  the cutoff part of S/A changes with the cut's orientation, and S/A over 1/4G is 2.0–4.8. GC120 found the physical-only
  S/A is about 0.19 per field, lattice-dominated. Only the universal (PV-finite) part equals 1/4G (GC38A to 0.5 %,
  GC120 to 0.4 % at μ 0.05).
- **The one ingredient nobody has tested is the dynamical postulate itself**, dV/dt = L_P²(N_sur − N_bulk). It is a
  rate law, not the entropy stationarity that GC159 searched for (and found no rule forcing). A counted rule that creates
  cells at this rate would give the homogeneous Friedmann sector with Λ as the integration constant, matching GC121 and
  GC179's number = volume reading. But as a postulate it is close to a rewrite of the Raychaudhuri equation. It explains
  the sign only if a local rule produces it.

## Ingredient by ingredient

| Padmanabhan's ingredient | what our records say | status |
|---|---|---|
| N_sur = A/L_P²: area-law degrees of freedom with the gravitational G | universal part = 1/4G (GC38A 0.5 %, GC120 ≤ 3.7 %, PV-weighted); physical cutoff part orientation-dependent, 2–4.8 × 1/4G (GC38A), ≈ 0.19 per field (GC120) | **partly**: right sign, not isotropic, G differs from the induced G |
| horizon temperature T = H/2π (Bisognano–Wichmann / Unruh) | lattice entanglement Hamiltonian is a boost generator to 0.99 (GC38B) | **yes** (static version) |
| N_bulk from the Komar energy, ∝ (ρ + 3p) V | the counted matter coupling sources ρ + 3p (GC37B, GC85) | **yes** |
| the postulate dV/dt = L_P²(N_sur − ε N_bulk), with a sign choice ε for decelerating matter | not tested; GC159 tested a different target (entropy stationarity), and GC39A's entanglement equilibrium failed (responses ∝ l², sign depends on how fixed volume is defined) | **open** |

## What would be new

1. **Isotropy of physical entanglement on the random substrate.** A Poisson–Delaunay substrate is statistically
   isotropic. If physical-only S/A has no orientation dependence there, the entropy route has a positive, covariant G
   from physical fields alone. Neither GC38A (regular Y1 lattice) nor GC120 (Kogut–Susskind lattice) tested this.
   It needs a spatial Delaunay fermion Hamiltonian, which we have not built; the GC137/147 engines are 4D Euclidean. Cost
   unknown; estimate first.
2. **A local creation rule realising the postulate.** Cells created where the surface count exceeds the bulk count. In
   the homogeneous sector this is Friedmann by construction, so it has value only if the rule is local (no global
   Hubble horizon) and is checked on an inhomogeneous case. That is a design problem, not a run.

## Caveats from the literature

Padmanabhan's derivation (arXiv 1206.4916) needs the ε sign choice for ordinary (decelerating) matter, and it uses the
Hubble horizon's area and temperature, which are global. Follow-ups (arXiv 1207.3515, 1304.3054) generalise it but
keep the postulate. Jacobson's 1995 derivation is local, but it assumes local equilibrium and a universal η. GC39A is
our test of that, and it failed on the lattice.
