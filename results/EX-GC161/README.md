# EX-GC161 — Can GC08 frames supply a microscopic vacuum?

21 December 2026 · Codex · Exploratory desk calculation · No production simulation or PI closure

**Decision.** Defer a full build. Ordinary bosonic fluctuations alone fail the first continuum supertrace condition. The single-cell spectrum does not determine the statistics of collective excitations or the induced Newton constant. A physical microscopic cutoff remains a separate hypothesis.

## Candidate and assumptions

Use the [GC08 lift rule](../EX-GC08/EX-GC08_note.md) on a three-dimensional cubic graph. Each site carries one of the 24 proper cube orientations. A local move changes the orientation by 90° or 120° and must preserve short-lift composition with every neighbour. An adjacent half-turn is excluded. The energy counts disagreeing bonds once.

I added a quantum transition amplitude to the classical rule. In the allowed configuration basis the candidate Hamiltonian is

$$H=J\sum_{\langle i,j\rangle}(1-\delta_{R_i,R_j})-t A_{\rm allowed}.$$

Here the first term is diagonal and the second connects distinct configurations by one allowed move. The graph, time evolution, positive mismatch scale $J$ and common hopping amplitude $t$ are supplied. No Einstein term, Newton constant, fermionic sign or particle mass was inserted. The aligned configuration minimizes the classical cost. The many-body quantum ground state is unknown.

## Reproducible one-site test

Run [frame_check.py](frame_check.py) with Python 3 and NumPy. It prints [spectrum.json](spectrum.json). Gaps are in units of J, rounded to seven decimal places before grouping. No random inputs are used.

Fix six neighbours at identity. Of the 24 orientations, 15 remain (identity, six quarter turns and eight third turns). For positive-scalar unit quaternion representatives, the scalar part of the relative lift is their dot product. A strictly positive dot product between distinct states implements the allowed move in this fixed environment. The graph has 62 undirected edges. At zero hopping the 14 excited states each cost $6J$. The code checks the degrees and both the trace and the second spectral moment $\mathrm{tr}(H^2)$.

| Gap at $t/J=0.1$ in units of J | Multiplicity |
|---:|---:|
| 5.3519533 | 1 |
| 5.7700675 | 3 |
| 6.0267149 | 1 |
| 6.1262227 | 3 |
| 6.1823780 | 3 |
| 6.2262227 | 2 |
| 6.3262227 | 1 |

The ground energy is −0.0262227331 J. The archive also includes the unmixed and 0.01 controls. **A local gap is insufficient to identify a propagating species, spin or rest mass.** In particular the 14 excited states cannot be substituted into a particle supertrace.

## Continuum supertrace and induced gravity

For an effective relativistic spectrum, take the supertrace with bosonic degrees positive and fermionic degrees negative. The cancellation screen used in [GC118](../EX-GC118/EX-GC118_note.md) includes

$$\mathrm{STr}(1)=\mathrm{STr}(M^2)=\mathrm{STr}(M^4)=0.$$

A nonempty spectrum consisting solely of ordinary positive-norm bosonic modes has a positive first sum, independent of the masses. **That approximation fails.** A full frame-and-knot spectrum has yet to be derived, so its three sums are undetermined. The earlier signed regulator weights cannot be interpreted as a measured population of physical excitations.

In the four-dimensional one-loop continuum comparison, cancellation of the divergent Einstein coefficient additionally requires the statistics-weighted sums of $k_1$ and $k_1 m^2$ to vanish. Here $k_1$ includes the component trace of the curvature coefficient per field. See [Visser, Table 1 and Eqs. 35–36](https://arxiv.org/pdf/gr-qc/0204062). The entries below include the statistics sign.

| Minimal field | Signed component count | Signed curvature coefficient |
|---|---:|---:|
| Real scalar | +1 | +1/6 |
| Weyl fermion | −2 | +1/6 |
| Dirac fermion | −4 | +1/3 |

As a control, four real scalars and one Dirac fermion of equal mass cancel all three ordinary sums, yet their signed curvature coefficient is $4/6+1/3=1$. This example demonstrates why mass balance alone cannot establish regulator-independent induced gravity. It does not assign these couplings to frame excitations.

**No numerical value or sign for the model's $1/G$ follows here.** The fixed graph Hamiltonian lacks a prescription for responding to a varying metric. With a physical shortest spacing, a finite dependence on that scale could be meaningful. That route needs a derived metric response, positive gravitational stiffness, agreement between independent gravitational channels and control of preferred lattice directions. Separate physical spacing from numerical resolution. The [GC160 corner result](../EX-GC160/EX-GC160_note.md) supplies no evidence for a physical substructure.

## Next decision

1. Check whether the allowed many-body histories can select a fermionic exchange phase. [GC12](../EX-GC12/EX-GC12_note.md) demonstrated knot persistence and [GC13](../EX-GC13/EX-GC13_note.md) related exchange and rotation loops. The unsigned hopping used here supplies no minus sign for those loops. Record any additional phase choice as an assumption.
2. Derive how a slow deformation changes the microscopic Hamiltonian and measure. If several prescriptions are possible, identify what distinguishes them before calculating curvature.
3. Look for a symmetry fixing the excitation spectrum and its statistics. Test continuum cancellation only with derived species. For a physical cutoff, instead require independent long-wavelength predictions at fixed microscopic parameters.

This is a retrospective exploratory record. It changes no earlier scores or closure decisions.
