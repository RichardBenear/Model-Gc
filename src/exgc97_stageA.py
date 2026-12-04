"""EX-GC97 Stage A: counting-rule (R1) weights vs covariant weights in the counted metric ds^2 = -N^2 dt^2 + N^-2 dx^2
(d spatial dimensions), for slowly varying N, in count-normalised (half-density) variables.

Covariant weight of a Hamiltonian term, per coordinate time and coordinate cell, for uniform N:
  sqrt(-g) = N^(1-d); each spatial derivative (local length dx/N) gives N; each fermion field in half-density variables
  psi = (sqrt(gamma))^(-1/2) psi~ = N^(d/2) psi~ gives N^(d/2); the Dirac time-derivative term psi^dag d_t psi carries
  sqrt(-g) e^t N^d = N^(1-d) N^-1 N^d = 1, so the canonical structure is N-free (as in 89) and N sits only in H.
  => covariant power = (1 - d) + (#spatial derivatives) + (d/2)(#fermion fields).
R1 power = number of distinct sites the term touches.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import sympy as sp

d = sp.Symbol('d')
def cov(nderiv, nferm):
    return (1 - d) + nderiv + sp.Rational(1, 2) * d * nferm

terms = [  # name, spatial derivatives, fermion fields, sites touched by the natural lattice event
    ('Dirac hop', 1, 2, 2), ('Dirac mass', 0, 2, 1), ('U(1) link phase on a hop', 1, 2, 2),
    ('on-site four-fermion contact', 0, 4, 1), ('two-site four-fermion contact (cell / nearest neighbour)', 0, 4, 2),
    ('on-site six-fermion contact', 0, 6, 1)]
out = {}
for D in (1, 3):
    rows = []
    for name, nd, nf, sites in terms:
        c = int(cov(nd, nf).subs(d, D)); rows.append(dict(term=name, covariant_power=c, R1_power=sites, m=sites - c))
    out[f'd={D}'] = rows
    print(f'd = {D}'); [print('  %-55s cov N^%d  R1 N^%d  m %+d' % (r['term'], r['covariant_power'], r['R1_power'], r['m'])) for r in rows]
gen = sp.simplify(1 - cov(0, sp.Symbol('n')))
print('on-site n-fermion contact: m =', gen, '; in 3D:', gen.subs(d, 3), '; in 1D:', gen.subs(d, 1))
out['onsite_contact_m'] = str(gen)
# Skyrme / bosonic sigma-model terms: unit-norm field, no count normalisation; covariant powers for comparison
sk = {'quadratic kinetic (pi^2 form, H)': 'N^4 (needs pi measured per local volume: N^3 per pi)',
      'quadratic gradient': 'N^0', 'quartic gradient': 'N^2', 'quartic kinetic': 'N^2 x (pi-dependent)'}
out['skyrme_covariant'] = sk
Path(__file__).resolve().parents[1].joinpath('results/EX-GC97').mkdir(parents=True, exist_ok=True)
(Path(__file__).resolve().parents[1] / 'results/EX-GC97/EX-GC97_stageA.json').write_text(json.dumps(out, indent=1) + '\n')
