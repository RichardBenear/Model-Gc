"""EX-GC99 Stage A: covariant powers (count variables, metric -N^2 dt^2 + N^-2 dx^2) against the single counting rule
U: c = 1 + l + d(p-1). Plan: spec/EX-GC99_plan.md. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import sympy as sp
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC99'; OUT.mkdir(parents=True, exist_ok=True)
N, b, a = sp.symbols('N b a', positive=True)
U = lambda l, p, d: 1 + l + d * (p - 1)

def cov_power(nder, fields_delta, d):
    """sqrt(-g) H-weight: (1-d) + spatial derivatives + sum of field scaling weights (half-density fermion: d/2)."""
    return (1 - d) + nder + sum(fields_delta)

def maxwell(d):
    """Covariant Maxwell powers from L = -1/4 sqrt(-g) F^2, g = diag(-N^2, N^-2,...): electric part
    -1/2 sqrt(-g) g^00 g^ii F_0i^2 = 1/2 c_E Adot^2, so with canonical Pi = c_E Adot, H_E = 1/2 Pi^2 / c_E;
    magnetic part 1/2 sqrt(-g) g^ii g^jj F_ij^2 = H_B."""
    sq, g00, gii = N * N ** (-d), -N ** -2, N ** 2
    cE = sp.simplify(-sq * g00 * gii); wE = 1 / cE; wB = sp.simplify(sq * gii ** 2)
    pw = lambda w: sp.simplify(sp.expand_log(sp.log(w), force=True) / sp.log(N))
    return pw(wE), pw(wB)

out = {}
for d in (1, 2, 3):
    r = {}
    fer = dict(mass=(cov_power(0, [d / sp.Integer(2)] * 2, d), U(0, 1, d)),
               hop=(cov_power(1, [d / sp.Integer(2)] * 2, d), U(1, 1, d)),
               link_phase=(cov_power(1, [d / sp.Integer(2)] * 2, d), U(1, 1, d)),
               contact4=(cov_power(0, [d / sp.Integer(2)] * 4, d), U(0, 2, d)),
               contact6=(cov_power(0, [d / sp.Integer(2)] * 6, d), U(0, 3, d)))
    pE, pB = maxwell(d); ac = sp.Rational(3 - d, 2)
    gauge = dict(E2=(sp.simplify(pE + 2 * ac), U(1, 1, d)), B2=(sp.simplify(pB - 2 * ac), U(1, 1, d)),
                 E2_raw=str(pE), B2_raw=str(pB), speed2_raw=str(sp.simplify(pE + pB)))
    # KG: L = sqrt(-g)[1/2 N^-2 phidot^2 - 1/2 N^2 (grad phi)^2 - 1/2 m^2 phi^2]; pi = N^(-1-d) phidot; rescale phi -> N^b phi
    kg = dict(pi2=1 + d - 2 * b, grad=3 - d + 2 * b, mass=1 - d + 2 * b)
    kgU = dict(pi2=U(0, 1, d), grad=U(1, 1, d), mass=U(0, 1, d))
    sol = sp.solve([sp.Eq(kg[k], kgU[k]) for k in kg], b, dict=True)
    r['fermion'] = {k: dict(cov=str(v[0]), U=str(v[1]), match=bool(sp.simplify(v[0] - v[1]) == 0)) for k, v in fer.items()}
    r['gauge'] = {k: (dict(cov=str(v[0]), U=str(v[1]), match=bool(sp.simplify(v[0] - v[1]) == 0)) if isinstance(v, tuple) else v) for k, v in gauge.items()}
    r['KG'] = dict(cov={k: str(v) for k, v in kg.items()}, U={k: str(v) for k, v in kgU.items()},
                   grad_minus_mass_cov=str(sp.simplify(kg['grad'] - kg['mass'])), grad_minus_mass_U=str(kgU['grad'] - kgU['mass']),
                   b_solutions=[str(s) for s in sol], U_speed2=str(kgU['pi2'] + kgU['grad']), U_speed_exponent=str(sp.Rational(kgU['pi2'] + kgU['grad'], 2)),
                   cov_speed2=str(sp.simplify(kg['pi2'] + kg['grad'])), U_rest_redshift_pi2_plus_mass=str(kgU['pi2'] + kgU['mass']),
                   cov_rest_pi2_plus_mass=str(sp.simplify(kg['pi2'] + kg['mass'])))
    r['A3_simplex_sites'] = dict(contact4=U(0, 2, d), contact6=U(0, 3, d))   # R1 weight N^s for s sites -> s = U power
    out[f'd={d}'] = r
A1 = all(v['match'] for D in out.values() for v in D['fermion'].values()) and all(D['gauge'][k]['match'] for D in out.values() for k in ('E2', 'B2'))
A2 = all(D['KG']['b_solutions'] == [] and D['KG']['grad_minus_mass_cov'] == '2' and D['KG']['grad_minus_mass_U'] == '1' and D['KG']['U_speed_exponent'] == '3/2' for D in out.values())
out['A1_pass'] = A1; out['A2_pass'] = A2
(OUT / 'EX-GC99_stageA.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
