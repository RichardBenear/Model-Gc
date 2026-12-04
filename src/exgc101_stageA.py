"""EX-GC101 Stage A: U-geometric (every lattice variable a count on a k-cell; weight = lapse x proper volume of support x
product of proper densities (count / proper k-measure) x N per proper derivative) against covariant powers, d = 1, 2, 3.
Covariant Maxwell from L = -1/4 sqrt(-g) F^2 with canonical E (flux) and B (holonomy). Plan: spec/EX-GC101_plan.md.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import sympy as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc99_stageA import maxwell, cov_power     # covariant Maxwell powers (from the action) and fermion count powers
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC101'; OUT.mkdir(parents=True, exist_ok=True)
N, h = sp.symbols('N h', positive=True)

def geo(d, counts, nder):
    """counts: list of k (cell dimension) for each count factor; nder: number of proper derivatives."""
    w = N * (h / N) ** d                                  # lapse x proper volume of the support
    for k in counts: w *= 1 / (h / N) ** k               # each count -> proper density on its k-cell
    w *= (N / h) ** nder                                  # proper derivatives
    p = sp.simplify(sp.expand_log(sp.log(w.subs(h, 1)), force=True) / sp.log(N))
    return sp.nsimplify(p)

out = {}
for d in (1, 2, 3):
    pE, pB = maxwell(d)
    rows = dict(mass=(geo(d, [d], 0), cov_power(0, [sp.Rational(d, 2)] * 2, d)),
                hop=(geo(d, [d], 1), cov_power(1, [sp.Rational(d, 2)] * 2, d)),
                contact4=(geo(d, [d, d], 0), cov_power(0, [sp.Rational(d, 2)] * 4, d)),
                contact6=(geo(d, [d, d, d], 0), cov_power(0, [sp.Rational(d, 2)] * 6, d)),
                E2_flux=(geo(d, [d - 1, d - 1], 0), pE),
                B2_holonomy=(geo(d, [2, 2], 0), pB))
    out[f'd={d}'] = {k: dict(geo=str(a), cov=str(b), match=bool(sp.simplify(a - b) == 0)) for k, (a, b) in rows.items()}
    out[f'd={d}']['U_literal_E2'] = 2; out[f'd={d}']['A2_differs'] = bool(sp.simplify(pE - 2) != 0)
out['A1_pass'] = all(v['match'] for D in ('d=1', 'd=2', 'd=3') for k, v in out[D].items() if isinstance(v, dict))
out['A2_pass'] = out['d=1']['A2_differs'] and out['d=2']['A2_differs'] and not out['d=3']['A2_differs']
(OUT / 'EX-GC101_stageA.json').write_text(json.dumps(out, indent=1) + '\n')
for D in ('d=1', 'd=2', 'd=3'): print(D, {k: (v['geo'], v['cov']) for k, v in out[D].items() if isinstance(v, dict)})
print('A1', out['A1_pass'], 'A2', out['A2_pass'])
