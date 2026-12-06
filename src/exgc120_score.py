"""EX-GC120 scorer (frozen predictions in spec/EX-GC120_plan.md) -> results/EX-GC120/EX-GC120_results.json.
Primary S/A = mean of the two cut parities at N 28 (the plan's production grid; parity agreement is E4). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc119 import weights
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC120'
R = {(round(r['m'], 3), r['N'], r['L']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
L = lambda m: 160 if m <= 0.15 + 1e-9 else (120 if m <= 0.3 + 1e-9 else 100)
g119 = json.loads((ROOT / 'results/EX-GC119/EX-GC119_results.json').read_text())['designs']
a6, a4 = dict(weights('M6')), dict(weights('M4ln')); t = 0.5282150762416646
D = dict(M6=weights('M6'), M4ln=weights('M4ln'), both=weights('both'), tuned=[(m, t * a6[m] + (1 - t) * a4[m]) for m in a6])
F0 = dict(M6=g119['M6']['F0'], M4ln=g119['M4ln']['F0'], both=g119['both']['F0'], tuned=1.781070855095704e-4)


def S(fl, s=1.0, N=28, par=('SA_even', 'SA_odd')):
    return sum(w * np.mean([R[(round(m * s, 3), N, L(m * s))][p] for p in par]) for m, w in fl)


res = {}
for d, fl in D.items():
    st = sum(w * m * m * np.log(m * m) for m, w in fl); c1, c05 = st / (12 * np.pi), st / 4 / (12 * np.pi)
    s1, s05 = S(fl), S(fl, 0.5)
    res[d] = dict(S_mu01=s1, S_mu005=s05, cont_mu01=c1, fourpiF0=4 * np.pi * F0[d], E1_dev=s1 / (4 * np.pi * F0[d]) - 1,
                  ratio=s05 / s1, dev_cont_mu01=s1 / c1 - 1, dev_cont_mu005=s05 / c05 - 1,
                  parity=S(fl, par=('SA_odd',)) / S(fl, par=('SA_even',)) - 1,
                  grid_mu01=S(fl, N=40) / s1 - 1, grid_mu005=S(fl, 0.5, N=40) / s05 - 1)
sc = ('M6', 'M4ln', 'both')
E1 = dict(pass_=all(abs(res[d]['E1_dev']) <= 0.10 for d in sc))
E2 = dict(pass_=all(abs(res[d]['ratio'] / 0.25 - 1) <= 0.08 for d in sc))
E3 = dict(pass_=all(abs(res[d]['dev_cont_mu005']) < abs(res[d]['dev_cont_mu01']) for d in sc))
E4 = dict(pass_=all(abs(res[d]['parity']) <= 0.02 for d in sc))
l = R[(0.05, 28, 200)]; l0 = R[(0.05, 28, 160)]
Ldev = max(abs(l[p] / l0[p] - 1) for p in ('SA_even', 'SA_odd'))
S1 = dict(L_dev_single=Ldev, pass_=bool(Ldev < 0.005 and all(abs(res[d][k]) < 0.01 for d in sc for k in ('grid_mu01', 'grid_mu005'))))
f = lambda m: m * m * np.log(m * m); ms = [0.05, 0.1, 0.2]; y = [np.mean([R[(m, 40, L(m))][p] for p in ('SA_even', 'SA_odd')]) for m in ms]
alpha = float(np.linalg.solve(np.c_[np.ones(3), [f(m) for m in ms], [m * m for m in ms]], y)[1])
single = {f'{m:.3f}': R[(m, 28, L(m))]['SA_even'] for m in sorted({k[0] for k in R})}
cpu = sum(r['cpu_s'] for r in R.values()) / 3600
out = dict(designs=res, E1=E1, E2=E2, E3=E3, E4=E4, S1=S1, alpha_per_KS=alpha, alpha_cont=2 / (24 * np.pi), single_SA_even_N28=single, cpu_h=cpu)
(OUT / 'EX-GC120_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S1', 'E1', 'E2', 'E3', 'E4'): print(k, 'pass' if out[k]['pass_'] else 'FAIL')
for d, v in res.items(): print(d, {k: round(x, 6) if abs(x) > 1e-3 else float(f'{x:.4g}') for k, x in v.items()})
print('alpha', alpha, 'cont', 2 / (24 * np.pi), 'L dev', Ldev, 'cpu_h', cpu)
