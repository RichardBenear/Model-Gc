"""EX-GC182 Amendment 1 analysis (post hoc; frozen scores in EX-GC182_score.json are kept unchanged).
For each run and polarisation, P_n/eps^2 at eps 0.02 (original) and 0.01 (amendment); Richardson to eps -> 0:
P0 = (4 P(0.01)/0.01^2 - P(0.02)/0.02^2) / 3; check with eps 0.005 where available. Then B, C from n = 1, 2 as before.
python src/exgc182_amend_score.py -> results/EX-GC182/EX-GC182_amend1_score.json"""
import json
from pathlib import Path
import numpy as np
r0 = json.loads(Path('results/EX-GC182/EX-GC182_results.json').read_text()); r1 = json.loads(Path('results/EX-GC182/EX-GC182_amend1.json').read_text())
pl = r0['plan']; eta = pl['eta_EXGC181']
def p(run, pol, nn, eps): return run[pol][nn]['P'] / (eps ** 2 * run['V'])
def BC(y1, y2, k1, k2): return np.linalg.solve(np.array([[2 * k1 ** 2, k1 ** 4], [2 * k2 ** 2, k2 ** 4]]), np.array([y1, y2]))
out = dict(per_run={})
for key, run in r0['runs'].items():
    a = r1['runs'].get(f'{key}_eps0.01'); c = r1['runs'].get(f'{key}_eps0.005')
    if a is None: continue
    d = {}
    for pol in ('cross', 'plus'):
        k1, k2 = run[pol]['1']['k'], run[pol]['2']['k']; e = {}
        for nn in ('1', '2'):
            e[nn] = dict(p02=p(run, pol, nn, 0.02), p01=p(a, pol, nn, 0.01))
            e[nn]['p0'] = (4 * e[nn]['p01'] - e[nn]['p02']) / 3
            if c is not None:
                e[nn]['p005'] = p(c, pol, nn, 0.005); e[nn]['p0_from_01_005'] = (4 * e[nn]['p005'] - e[nn]['p01']) / 3
        B, C = BC(e['1']['p0'], e['2']['p0'], k1, k2); d[pol] = dict(B=float(B), C=float(C), P=e)
        if c is not None:
            B2, _ = BC(e['1']['p0_from_01_005'], e['2']['p0_from_01_005'], k1, k2); d[pol]['B_from_01_005'] = float(B2)
    out['per_run'][key] = d
rk = [k for k in out['per_run'] if k.startswith('random')]
Bc = np.array([out['per_run'][k]['cross']['B'] for k in rk]); Bp = np.array([out['per_run'][k]['plus']['B'] for k in rk])
se = lambda v: float(v.std(ddof=1) / np.sqrt(len(v))); Bm = np.concatenate([Bc, Bp]).mean(); rat = Bc / Bp - 1
out['random'] = dict(n=len(rk), B_cross=(float(Bc.mean()), se(Bc)), B_plus=(float(Bp.mean()), se(Bp)), cross_over_plus_minus1=(float(rat.mean()), se(rat)),
                     inv4G=float(16 * np.pi * Bm), R=float(eta['random'] / (16 * np.pi * Bm)),
                     R_per_sample=[float(eta['random'] / (8 * np.pi * (a + b))) for a, b in zip(Bc, Bp)])
g = out['per_run'].get('grid')
if g: out['grid'] = dict(B_cross=g['cross']['B'], B_plus=g['plus']['B'], cross_over_plus_minus1=g['cross']['B'] / g['plus']['B'] - 1,
                         R_vs_eta={o: e / (8 * np.pi * (g['cross']['B'] + g['plus']['B'])) for o, e in eta['grid'].items()})
out['cpu_core_h_amend'] = r1['cpu_s'] / 3600
Path('results/EX-GC182/EX-GC182_amend1_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps({k: v for k, v in out.items() if k != 'per_run'}, indent=1))
