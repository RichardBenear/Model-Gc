"""EX-GC182 scorer: applies the forecasts frozen in the explore/LOG.md row (commit 388b3bdf) unchanged.
P/(eps^2 V) = 2 B k^2 + C k^4 solved exactly from n = 1, 2; 1/(4G) = 16 pi B; R = eta / (16 pi B).
python src/exgc182_score.py -> results/EX-GC182/EX-GC182_score.json"""
import json
from pathlib import Path
import numpy as np
r = json.loads(Path('results/EX-GC182/EX-GC182_results.json').read_text()); pl = r['plan']; eps = pl['eps']
def BC(run, pol):
    d = run[pol]; V = run['V']; k1, k2 = d['1']['k'], d['2']['k']
    y = np.array([d['1']['P'], d['2']['P']]) / (eps ** 2 * V); A = np.array([[2 * k1 ** 2, k1 ** 4], [2 * k2 ** 2, k2 ** 4]])
    B, C = np.linalg.solve(A, y); return float(B), float(C), float(d['uni'] / (eps ** 2 * V))
out = dict(per_run={})
for key, run in r['runs'].items():
    out['per_run'][key] = {pol: dict(zip(('B', 'C', 'uniform'), BC(run, pol))) for pol in ('cross', 'plus')}
rk = [k for k in out['per_run'] if k.startswith('random')]
Bc = np.array([out['per_run'][k]['cross']['B'] for k in rk]); Bp = np.array([out['per_run'][k]['plus']['B'] for k in rk])
rat = Bc / Bp - 1; n = len(rk); se = lambda a: float(a.std(ddof=1) / np.sqrt(len(a)))
Bm = np.concatenate([Bc, Bp]).mean(); eta = pl['eta_EXGC181']['random']
g = out['per_run'].get('grid')
out['random'] = dict(n=n, B_cross=(float(Bc.mean()), se(Bc)), B_plus=(float(Bp.mean()), se(Bp)), cross_over_plus_minus1=(float(rat.mean()), se(rat)),
                     inv4G=float(16 * np.pi * Bm), R=float(eta / (16 * np.pi * Bm)),
                     R_per_sample=[float(eta / (16 * np.pi * (a + b) / 2)) for a, b in zip(Bc, Bp)],
                     uniform_cross=float(np.mean([out['per_run'][k]['cross']['uniform'] for k in rk])),
                     uniform_plus=float(np.mean([out['per_run'][k]['plus']['uniform'] for k in rk])))
out['F0'] = bool(all(v[p]['B'] > 0 for v in out['per_run'].values() for p in ('cross', 'plus')))
out['F1'] = bool(abs(rat.mean()) <= 3 * se(rat))
out['F2'] = bool(0.8 <= out['random']['R'] <= 1.25)
if g:
    out['grid'] = dict(B_cross=g['cross']['B'], B_plus=g['plus']['B'], cross_over_plus_minus1=g['cross']['B'] / g['plus']['B'] - 1,
                       R_vs_eta_orientations={o: e / (16 * np.pi * (g['cross']['B'] + g['plus']['B']) / 2) for o, e in pl['eta_EXGC181']['grid'].items()},
                       uniform_cross=g['cross']['uniform'], uniform_plus=g['plus']['uniform'])
    out['F3'] = bool(abs(out['grid']['cross_over_plus_minus1']) > 0.10)
out['cpu_core_h'] = r['cpu_s'] / 3600
Path('results/EX-GC182/EX-GC182_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps({k: v for k, v in out.items() if k != 'per_run'}, indent=1))
