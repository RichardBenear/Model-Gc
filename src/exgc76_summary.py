"""EX-GC76 summary: score P1-P4 and checks C3-C5 from results/EX-GC76/*.json. EXPLORATORY."""
import json
from pathlib import Path
import numpy as np
import os
ROOT = Path(__file__).resolve().parents[1]; R = Path(os.environ.get('EXGC76_OUT', ROOT / 'results/EX-GC76'))
J = lambda n: json.loads((R / f'{n}.json').read_text())
run = {n: J(n) for n in ('rest_c', 'rest_0', 'mov_c4', 'mov_c3', 'mov_0')}
WINDOWS = (0.,) if run["rest_c"]["T"] < 4 else (0., 2.)
U = run['mov_c4']['u']; D = run['rest_c']['d']; KAP = run['rest_c']['kappa']


def series(c, z, k):
    t = np.array([r['t'] for r in run[c]['rows']]); a = np.array([r['Py'][k] for r in run[c]['rows']]); b = np.array([r['Py'][k] for r in run[z]['rows']])
    return t, a - b


def F1(c, z, k=0, tmin=0.):
    t, y = series(c, z, k); m = t >= tmin - 1e-9; return float(np.polyfit(t[m], y[m], 2)[1])   # run's estimator: linear coefficient


out = {}
for win in WINDOWS:
    f0 = F1('rest_c', 'rest_0', 0, win); f4 = F1('mov_c4', 'mov_0', 0, win); f3 = F1('mov_c3', 'mov_0', 0, win)
    R4 = f4 / f0 / np.sqrt(1 - U * U); R3 = f3 / f0 / np.sqrt(1 - U * U); s = R4 - R3
    out[f'tmin{win:g}'] = dict(F1_rest=f0, F1_4=f4, F1_3=f3, R4=R4, R3=R3, slope=s, lam_star=4 + (R4 - 1) / abs(s))
m = out['tmin0']
t = np.array([r['t'] for r in run['mov_0']['rows']]); cx = np.array([r['c_lo'][0] for r in run['mov_0']['rows']]); vE = float(np.polyfit(t, cx, 1)[0])
m['vE'] = vE; m['R4_E'] = m['F1_4'] / m['F1_rest'] / np.sqrt(1 - vE * vE)
Q0 = run['rest_c']['charges_init']['Q'][0]; newton = KAP * Q0 ** 2 / (4 * np.pi * D ** 2)
out['P1'] = dict(value=m['lam_star'], pred=4.186, tol=0.06, pass_=bool(abs(m['lam_star'] - 4.186) <= 0.06))
out['P2'] = dict(value=m['R4'], band=[1.006, 1.018], pass_=bool(1.006 <= m['R4'] <= 1.018), H_GR=bool(abs(m['R4'] - 1) <= 0.004))
out['P3'] = dict(value=m['slope'], pred=-0.038, tol=0.006, pass_=bool(abs(m['slope'] + 0.038) <= 0.006))
out['P4'] = dict(value=m['F1_rest'] / newton, newton=newton, pred=0.93, tol=0.05, pass_=bool(abs(m['F1_rest'] / newton - 0.93) <= 0.05))
out['reading'] = 'stress-free' if m['R4'] <= 1.004 else 'lattice charges' if m['R4'] >= 1.006 else 'inconclusive'
out['C3'] = {c: run[c]['init'][-1]['res_f'] if run[c]['init'] else None for c in run}
out['C4'] = {c: float(max(abs(r['H'] / run[c]['rows'][0]['H'] - 1) for r in run[c]['rows'])) for c in ('rest_0', 'mov_0')}
out['C5'] = {c: F1(c, z, 1) / -F1(c, z, 0) for c, z in (('rest_c', 'rest_0'), ('mov_c4', 'mov_0'), ('mov_c3', 'mov_0'))}
out['cpu_s'] = {c: run[c]['cpu_s'] for c in run}; out['cpu_h_total'] = sum(out['cpu_s'].values()) / 3600
out['platform'] = run['rest_c'].get('_meta')
(R / 'summary.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
