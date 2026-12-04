"""EX-GC96 separate recomputation from the raw records (not through exgc96_score): Q_p from the stored momentum rates,
M_i from the stored boost momenta, convergence orders from successive-pair slopes and a three-parameter fit, the pair ratio
from the stored half-box rates. Shared dependency: the records themselves (produced by src/exgc96.py).
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC96'; REC = OUT / 'records'
R = {p.stem: json.loads(p.read_text()) for p in REC.glob('*.json')}
HS = [0.2, 0.15, 0.12, 0.1]; out = {}
def one(h, b):
    r = R[f'single_h{h:g}_{b}']; F = r['F']
    Qp = (F['-0.0001_0.005'] - F['0.0001_0.005']) / 2e-4
    m = {u: r['boost'][u]['P_x'] / (u_ * (1 - u_ ** 2) ** -0.5) for u, u_ in (('0.05', .05), ('0.1', .1))}
    Mi = m['0.05'] + (m['0.05'] - m['0.1']) / 3
    return dict(Qp_Qa=Qp / r['Q_a'], Mi_laue=Mi / (r['E'] + (r['Q_a'] - r['E']) / 3), Qp=Qp, Qa=r['Q_a'], Mi=Mi)
T = {f'{h:g}_{b}': one(h, b) for h in HS for b in 'rcd'}
def orders(d):
    d = np.array(d); hs = np.array(HS)
    slopes = [math.log(d[i] / d[i + 1]) / math.log(hs[i] / hs[i + 1]) for i in range(3)] if np.all(d * d[0] > 0) else None
    try:
        (c, A, p), _ = curve_fit(lambda h, c, A, p: c + A * h ** p, hs, d, p0=(0, d[0] / 0.04, 2), maxfev=20000); three = dict(c=c, A=A, p=p)
    except Exception as e:
        three = str(e)
    return dict(delta=d.tolist(), pair_slopes=slopes, three_param=three)
out['active_passive_relaxed'] = orders([1 - T[f'{h:g}_r']['Qp_Qa'] for h in HS])
Sig = [(T[f'{h:g}_c']['Qp'] - T[f'{h:g}_d']['Qp']) / (T[f'{h:g}_c']['Qa'] - T[f'{h:g}_d']['Qa']) for h in HS]
out['stress_Sigma'] = dict(Sigma=Sig, **orders([1 - s for s in Sig]))
out['laue'] = {b: orders([1 - T[f'{h:g}_{b}']['Mi_laue'] for h in HS]) for b in 'rcd'}
out['table'] = T
P = {}
for h in (0.2, 0.15):
    k = f'pair_h{h:g}'
    if k in R:
        raw = R[k]['raw']; Fl = raw['on_0.005'][0] - raw['off_0.005'][0]; Fu = -(raw['on_0.005'][1] - raw['off_0.005'][1])
        c, d = T[f'{h:g}_c'], T[f'{h:g}_d']; pred = (c['Qp'] / c['Qa']) / (d['Qp'] / d['Qa'])
        P[str(h)] = dict(F_l=Fl, F_u=Fu, ratio=Fl / Fu, pred=pred, dev=Fl / Fu / pred - 1)
out['pairs'] = P
fl = {R[k]['g']: R[k] for k in R if k.startswith('fall_')}
if len(fl) == 2:
    t = np.array([x['t'] for x in fl[1e-3]['rows']]); dy = (np.array([x['yc'] for x in fl[1e-3]['rows']]) - np.array([x['yc'] for x in fl[-1e-3]['rows']])) / 2
    sel = t <= 0.5; a = np.polyfit(t[sel], dy[sel], 2)[0] * 2      # quadratic fit on the first half (different window from the scorer)
    out['free_fall'] = dict(a_over_g_first_half=a / 1e-3, pred=-T['0.2_r']['Qp'] / T['0.2_r']['Mi'])
(OUT / 'EX-GC96_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print(json.dumps({k: v for k, v in out.items() if k != 'table'}, indent=1, default=float))
