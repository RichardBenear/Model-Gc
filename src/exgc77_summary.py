"""EX-GC77 summary: registered window rule (ends when the lower knot's in-well charge moves 1% from t = 0, or T),
line-fit F1, R, lambda*, the h^2 ratio, 77B t = 0 forces, P1-P5 and checks. Works with one or both spacings. EXPLORATORY."""
import json, os
from pathlib import Path
import numpy as np
R = Path(os.environ.get('EXGC77_OUT', Path(__file__).resolve().parents[1] / 'results/EX-GC77'))
G = np.sqrt(1 - 0.2 ** 2)


def load(h):
    try:
        return {j: json.loads((R / f'h{h:g}_{j}.json').read_text()) for j in ('rest_c', 'rest_0', 'mov_c4', 'mov_c3', 'mov_0')}
    except FileNotFoundError:
        return None


def window(run):
    Q = np.array([r['Q'][0] for r in run['rows']]); t = np.array([r['t'] for r in run['rows']]); bad = np.abs(Q / Q[0] - 1) > 0.01
    return float(t[np.argmax(bad)] if bad.any() else t[-1])


def F1(c, z):
    tw = min(window(c), window(z)); t = np.array([r['t'] for r in c['rows']]); m = t <= tw + 1e-9
    y = np.array([r['Py'][0] for r in c['rows']]) - np.array([r['Py'][0] for r in z['rows']])
    return float(np.polyfit(t[m], y[m], 1)[0]), tw


out = {}
for h in (0.2, 0.15):
    run = load(h)
    if run is None:
        continue
    f0, w0 = F1(run['rest_c'], run['rest_0']); f4, w4 = F1(run['mov_c4'], run['mov_0']); f3, w3 = F1(run['mov_c3'], run['mov_0'])
    R4, R3 = f4 / f0 / G, f3 / f0 / G
    b = {j: {k: v for k, v in run[j]['force0'].items()} for j in run}
    B = lambda c, z, k='0.01': b[c][k] - b[z][k]
    R04, R03 = B('mov_c4', 'mov_0') / B('rest_c', 'rest_0') / G, B('mov_c3', 'mov_0') / B('rest_c', 'rest_0') / G
    osc = {j: float(max(abs(r['Q'][0] / run[j]['rows'][0]['Q'][0] - 1) for r in run[j]['rows'] if r['t'] <= min(w0, w4, w3) + 1e-9)) for j in run}
    out[f'h{h:g}'] = dict(windows=dict(rest=w0, mov4=w4, mov3=w3), F1=dict(rest=f0, mov4=f4, mov3=f3), R4=R4, R3=R3, slope=R4 - R3,
                          lam_star=4 + (R4 - 1) / abs(R4 - R3), R0_4=R04, R0_3=R03, lam0_star=4 + (R04 - 1) / abs(R04 - R03),
                          P4_diff=abs(R04 - R4), Q_osc_in_window=osc,
                          C5={j: abs(run[j]['force0']['0.01'] / run[j]['force0']['0.005'] - 1) for j in run},
                          C4={j: float(max(abs(r['H'] / run[j]['rows'][0]['H'] - 1) for r in run[j]['rows'])) for j in ('rest_0', 'mov_0')},
                          C3={j: (run[j]['relax'][-1]['res'] if run[j]['kappa'] else None) for j in run},
                          relax_end={j: run[j]['relax'][-1]['t'] for j in run}, d=run['rest_c']['d'],
                          newton=run['rest_c']['kappa'] * run['rest_c']['charges']['Q'][0] ** 2 / (4 * np.pi * run['rest_c']['d'] ** 2),
                          cpu_h=sum(run[j]['cpu_s'] for j in run) / 3600)
    o = out[f'h{h:g}']; o['rest_over_newton'] = o['F1']['rest'] / o['newton']
if 'h0.2' in out:
    a = out['h0.2']
    out['P1'] = dict(value=a['lam_star'], pred=4.186, tol=0.06, pass_=bool(abs(a['lam_star'] - 4.186) <= 0.06))
    out['P2'] = dict(value=a['R4'], band=[1.006, 1.018], pass_=bool(1.006 <= a['R4'] <= 1.018), H_GR=bool(abs(a['R4'] - 1) <= 0.004))
if 'h0.2' in out and 'h0.15' in out:
    ratio = (out['h0.15']['R4'] - 1) / (out['h0.2']['R4'] - 1)
    out['P3'] = dict(value=ratio, pred=0.56, tol=0.15, pass_=bool(abs(ratio - 0.56) <= 0.15))
out['P4'] = {k: dict(value=v['P4_diff'], pass_=bool(v['P4_diff'] <= 0.003)) for k, v in out.items() if k.startswith('h')}
out['P5'] = {k: dict(value=max(v['Q_osc_in_window'].values()), pass_=bool(max(v['Q_osc_in_window'].values()) <= 0.005)) for k, v in out.items() if k.startswith('h')}
(R / 'summary.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
