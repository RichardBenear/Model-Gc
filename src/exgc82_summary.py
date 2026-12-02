"""EX-GC82 summary and scores (plan spec/EX-GC82_plan.md). Reads results/EX-GC82/run_h*_*.json."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC82'
T = 12.0


def load(h, s, L=9.6):
    return json.loads((OUT / f'run_h{h:g}_L{L:g}_{s}_T{T:g}.json').read_text())


def statics(h, L=14.4):
    """P1-P3 at t = 0 from the static file (h = 0.15)."""
    d = json.loads((OUT / f'static_h{h:g}_L{L:g}.json').read_text()); o = {}
    for s in 'cdr':
        r = d[s]['row']; o[s] = dict(E0=r['H'], Q0=r['q'], twoE4_0=2 * r['e4'] + 4 * r['k2'] + 2 * r['k4'],
                                    ext=d[s]['exterior']['Q_ext_mean'] / r['q'], s=d[s]['s'])
    dQ0 = o['c']['Q0'] - o['d']['Q0']; pred = o['c']['twoE4_0'] - o['d']['twoE4_0']
    P = dict(P1=max(abs(x['Q0'] - x['twoE4_0']) for x in o.values()), P2=[x['ext'] for x in o.values()],
             P3=dict(dQ0=dQ0, pred=pred, dQ0_over_E=dQ0 / o['r']['E0'], dE=o['c']['E0'] - o['d']['E0']))
    ok = dict(P1=P['P1'] <= 1e-6, P2=all(abs(v - 1) <= 0.01 for v in P['P2']), P3=abs(dQ0 / pred - 1) <= 1e-3 and abs(dQ0) > 0)
    return dict(states=o, P=P, ok=ok)


def series(r):
    R = r['rows']; g = lambda k: np.array([x[k] for x in R])
    t, H, Q, D = g('t'), g('H'), g('q'), g('D')
    dD = np.gradient(D, t)
    return dict(t=t, H=H, Q=Q, Qin=g('q_in'), Ein=g('H_in'), D=D, dD=dD, rho=Q - H - dD, e4=g('e4'), k2=g('k2'), k4=g('k4'),
                P=np.array([x['P'] for x in R]))


def per_h(h):
    S = {s: series(load(h, s)) for s in 'cdr'}; raw = {s: load(h, s) for s in 'cdr'}; out = {}
    for s, x in S.items():
        E = x['H'][0]; m = (x['t'] > 0.05) & (x['t'] < T - 0.05); w = (x['t'] >= 4) & (x['t'] <= T)
        Eout = x['H'] - x['Ein']; Qout = x['Q'] - x['Qin']; ro = (x['t'] >= 6) & (Eout > 0.01 * E)
        out[s] = dict(E0=E, Q0=x['Q'][0], twoE4_0=2 * x['e4'][0] + 4 * x['k2'][0] + 2 * x['k4'][0], Q_over_E0=x['Q'][0] / E,
                      rho0=x['rho'][1] if False else float(x['Q'][0] - E - x['dD'][0]),
                      rho_drift_max=float(np.abs(x['rho'][m] - x['rho'][0]).max() / E),
                      rad_weight=(float(np.mean(Qout[ro] / Eout[ro])) if ro.any() else None),
                      rad_weight_range=([float((Qout[ro] / Eout[ro]).min()), float((Qout[ro] / Eout[ro]).max())] if ro.any() else None),
                      Eout_over_E_end=float(Eout[-1] / E), Qin_mean=float(x['Qin'][w].mean()), Ein_mean=float(x['Ein'][w].mean()),
                      energy_drift=float(np.abs(x['H'] - E).max() / E), Pmax=float(np.abs(x['P']).max()),
                      exterior={k: v['Q_ext_mean'] / (x['Q'][0] if k == '0' else x['Q'][int(round(6 / 0.05))]) for k, v in raw[s]['exterior'].items()},
                      s=raw[s]['s'])
    c, d, r = out['c'], out['d'], out['r']
    dQ0 = c['Q0'] - d['Q0']; w = (S['c']['t'] >= 4) & (S['c']['t'] <= T)
    dQin = float((S['c']['Qin'][w] - S['d']['Qin'][w]).mean())
    ref = r['Q_over_E0']
    P = dict(
        P1=max(abs(o['Q0'] - o['twoE4_0']) for o in out.values()),
        P2=[v for o in out.values() for v in o['exterior'].values()],
        P3=dict(dQ0=dQ0, pred=c['twoE4_0'] - d['twoE4_0'], dQ0_over_E=dQ0 / r['E0'], dE=c['E0'] - d['E0']),
        P4=max(o['rho_drift_max'] for o in out.values()),
        P5=[out[s]['rad_weight'] for s in 'cd'],
        P6=dict(mean_dQin=dQin, ratio=dQin / dQ0),
        P7={s: out[s]['Qin_mean'] / out[s]['Ein_mean'] - ref for s in 'cd'})
    ok = dict(P1=P['P1'] <= 1e-6, P2=all(abs(v - 1) <= 0.01 for v in P['P2']),
              P3=abs(P['P3']['dQ0'] / P['P3']['pred'] - 1) <= 1e-3 and abs(dQ0) > 0,
              P4=P['P4'] <= 0.01, P5=all(v is not None and abs(v - 2) <= 0.2 for v in P['P5']),
              P6=abs(P['P6']['ratio']) < 0.2, P7=all(abs(v) <= 0.02 for v in P['P7'].values()))
    return dict(states=out, P=P, ok=ok)


if __name__ == '__main__':
    res = {'0.2': per_h(0.2), '0.15_static': statics(0.15)}
    a, b = res['0.2']['ok'], res['0.15_static']['ok']
    res['P_all'] = {k: (a[k] and b[k]) if k in b else a[k] for k in a}
    (OUT / 'summary.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps(res, indent=1, default=float))
