"""EX-GC96 scoring (plan P1-P6 as frozen; readings separate). Writes results/EX-GC96/EX-GC96_results.json.
Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC96'; REC = OUT / 'records'
rec = {p.stem: json.loads(p.read_text()) for p in REC.glob('*.json')}
S = {(r['h'], r['body']): r for r in rec.values() if r['tag'].startswith('single_')}
HS = (0.2, 0.15, 0.12, 0.1)
assert all((h, b) in S for h in HS for b in 'rcd'), 'missing single-body records'


def fit(hs, dl):
    """Plan rule: log-log least squares where delta has one sign (limit 0 by construction), else linear in h^2.
    Also returns, as readings, the linear-in-h^2 intercept and monotonicity."""
    hs, dl = np.asarray(hs, float), np.asarray(dl, float); o = np.argsort(hs); hs, dl = hs[o], dl[o]
    mono = bool(np.all(np.diff(dl) > 0) or np.all(np.diff(dl) < 0)); lin = np.polyfit(hs ** 2, dl, 1)
    out = dict(h=hs.tolist(), delta=dl.tolist(), monotonic=mono, h2_intercept=float(lin[1]), h2_slope=float(lin[0]))
    if np.all(dl > 0) or np.all(dl < 0):
        p, lnA = np.polyfit(np.log(hs), np.log(np.abs(dl)), 1); out.update(form='power', p=float(p), A=float(np.sign(dl[0]) * np.exp(lnA)), limit=0.0)
    else:
        out.update(form='h2', p=None, limit=float(lin[1]))
    return out


tab = {f'{h:g}_{b}': dict(E=S[(h, b)]['E'], Q_a=S[(h, b)]['Q_a'], Q_p=S[(h, b)]['Q_p'], M_i=S[(h, b)]['M_i'], laue=S[(h, b)]['laue'],
                          Qp_Qa=S[(h, b)]['Q_p'] / S[(h, b)]['Q_a'], M_laue=S[(h, b)]['M_i'] / S[(h, b)]['laue'],
                          M_E=S[(h, b)]['M_i'] / S[(h, b)]['E'], Qa_E=S[(h, b)]['Q_a'] / S[(h, b)]['E'],
                          fall_rate=S[(h, b)]['Q_p'] / S[(h, b)]['M_i'], fall_rate_GR=S[(h, b)]['Q_a'] / S[(h, b)]['M_i'],
                          E2_E4=S[(h, b)]['E2'] / S[(h, b)]['E4'], s=S[(h, b)]['s'])
       for h in HS for b in 'rcd'}
# P1
r2 = S[(0.2, 'r')]
P1 = dict(fd=max(r['Q_a_fd_max_rel'] for r in S.values()), lin=max(r['lin_rel'] for r in S.values()), dt=max(r['dt_rel'] for r in S.values()),
          gc95=abs(r2['Q_p'] / r2['Q_a'] - 0.957523))
P1['pass'] = bool(P1['fd'] <= 1e-6 and P1['lin'] <= 1e-6 and P1['dt'] <= 1e-5 and P1['gc95'] <= 1e-3)
# P2
f2 = fit(HS, [1 - S[(h, 'r')]['Q_p'] / S[(h, 'r')]['Q_a'] for h in HS])
P2 = dict(fit=f2, resolved=f2['monotonic'], pass_=bool(f2['monotonic'] and f2['p'] is not None and abs(f2['p'] - 2) <= 0.4 and abs(f2['limit']) <= 0.005))
# P3
Sig = [(S[(h, 'c')]['Q_p'] - S[(h, 'd')]['Q_p']) / (S[(h, 'c')]['Q_a'] - S[(h, 'd')]['Q_a']) for h in HS]
f3 = fit(HS, [1 - x for x in Sig])
P3 = dict(Sigma=Sig, fit=f3, resolved=f3['monotonic'], pass_=bool(f3['monotonic'] and abs(f3['limit']) <= 0.05))
# P4
P4 = {}
for b in 'rcd':
    f4 = fit(HS, [1 - S[(h, b)]['M_i'] / S[(h, b)]['laue'] for h in HS])
    P4[b] = dict(fit=f4, resolved=f4['monotonic'], pass_=bool(f4['monotonic'] and abs(f4['limit']) <= 0.005))
P4['pass'] = all(P4[b]['pass_'] for b in 'rcd')
# P5, P6
fcp = OUT / 'EX-GC96_forecast.json'; P5 = P6 = None
pairs = {r['h']: r for r in rec.values() if r['tag'].startswith('pair_')}
if fcp.exists() and pairs:
    fc = json.loads(fcp.read_text())['forecasts']; P5 = {}
    for h, r in sorted(pairs.items()):
        pr = fc[str(h)]['ratio_pred']; P5[str(h)] = dict(ratio=r['ratio'], pred=pr, dev=r['ratio'] / pr - 1, pass_=abs(r['ratio'] / pr - 1) <= 0.005,
                                                       ratio_dt01=r['ratio_dt01'], ratio_loose=r['ratio_loose'], F_l=r['F_l'], F_u=r['F_u'],
                                                       F_aa=r['F_active_active'], F_l_over_aa=r['F_l'] / r['F_active_active'],
                                                       F_u_over_aa=r['F_u'] / r['F_active_active'], overlap_rel=r['overlap']['rel'],
                                                       solve_res=r['solve_res'])
    P5['pass'] = all(v['pass_'] for v in P5.values())
    if 0.2 in pairs and 0.15 in pairs and P2['fit']['p'] is not None:
        a, b = abs(pairs[0.15]['ratio'] - 1), abs(pairs[0.2]['ratio'] - 1); p = P2['fit']['p']
        lo, hi = sorted([(0.15 / 0.2) ** (p - 0.4), (0.15 / 0.2) ** (p + 0.4)])
        P6 = dict(imb_015=a, imb_02=b, ratio=a / b, window=[lo, hi], pass_=bool(lo <= a / b <= hi))
# free fall reading
FF = None
fl = {r['g']: r for r in rec.values() if r['tag'].startswith('fall_')}
if len(fl) == 2:
    t = np.array([x['t'] for x in fl[1e-3]['rows']]); dy = (np.array([x['yc'] for x in fl[1e-3]['rows']]) - np.array([x['yc'] for x in fl[-1e-3]['rows']])) / 2
    dP = (np.array([x['P_y'] for x in fl[1e-3]['rows']]) - np.array([x['P_y'] for x in fl[-1e-3]['rows']])) / 2
    c = np.linalg.lstsq(np.stack([t ** 2 / 2, t ** 4], 1), dy, rcond=None)[0]
    FF = dict(a_fit=float(c[0]), a_over_g=float(c[0] / 1e-3), pred=-r2['Q_p'] / r2['M_i'], ratio=float(c[0] / 1e-3 / (-r2['Q_p'] / r2['M_i'])),
              dPy_T_over_gT=float(dP[-1] / (1e-3 * t[-1])), Qp=r2['Q_p'])
cpu = sum(r.get('cpu_s', 0) for r in rec.values()) / 3600
out = dict(table=tab, P1=P1, P2=P2, P3=P3, P4=P4, P5=P5, P6=P6, free_fall=FF, cpu_h_records=cpu)
(OUT / 'EX-GC96_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k, v in tab.items():
    print('%-7s Qa/E %.5f Qp/Qa %.6f M/Laue %.6f M/E %.5f fall %.5f GR %.5f E2/E4 %.4f' % (k, v['Qa_E'], v['Qp_Qa'], v['M_laue'], v['M_E'],
          v['fall_rate'], v['fall_rate_GR'], v['E2_E4']))
print('P1', P1); print('P2', json.dumps(P2, default=float)); print('P3', json.dumps(P3, default=float))
for b in 'rcd': print('P4', b, json.dumps(P4[b], default=float))
print('P5', json.dumps(P5, default=float)); print('P6', json.dumps(P6, default=float)); print('FF', FF); print('cpu_h', cpu)
