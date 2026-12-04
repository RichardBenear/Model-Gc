"""EX-GC100 scoring (plan B1-B5) -> results/EX-GC100/EX-GC100_results.json. h^2 Richardson from h = 0.14 and 0.1.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC100'; REC = OUT / 'records'
WS = (0.9, 0.75, 0.6); HS = (0.2, 0.14, 0.1); CPS = ('C', 's1', 's2', 's3', 's4', 'R1mono'); SV = dict(s1=1, s2=2, s3=3, s4=4)
R = {(h, w): json.loads((REC / f'body_h{h:g}_w{w:g}.json').read_text()) for h in HS for w in WS}
rich = lambda f, w: (f(R[(0.1, w)]) * 0.14 ** 2 - f(R[(0.14, w)]) * 0.1 ** 2) / (0.14 ** 2 - 0.1 ** 2)
B1 = dict(res=max(r['solve_res'] for r in R.values()), fd=max(c['fd_max_rel'] for r in R.values() for c in r['couplings'].values()),
          lin=max(c['lin_rel'] for r in R.values() for c in r['couplings'].values()), dt=max(c['dt_rel'] for r in R.values() for c in r['couplings'].values()),
          derrick={f'{w:g}': [R[(h, w)]['derrick'] for h in HS] for w in WS}, derrick_lim={f'{w:g}': rich(lambda r: r['derrick'], w) for w in WS})
B1['derrick_decreasing'] = all(abs(v[0]) > abs(v[1]) > abs(v[2]) for v in B1['derrick'].values())
B1['pass'] = bool(B1['res'] <= 1e-9 and B1['fd'] <= 1e-8 and B1['lin'] <= 1e-6 and B1['dt'] <= 1e-5 and B1['derrick_decreasing']
                  and max(abs(v) for v in B1['derrick_lim'].values()) <= 1e-3)
lim = {}
for w in WS:
    e = rich(lambda r: r['E_int'] / r['E'], w); lim[f'{w:g}'] = dict(Eint_E=e, M_E=rich(lambda r: r['M_i'] / r['E'], w), cp={})
    for cp in CPS:
        lim[f'{w:g}']['cp'][cp] = dict(Qp_Qa=rich(lambda r: r['couplings'][cp]['Q_p'] / r['couplings'][cp]['Q_a'], w),
                                       Qp_Mi=rich(lambda r: r['couplings'][cp]['Q_p'] / r['M_i'], w),
                                       Qa_E=rich(lambda r: r['couplings'][cp]['Q_a'] / r['E'], w),
                                       Qp_Mi_h01=R[(0.1, w)]['couplings'][cp]['Q_p'] / R[(0.1, w)]['M_i'])
B2 = dict(max_gap=max(abs(1 - c['Qp_Qa']) for v in lim.values() for c in v['cp'].values())); B2['pass'] = B2['max_gap'] <= 1e-3
B3 = {cp: {w: lim[w]['cp'][cp]['Qp_Mi'] - 1 for w in lim} for cp in ('C', 's3')}
B3_pass = all(abs(x) <= 2e-3 for d in B3.values() for x in d.values())
B4 = {}
for cp in ('s1', 's2', 's4'):
    B4[cp] = {w: dict(meas=lim[w]['cp'][cp]['Qp_Mi'] - 1, fc=-(3 - SV[cp]) * lim[w]['Eint_E']) for w in lim}
    for d in B4[cp].values(): d['rel'] = d['meas'] / d['fc'] - 1
B4_pass = all(abs(d['rel']) <= 0.03 for v in B4.values() for d in v.values()) and abs(lim['0.6']['Eint_E']) >= 0.05
eta = {cp: lim['0.9']['cp'][cp]['Qp_Mi'] - lim['0.6']['cp'][cp]['Qp_Mi'] for cp in CPS}
sl, ic = np.polyfit([1, 2, 3, 4], [eta[f's{s}'] for s in (1, 2, 3, 4)], 1); s0 = -ic / sl
B5 = dict(eta=eta, eta_fc={f's{s}': -(3 - s) * (lim['0.9']['Eint_E'] - lim['0.6']['Eint_E']) for s in (1, 2, 3, 4)}, slope=sl, s_zero=s0,
          ratio_s2=abs(eta['s2']) / max(abs(eta['C']), abs(eta['s3'])))
B5['pass'] = bool(abs(s0 - 3) <= 0.05 and B5['ratio_s2'] >= 10)
R1m = {w: dict(meas=lim[w]['cp']['R1mono']['Qp_Mi'] - 1,
               fc=-rich(lambda r: (2 * r['E_os'] + r['E_cross']) / r['E'], float(w))) for w in lim}
out = dict(B1=B1, B2=B2, B3=B3, B3_pass=B3_pass, B4=B4, B4_pass=B4_pass, B5=B5, R1mono_reading=R1m, limits=lim,
           cpu_h=sum(r['cpu_s'] for r in R.values()) / 3600)
(OUT / 'EX-GC100_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print('B1', B1['pass'], {k: B1[k] for k in ('res', 'fd', 'lin', 'dt')}, B1['derrick_lim'])
print('B2', B2); print('B3', B3_pass, B3); print('B4', B4_pass, {k: {w: round(d['rel'], 5) for w, d in v.items()} for k, v in B4.items()})
print('B5', B5['pass'], 's0 %.4f ratio %.1f' % (s0, B5['ratio_s2']), {k: round(v, 5) for k, v in eta.items()}, {k: round(v, 5) for k, v in B5['eta_fc'].items()})
print('R1mono', R1m); print('M/E', {w: v['M_E'] for w, v in lim.items()}, 'Eint/E', {w: v['Eint_E'] for w, v in lim.items()})
