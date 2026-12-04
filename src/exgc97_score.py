"""EX-GC97 scoring (plan A1, B1-B5, with the pre-production restatement of B4 to -E_os/E). Writes EX-GC97_results.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC97'; REC = OUT / 'records'
R = {(r['h'], r['w']): r for r in (json.loads(p.read_text()) for p in REC.glob('body_*.json'))}
HS, WS, CP = (0.2, 0.1, 0.05), (0.9, 0.7, 0.5), ('C', 'R1site', 'R1nn')
assert all((h, w) in R for h in HS for w in WS)
A = json.loads((OUT / 'EX-GC97_stageA.json').read_text())
A1 = all(r['m'] == 0 for D in ('d=1', 'd=3') for r in A[D] if r['term'] in ('Dirac hop', 'Dirac mass', 'U(1) link phase on a hop')) and \
     all(r['m'] == r['R1_power'] - r['covariant_power'] and r['m'] < 0 for D in ('d=1', 'd=3') for r in A[D] if r['term'].startswith('on-site'))
v = lambda h, w, c, k: R[(h, w)]['couplings'][c][k]
B1 = dict(fd=max(v(h, w, c, 'fd_max_rel') for h in HS for w in WS for c in CP), lin=max(v(h, w, c, 'lin_rel') for h in HS for w in WS for c in CP),
          dt=max(v(h, w, c, 'dt_rel') for h in HS for w in WS for c in CP), derrick_h005=max(abs(R[(0.05, w)]['derrick']) for w in WS),
          solve_res=max(R[k]['solve_res'] for k in R), edge=max(R[k]['edge'] for k in R))
B1['pass'] = bool(B1['fd'] <= 1e-8 and B1['lin'] <= 1e-6 and B1['dt'] <= 1e-5 and B1['derrick_h005'] <= 1e-3)
dev = lambda h, w, c: abs(1 - v(h, w, c, 'Q_p') / v(h, w, c, 'Q_a'))
B2 = {f'{c}_{w:g}': [dev(h, w, c) for h in HS] for c in CP for w in WS}
B2_pass = all(x[-1] <= 1e-3 and x[0] > x[1] > x[2] for x in B2.values())
ra = lambda h, w, c: v(h, w, c, 'Q_a') / R[(h, w)]['M_i']
B3 = {f'{c}_{w:g}': [ra(h, w, c) - 1 for h in HS] for c in ('C', 'R1nn') for w in WS}
B3_pass = all(abs(x[-1]) <= 2e-3 and abs(x[0]) > abs(x[1]) > abs(x[2]) for x in B3.values())
B4 = {}
for w in WS:
    pred = -R[(0.05, w)]['E_os'] / R[(0.05, w)]['E']; meas = ra(0.05, w, 'R1site') - 1
    B4[f'{w:g}'] = dict(measured=meas, forecast=pred, rel=meas / pred - 1, by_h=[ra(h, w, 'R1site') - 1 for h in HS],
                        forecast_by_h=[-R[(h, w)]['E_os'] / R[(h, w)]['E'] for h in HS])
B4_pass = all(abs(x['rel']) <= 0.03 for x in B4.values()) and abs(R[(0.05, 0.5)]['E_os'] / R[(0.05, 0.5)]['E']) >= 0.05
fr = lambda w, c: v(0.05, w, c, 'Q_p') / R[(0.05, w)]['M_i']
eta = {c: fr(0.9, c) - fr(0.5, c) for c in CP}
B5 = dict(eta=eta, eta_pred_R1site=-(R[(0.05, 0.9)]['E_os'] / R[(0.05, 0.9)]['E']) + R[(0.05, 0.5)]['E_os'] / R[(0.05, 0.5)]['E'],
          pass_=bool(abs(eta['R1site']) >= 10 * max(abs(eta['C']), abs(eta['R1nn']))))
read = {f'{h:g}_{w:g}': dict(E=R[(h, w)]['E'], M_E=R[(h, w)]['M_i'] / R[(h, w)]['E'], E_os_E=R[(h, w)]['E_os'] / R[(h, w)]['E'],
                             E_int_E=(R[(h, w)]['E_os'] + R[(h, w)]['E_cross']) / R[(h, w)]['E'], derrick=R[(h, w)]['derrick'],
                             **{f'{c}_QaE': v(h, w, c, 'Q_a') / R[(h, w)]['E'] for c in CP}, **{f'{c}_fall': v(h, w, c, 'Q_p') / R[(h, w)]['M_i'] for c in CP})
        for h in HS for w in WS}
cpu = sum(r['cpu_s'] for r in R.values()) / 3600
out = dict(A1=A1, B1=B1, B2=dict(dev=B2, pass_=B2_pass), B3=dict(dev=B3, pass_=B3_pass), B4=dict(rows=B4, pass_=B4_pass), B5=B5, readings=read, cpu_h=cpu)
(OUT / 'EX-GC97_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print('A1', A1); print('B1', B1)
print('B2', B2_pass); [print('  ', k, ['%.2e' % y for y in x]) for k, x in B2.items()]
print('B3', B3_pass); [print('  ', k, ['%+.2e' % y for y in x]) for k, x in B3.items()]
print('B4', B4_pass); [print('  ', k, x) for k, x in B4.items()]
print('B5', B5); print('cpu_h', cpu)
for k, x in read.items(): print(k, {a: round(b, 6) for a, b in x.items()})
