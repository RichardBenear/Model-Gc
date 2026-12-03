"""EX-GC95 scoring (plan Revision 1, R3-R4): reads the frozen calibration and the measurement records, writes
results/EX-GC95/EX-GC95_results.json. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC95'; RAW = ROOT / 'results/EX-GC95/records'
cal = json.loads((OUT / 'EX-GC95_calibration.json').read_text()); fc = cal['forecasts']
rec = {p.stem: json.loads(p.read_text()) for p in RAW.glob('*.json')}
eF = 3 * rec['floor']['spread'] or 1e-13
B = {('axis', 1.0): rec['b_ax15'], ('axis', 0.5): rec['b_ax15_half'], ('face', 1.0): rec['b_fa15']}
scored = [t for t in fc if not t.endswith('h015')]
rows = {}
for t, f in fc.items():
    if t not in rec: continue
    m = rec[t]; b = B[(f['ray'], f['kappa_factor'])]['F_grav']
    u = 3 * eF + abs(m['dF_dt']) + abs(m['dF_solve']) + abs(b)
    Fg, Fp = m['F_grav'], f['F_pred']
    rows[t] = dict(d=f['d'], ray=f['ray'], kf=f['kappa_factor'], h=f['h'], F_grav=Fg, F_pred=Fp, F_mono=f['F_mono'],
                   F_pred_weak=f['F_pred_weak'], ratio=Fg / Fp, ratio_weak=Fg / f['F_pred_weak'], ratio_mono=Fg / f['F_mono'],
                   u=u, u_rel=u / abs(Fp), tol=0.02 * abs(Fp) + u, P3=abs(Fg - Fp) <= 0.02 * abs(Fp) + u,
                   resolved=abs(Fg) > u, attractive=Fg > u, F_on=m['raw']['on_0.005'], F_off=m['raw']['off_0.005'],
                   dt_rel=abs(m['dF_dt'] / Fg), solve_res=m['solve_res'][0], overlap_rel=m['overlap']['rel'],
                   overlap_int=m['overlap']['int'], scored=t in scored)
# P2
weakest = {k: min(abs(r['F_pred']) for r in rows.values() if r['scored'] and (r['ray'], r['kf']) == k) for k in B}
base = {f'{k[0]}_{k[1]}': dict(F_self=v['F_grav'], rel_to_weakest=abs(v['F_grav']) / weakest[k], ok=abs(v['F_grav']) <= 0.005 * weakest[k])
        for k, v in B.items()}
base['axis_d10_kappa'] = dict(F_self=rec['b_ax25']['F_grav'], rel_to_weakest=abs(rec['b_ax25']['F_grav']) / weakest[('axis', 1.0)])
base['axis_d10_half'] = dict(F_self=rec['b_ax25_half']['F_grav'], rel_to_weakest=abs(rec['b_ax25_half']['F_grav']) / weakest[('axis', 0.5)])
P2 = dict(solve=all(r['solve_res'] <= 1e-10 for r in rows.values()), dt=all(r['dt_rel'] <= 1e-3 for r in rows.values()),
          sha=all(rec[t]['sha_same'] for t in rows), self_force=all(v['ok'] for k, v in base.items() if 'ok' in v))
S = [r for r in rows.values() if r['scored']]
P3 = all(r['P3'] for r in S); P4 = all(r['attractive'] for r in S)
# gates (Codex review): every scored row present, in the S1d window, with P1 and P2 passing
assert cal['checks']['all'] and all(t in rows for t in scored) and all(fc[t]['window'] for t in scored)
assert all(P2.values()), P2
# P5 (kappa_0 window)
ax = sorted([r for r in S if r['kf'] == 1.0 and r['ray'] == 'axis'], key=lambda r: r['d'])
fa = sorted([r for r in S if r['kf'] == 1.0 and r['ray'] == 'face'], key=lambda r: r['d'])
okw = len(ax) >= 3 and ax[-1]['d'] / ax[0]['d'] >= 2 and sum(ax[0]['d'] < r['d'] < ax[-1]['d'] for r in fa) >= 2 and all(r['resolved'] for r in ax + fa)
R = [r['ratio_mono'] for r in ax + fa]; P5a = abs(np.mean(R) - 1) <= 0.02
slope = float(np.polyfit(np.log([r['d'] for r in ax]), np.log([r['F_grav'] for r in ax]), 1)[0])
match = [float(np.interp(r['d'], [a['d'] for a in ax], [a['d'] ** 2 * a['F_grav'] for a in ax]) / (r['d'] ** 2 * r['F_grav']) - 1) for r in fa]
P5b = abs(slope + 2) <= 0.04 and all(abs(x) <= 0.02 for x in match)
# P6
P6 = {}
for d in (6.0, 10.0, 16.0):
    a = next(r for r in S if r['ray'] == 'axis' and r['kf'] == 1.0 and abs(r['d'] - d) < 1e-9)
    b = next(r for r in S if r['ray'] == 'axis' and r['kf'] == 0.5 and abs(r['d'] - d) < 1e-9)
    ra, rb = a['ratio'] - 1, b['ratio'] - 1; thr = lambda r: 10 * 3 * eF / abs(r['F_pred'])
    ok = abs(ra) > thr(a) and abs(rb) > thr(b) and ra * rb > 0
    P6[str(d)] = dict(rho_full=ra, rho_half=rb, ratio=rb / ra if ra else None, conclusive=ok, pass_=ok and 0.3 <= rb / ra <= 0.7)
out = dict(eps_F=eF, rows=rows, baselines=base, P2=P2, P3=P3, P4=P4,
           P5=dict(window_ok=okw, mean_R=float(np.mean(R)), P5a=bool(P5a), slope=slope, face_match=match, P5b=bool(P5b)),
           P6=P6, readings=dict(Q_kappa_over_E=cal['S1a']['0.2']['Q_kappa_1.0'] / cal['S1a']['0.2']['E'],
                                mass_units_factor=(cal['S1a']['0.2']['Q_kappa_1.0'] / cal['S1a']['0.2']['E']) ** 2),
           cpu_h=(cal['cpu_s'] + sum(v['cpu_s'] for v in rec.values())) / 3600)
(OUT / 'EX-GC95_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for t, r in sorted(rows.items(), key=lambda x: (x[1]['ray'], x[1]['kf'], x[1]['d'])):
    print('%-10s d %6.3f F %.6e pred %.6e ratio %.5f weak %.5f mono %.5f u_rel %.1e P3 %s att %s ovl %.1e' %
          (t, r['d'], r['F_grav'], r['F_pred'], r['ratio'], r['ratio_weak'], r['ratio_mono'], r['u_rel'], r['P3'], r['attractive'], r['overlap_rel']))
print('baselines', json.dumps(base, default=float)); print('P2', P2, 'P3', P3, 'P4', P4); print('P5', out['P5']); print('P6', json.dumps(P6, default=float))
print('cpu_h', out['cpu_h'])
