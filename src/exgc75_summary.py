"""EX-GC75 summary: score P1-P6 from the committed records (results/EX-GC75/*.json). EXPLORATORY."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; R = ROOT / 'results/EX-GC75'
J = lambda n: json.loads((R / f'{n}.json').read_text())
GN = 0.01; KAP = 4 * np.pi * GN; LAM = 4.0
out = {}; K1 = {k: v for k, v in J('K1').items() if k != '_meta'}
b2, b15 = K1['h0.2'], K1['h0.15']
out['P1'] = dict(h02=b2['Q_over_E'], h015=b15['Q_over_E'], pred=(1.0640, 1.0352), tol=0.001,
                 pass_=bool(abs(b2['Q_over_E'] - 1.0640) <= 0.001 and abs(b15['Q_over_E'] - 1.0352) <= 0.001))
Js = {f'{h}_{u}': K1[h]['boost'][u]['J_over_guE'] for h in K1 for u in K1[h]['boost']}
out['P2'] = dict(values=Js, pred=1.0, tol=0.005, pass_=bool(all(abs(v - 1) <= 0.005 for v in Js.values())))
q = b2['boost']['0.2']['Q_over_gE']; out['P3'] = dict(value=q, pred=1.103, tol=0.005, pass_=bool(abs(q - 1.103) <= 0.005))
out['lam_star'] = {h: {u: K1[h]['boost'][u]['lam_star'] for u in K1[h]['boost']} for h in K1}
mv, ct = J('K2move'), J('K2ctrl'); u = mv['u']; g = 1 / np.sqrt(1 - u * u)
end = mv['rows'][-1]; Q = end['Q']
def fit(prof, key, lo=3., hi=9.):
    r = np.array(prof['r']); y = np.array(prof[key]); m = (r >= lo) & (r <= hi); ry = r[m] * y[m]
    return float(ry.mean()), float((ry.max() - ry.min()) / abs(ry.mean()))
pe = mv['profile_end']; side = {}
for d in ('(0, 1, 0)', '(0, 0, 1)'):
    A, spread = fit(pe[d], 'one_minus_N'); Bx, bspread = fit(pe[d], 'Bx')
    side[d] = dict(rA=A, spread=spread, A_over_pred=A / (KAP * g * Q / (4 * np.pi)), rB=Bx, Bspread=bspread)
Jend = end['P'][0]
for d in side:
    side[d]['B_over_pred'] = side[d]['rB'] / (-LAM * KAP * g * Jend / (4 * np.pi))
out['P4'] = dict(side=side, pass_=bool(all(s['spread'] <= 0.02 and abs(s['A_over_pred'] - 1) <= 0.01 for s in side.values())),
                 note='read on the moving knot at t = 8 (deviation: rest-formation run dropped), co-moving prediction kappa gamma Q / 4 pi')
# fore/aft relative to the knot centroid along x
px, mx = pe['(1, 0, 0)'], pe['(-1, 0, 0)']; cx = end['centroid'][0]
xs = np.concatenate([-np.array(mx['r'][::-1]), np.array(px['r'][1:])]); yN = np.concatenate([mx['one_minus_N'][::-1], px['one_minus_N'][1:]])
yB = np.concatenate([mx['Bx'][::-1], px['Bx'][1:]])
fa = {str(rr): dict(N=float(np.interp(cx + rr, xs, yN) / np.interp(cx - rr, xs, yN)), B=float(np.interp(cx + rr, xs, yB) / np.interp(cx - rr, xs, yB))) for rr in (3., 4., 5., 6.)}
out['P5'] = dict(B_over_pred={d: side[d]['B_over_pred'] for d in side}, fore_aft=fa,
                 pass_=bool(all(abs(side[d]['B_over_pred'] - 1) <= 0.03 for d in side) and all(abs(v['B'] - 1) <= 0.02 for v in fa.values())))
def speeds(run):
    t = np.array([r['t'] for r in run['rows']]); x = np.array([r['centroid'][0] for r in run['rows']]); h = t <= 4
    return float(np.polyfit(t[h], x[h], 1)[0]), float(np.polyfit(t[~h], x[~h], 1)[0]), float(np.polyfit(t, x, 2)[0] * 2)
sm, sc = speeds(mv), speeds(ct)
out['P6'] = dict(coupled=sm, control=sc, dspeed=(sm[1] - sm[0]) - (sc[1] - sc[0]), daccel=sm[2] - sc[2],
                 pass_=bool(abs((sm[1] - sm[0]) - (sc[1] - sc[0])) < 1e-4))
out['energy'] = dict(coupled_H=[mv['rows'][0]['H'], end['H']], control_H=[ct['rows'][0]['H'], ct['rows'][-1]['H']], Nmin=end['Nmin'])
cpu = {n: J(n).get('cpu_s') for n in ('K2move', 'K2ctrl')}
try:
    p = J('K3pilot'); cpu['pilot'] = sum(v['cpu_s'] for k, v in p.items() if k != '_meta'); out['K3pilot'] = {k: v for k, v in p.items() if k != '_meta'}
except FileNotFoundError:
    pass
out['cpu'] = cpu
(R / 'summary.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
