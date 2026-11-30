"""EX-GC76 post hoc reading (written after the registered scores were seen; not a registered estimator): F1 and R on early
windows, where the coupled-minus-control momentum rises linearly, and the in-well charge histories that show the later
bump. EXPLORATORY."""
import json
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC76'; J = lambda n: json.loads((R / f'{n}.json').read_text())
run = {n: J(n) for n in ('rest_c', 'rest_0', 'mov_c4', 'mov_c3', 'mov_0')}; g = np.sqrt(1 - 0.2 ** 2)
newton = json.loads((R / 'summary.json').read_text())['P4']['newton']
def s(c, z):
    t = np.array([x['t'] for x in run[c]['rows']]); return t, np.array([x['Py'][0] for x in run[c]['rows']]) - np.array([x['Py'][0] for x in run[z]['rows']])
out = {'windows': []}
for T, deg in ((1, 1), (2, 1), (3, 1), (3, 2), (4, 2), (8, 2)):
    F = {}
    for c, z in (('rest_c', 'rest_0'), ('mov_c4', 'mov_0'), ('mov_c3', 'mov_0')):
        t, y = s(c, z); m = t <= T + 1e-9; F[c] = float(np.polyfit(t[m], y[m], deg)[-2])
    R4, R3 = F['mov_c4'] / F['rest_c'] / g, F['mov_c3'] / F['rest_c'] / g
    out['windows'].append(dict(tmax=T, degree=deg, F_rest=F['rest_c'], R4=R4, R3=R3, slope=R4 - R3, lam_star=4 + (R4 - 1) / abs(R4 - R3), F_rest_over_newton=F['rest_c'] / newton))
out['Q_lower'] = {c: [[x['t'], x['Q'][0]] for x in run[c]['rows'][::10]] for c in run}
out['dPy'] = {c: s(c, z)[1][::5].tolist() for c, z in (('rest_c', 'rest_0'), ('mov_c4', 'mov_0'), ('mov_c3', 'mov_0'))}
(R / 'window_reading.json').write_text(json.dumps(out, indent=1) + '\n')
for w in out['windows']:
    print('t<=%g deg %d  R4 %.5f  slope %.5f  lam* %.3f  F0/Newton %.4f' % (w['tmax'], w['degree'], w['R4'], w['slope'], w['lam_star'], w['F_rest_over_newton']))
