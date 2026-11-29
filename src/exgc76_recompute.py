"""EX-GC76 second path: F1 by an explicit design matrix [1, t, t^2] (lstsq) on the stored Py records, full window and
t >= 2; R, slope, lambda*; and the point-model predictions rebuilt from prerun_statics.json only. EXPLORATORY."""
import json
from pathlib import Path
import numpy as np
import os
R = Path(os.environ.get('EXGC76_OUT', Path(__file__).resolve().parents[1] / 'results/EX-GC76')); J = lambda n: json.loads((R / f'{n}.json').read_text())
def F1(c, z, tmin):
    a, b = J(c)['rows'], J(z)['rows']; t = np.array([r['t'] for r in a]); y = np.array([r['Py'][0] for r in a]) - np.array([r['Py'][0] for r in b])
    m = t >= tmin - 1e-9; A = np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1); return float(np.linalg.lstsq(A, y[m], rcond=None)[0][1])
out = {}; u = J('mov_c4')['u']
for tmin in ((0.,) if J('rest_c')['T'] < 4 else (0., 2.)):
    f0, f4, f3 = F1('rest_c', 'rest_0', tmin), F1('mov_c4', 'mov_0', tmin), F1('mov_c3', 'mov_0', tmin)
    R4, R3 = f4 / f0 / np.sqrt(1 - u * u), f3 / f0 / np.sqrt(1 - u * u); out[f'tmin{tmin:g}'] = dict(R4=R4, R3=R3, slope=R4 - R3, lam_star=4 + (R4 - 1) / abs(R4 - R3))
s = json.loads((R / 'prerun_statics.json').read_text())['charges']; g2 = 1 / (1 - u * u)
for lab in ('flat', 'well'):
    Q, Jx, Q0 = s['0.2']['Q_' + lab], s['0.2']['J_' + lab], s['0.0']['Q_' + lab]; Rm = lambda l: g2 * (Q * Q - l * Jx * Jx) / Q0 ** 2
    out['model_' + lab] = dict(R4=Rm(4), slope=Rm(4) - Rm(3), lam_star=4 + (Rm(4) - 1) / abs(Rm(4) - Rm(3)))
(R / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
