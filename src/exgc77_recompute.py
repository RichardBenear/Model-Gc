"""EX-GC77 second path: window boundaries recomputed from the stored charge histories by a loop, F1 by an explicit design
matrix [1, t] (lstsq), R, lambda* and the h^2 ratio; 77B by a one-sided difference check is not possible from records, so
the two stored step sizes are compared instead. EXPLORATORY."""
import json, os
from pathlib import Path
import numpy as np
R = Path(os.environ.get('EXGC77_OUT', Path(__file__).resolve().parents[1] / 'results/EX-GC77')); g = np.sqrt(0.96); out = {}
def tw(run):
    q0 = run['rows'][0]['Q'][0]
    for r in run['rows']:
        if abs(r['Q'][0] / q0 - 1) > 0.01:
            return r['t']
    return run['rows'][-1]['t']
for h in (0.2, 0.15):
    try:
        run = {j: json.loads((R / f'h{h:g}_{j}.json').read_text()) for j in ('rest_c', 'rest_0', 'mov_c4', 'mov_c3', 'mov_0')}
    except FileNotFoundError:
        continue
    def F(c, z):
        w = min(tw(run[c]), tw(run[z])); rows = [(a['t'], a['Py'][0] - b['Py'][0]) for a, b in zip(run[c]['rows'], run[z]['rows']) if a['t'] <= w + 1e-9]
        A = np.array([[1, t] for t, _ in rows]); y = np.array([v for _, v in rows]); return float(np.linalg.lstsq(A, y, rcond=None)[0][1])
    f0, f4, f3 = F('rest_c', 'rest_0'), F('mov_c4', 'mov_0'), F('mov_c3', 'mov_0'); R4, R3 = f4 / f0 / g, f3 / f0 / g
    out[f'h{h:g}'] = dict(R4=R4, R3=R3, lam_star=4 + (R4 - 1) / abs(R4 - R3))
if len(out) == 2:
    out['h2_ratio'] = (out['h0.15']['R4'] - 1) / (out['h0.2']['R4'] - 1)
(R / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
