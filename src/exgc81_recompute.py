"""EX-GC81 second path: R from raw F_on - F_off at dt = 0.01 with the antisymmetric pair force; the joint fit by normal
equations solved with numpy.linalg.solve (summary uses lstsq). Shared: the records."""
import json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; c = math.sqrt(0.96); HS = (0.2, 0.15, 0.12, 0.1); GS = (0.01, 0.005, 0.0025)
def d_of(G, part='A'):
    return R / ('results/EX-GC80/A_s2_LF16.2_G0.01' if (G == 0.01 and part == 'A') else f'results/EX-GC81/{part}_s2_LF16.2_G{G:g}')
def f(dd, h, j, Lm=12):
    r = json.loads((dd / f'h{h:g}_d9.6_L{Lm:g}_{j}.json').read_text()); on, off = r['F_on']['0.01'], r['F_off']['0.01']
    return ((on[0] - off[0]) - (on[1] - off[1])) / 2
def ratio(dd, h, j, Lm=12):
    return f(dd, h, j, Lm) / f(dd, h, 'rest', Lm) / c
out = dict(forecast_R4=ratio(d_of(0.0025, 'F'), 0.15, 'mov4', 13.2))
rows = [(h, G, ratio(d_of(G), h, 'mov4'), ratio(d_of(G), h, 'mov3')) for h in HS for G in GS]
X = np.array([[1, h * h, G, G * h * h] for h, G, _, _ in rows])
for k, lab in ((2, 'R4'), (3, 'R3')):
    y = np.array([r[k] for r in rows]); out[lab + '_00'] = float(np.linalg.solve(X.T @ X, X.T @ y)[0])
out['lam_star_00'] = 4 + (out['R4_00'] - 1) / abs(out['R4_00'] - out['R3_00'])
(R / 'results/EX-GC81/recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
