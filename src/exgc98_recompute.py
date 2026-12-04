"""EX-GC98 separate recomputation from the stored centroid tracks (not through exgc98_score): angles refitted over a
different window (10 <= x_c <= 16, quadratic-free endpoint slope), theta_Newton by scipy quad on the analytic Gaussian well
(not the gridded gradient), speed exponents from endpoint centroid differences. Our construction; not LaViolette's Model G."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
ROOT = Path(__file__).resolve().parents[1]; REC = ROOT / 'results/EX-GC98/records'
A, S, ENV = 0.02, 4.0, 6.0
def th_y(y):     # -d/dy int ln N dx, N = 1 - A exp(-(x^2+y^2)/2S^2)
    f = lambda x: -(A * y / S ** 2 * np.exp(-(x * x + y * y) / (2 * S * S))) / (1 - A * np.exp(-(x * x + y * y) / (2 * S * S)))
    return quad(f, -32, 32, limit=200)[0]
def thN(b):
    w = lambda y: np.exp(-(y - b) ** 2 / ENV ** 2)
    return quad(lambda y: th_y(y) * w(y), -32, 32, limit=200)[0] / quad(w, -32, 32)[0]
def ang(rows):
    t = np.array([r['t'] for r in rows]); x = np.array([r['x'] for r in rows]); y = np.array([r['y'] for r in rows])
    s = np.flatnonzero((x >= 10) & (x <= 16)); i, j = s[0], s[-1]; return (y[j] - y[i]) / (x[j] - x[i])
out = {}
for h in (0.25, 0.125):
    for r in ('C', 'R1', 'R2'):
        sp = json.loads((REC / f'speed_h{h:g}_{r}.json').read_text()); v = {}
        for n in ('1.01', '0.99'):
            rows = sp[n]['rows']; t = np.array([q['t'] for q in rows]); x = np.array([q['x'] for q in rows]); s = np.flatnonzero((t >= 4) & (t <= 22))
            v[n] = (x[s[-1]] - x[s[0]]) / (t[s[-1]] - t[s[0]])
        row = dict(k=float(np.log(v['1.01'] / v['0.99']) / np.log(1.01 / 0.99)))
        for b in (6, 8, 10):
            bj = json.loads((REC / f'bend_h{h:g}_{r}_b{b:g}.json').read_text()); tn = thN(b)
            row[f'b{b}'] = dict(ratio=float((ang(bj['well']['rows']) - ang(bj['flat']['rows'])) / tn), theta_N_quad=tn, theta_N_grid=bj['theta_N'])
        out[f'{h:g}_{r}'] = row
(ROOT / 'results/EX-GC98/EX-GC98_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
