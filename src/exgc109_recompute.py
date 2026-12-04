"""EX-GC109 recompute (separate analysis path): explicit supertrace sums from raw records for K_N and the [111] x
speed (explicit TT contraction via exgc108_recompute's formulas), every grid. -> EX-GC109_recompute.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC109'; Q = 0.02
R = {}
for d in (ROOT / 'results/EX-GC108/records', OUT / 'records'):
    for p in d.glob('*.json'):
        r = json.loads(p.read_text())
        if abs(r.get('q', 0.02) - 0.02) > 1e-12: continue
        k = (round(r['m'], 6), r['L'])
        if k not in R or 's_tim' in r: R[k] = r
SP = dict(A=((1.0, 1), (3.0, 1), (5 ** 0.5, -2)), B=((1.0, 1), (2.0, 1), (2.5 ** 0.5, -2)))
n = np.ones(3) / 3 ** .5; u = np.cross(n, [0, 0, 1.0]); u /= np.linalg.norm(u); v = np.cross(n, u); ex = (np.outer(u, v) + np.outer(v, u)) / 2 ** .5
def quad(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2; d = np.diag(e)
    return a * (d ** 2).sum() + b * (np.outer(d, d).sum() - (d ** 2).sum()) + c * ((e ** 2).sum() - (d ** 2).sum())
out = {}
for spec, runs in (('A', [(0.05, 16), (0.05, 20), (0.05, 24), (0.1, 16)]), ('B', [(0.2, 16), (0.1, 16), (0.05, 20)])):
    for mu, L in runs:
        rs = [(w, R[(round(f * mu, 6), L)]) for f, w in SP[spec]]
        KN = sum(w * (r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']) for w, r in rs) / Q ** 2
        Qt = {k: sum(w * (r['tim'][k]['Pi'] - r['uni'][k]['Pi']) for w, r in rs) / Q ** 2 for k in ('xx', 'xxyy', 'xy')}
        Ks = sum(w * (r['spa']['111_x']['Pi'] - quad({k: r['uni'][k]['Pi'] for k in Qt}, ex)) for w, r in rs) / Q ** 2
        out[f'{spec}_mu{mu}_L{L}'] = dict(K_N=KN, speed_111x=float(np.sqrt(Ks / quad(Qt, ex))) if Ks * quad(Qt, ex) > 0 else None,
                                         single_flavour_KN=rs[0][1]['lapse']['x']['Pi'] / Q ** 2 - rs[0][1]['lapse']['uni']['Pi'] / Q ** 2)
(OUT / 'EX-GC109_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
