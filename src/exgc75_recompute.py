"""EX-GC75 second path. (1) Q, J, eta, lambda* for the boosted knots from NumPy orientation sums (exgc26b2.orient), not
the C++ kernel. (2) K2 field strength by a least-squares A/r fit and a log-log slope of the stored radial profiles, separate
from the summary's mean of r(1 - N). Shared: rest states, 26B boost, 26B2 stencil definition. EXPLORATORY."""
import itertools, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X, exgc26b2 as b2, exgc26a_skyrmion as ref
R = X.OUT; K1 = json.loads((R / 'K1.json').read_text()); out = {}
def totals(G, p, v):
    t = dict(e2=0., e4=0., k2=0., k4=0., P=0.)
    for s in itertools.product((-1, 1), repeat=3):
        m, d, D = b2.orient(G, p, s); tr = D[0, 0] + D[1, 1] + D[2, 2]; vv = (v * v).sum(0); vd = [(v * x).sum(0) for x in d]
        t['e2'] += (tr * m).sum() / 8; t['e4'] += (.5 * (tr * tr - (D * D).sum((0, 1))) * m).sum() / 8
        t['k2'] += (vv * m).sum() / 8; t['k4'] += ((tr * vv - sum(x * x for x in vd)) * m).sum() / 8
        t['P'] += (-2 * ((1 + tr) * vd[0] - sum(D[0, j] * vd[j] for j in range(3))) * m).sum() / 8
    f = G.h ** 3 / X.NORM; return {k: float(x * f) for k, x in t.items()}
for h in (0.2, 0.15):
    G, p, _ = X.rest(h); E = K1[f'h{h:g}']['E']; rows = {}
    for u in (0.1, 0.2, 0.3):
        q, v = X.boost(G, p, u); t = totals(G, q, v); Q = 4 * t['k2'] + 2 * t['k4'] + 2 * t['e4']; g = 1 / np.sqrt(1 - u * u)
        eta = t['P'] * (1 + u * u) / (Q * u); k = K1[f'h{h:g}']['boost'][str(u)]
        rows[str(u)] = dict(Q_over_gE=Q / (g * E), J_over_guE=t['P'] / (g * u * E), lam_star=4 / eta,
                            dQ=Q - k['q'], dJ=t['P'] - k['P'][0], dlam=4 / eta - k['lam_star'])
        print(h, u, rows[str(u)], flush=True)
    out[f'h{h:g}'] = rows
mv = json.loads((R / 'K2move.json').read_text()); end = mv['rows'][-1]; g = 1 / np.sqrt(1 - mv['u'] ** 2); fits = {}
for d in ('(0, 1, 0)', '(0, 0, 1)'):
    pr = mv['profile_end'][d]; r = np.array(pr['r']); m = (r >= 3) & (r <= 9)
    for key, pred in (('one_minus_N', X.KAPPA * g * end['Q'] / (4 * np.pi)), ('Bx', -X.LAM * X.KAPPA * g * end['P'][0] / (4 * np.pi))):
        y = np.array(pr[key])[m]; A = float((y / r[m]).sum() / (1 / r[m] ** 2).sum()); slope = float(np.polyfit(np.log(r[m]), np.log(abs(y)), 1)[0])
        fits[f'{d} {key}'] = dict(A_ls=A, ratio=A / pred, loglog_slope=slope)
out['K2_fits'] = fits; print(json.dumps(fits, indent=1))
X.save('recompute', out)
