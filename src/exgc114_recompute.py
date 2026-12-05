"""EX-GC114 separate recompute (shares only raw records with the scorer). Weights solved afresh from STr M^2k = 0;
F refitted by least squares in a Chebyshev basis (degree 4) on the same window; ghost by numpy root finding on the
fitted polynomial F(-y) instead of a scan. -> EX-GC114_recompute.json. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC114'
recs = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
eq = lambda a, b: abs(a - b) < 1e-9


def weights(ms_f, ms_b):
    nb = len(ms_b); A = np.array([[b ** (2 * k) for b in ms_b] for k in range(nb)]); rhs = -np.array([sum(m ** (2 * k) for m in ms_f) for k in range(nb)])
    return [(m, 1.0) for m in ms_f] + list(zip(ms_b, np.linalg.solve(A, rhs)))


def get(m, L, Q):
    return next((r['resp']['Pi'] for r in recs if eq(r['m'], m) and r['L'] == L and eq(r['Q'], Q)), None)


SP = dict(A=lambda mu: weights([mu, 3 * mu], [math.sqrt(5) * mu]), C=lambda mu: weights([mu, 2 * mu, 3 * mu], [math.sqrt(7 / 3) * mu, math.sqrt(28 / 3) * mu]))
out = {}
for tag, fl, mu, L, qm in (('C01', SP['C'](0.1), 0.1, 20, (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5)), ('A01', SP['A'](0.1), 0.1, 20, (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5)),
                           ('C005', SP['C'](0.05), 0.05, 24, (0.1, 0.2, 0.5, 1, 1.5)), ('ferm01', [(0.1, 1.0)], 0.1, 20, (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5))):
    xs, ys = [], []
    for x in qm:
        Q = x * mu; v = [get(m, L, Q) for m, _ in fl]; v0 = [get(m, L, 0.0) for m, _ in fl]
        if None in v or None in v0: continue
        qh = 4 * math.sin(Q / 2) ** 2; xs.append(qh / mu ** 2); ys.append(sum(w * (a - b) for (m, w), a, b in zip(fl, v, v0)) / 2 / qh)
    if len(xs) < 5: out[tag] = 'incomplete'; continue
    ch = Chebyshev.fit(xs, ys, 4); P = ch.convert(kind=np.polynomial.Polynomial)
    Fm = np.polynomial.Polynomial(P.coef * np.array([(-1) ** k for k in range(len(P.coef))]))   # F(-y)
    roots = sorted(r.real for r in Fm.roots() if abs(r.imag) < 1e-9 and 0 < r.real < 4)
    out[tag] = dict(F0=float(P(0)), dF0=float(P.deriv()(0)), m_gh_over_mu=(math.sqrt(roots[0]) if roots else None), weights=fl)
(OUT / 'EX-GC114_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps({k: (v if isinstance(v, str) else {a: b for a, b in v.items() if a != 'weights'}) for k, v in out.items()}, indent=1))
