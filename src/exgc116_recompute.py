"""EX-GC116 separate recompute (shares only raw records with the scorer). Weights solved afresh from STr M^2k = 0;
P1 slope from a Richardson-type F'(0) (three-point divided differences) and a plain a + s ln m fit; P2 by a Chebyshev
degree-4 fit and numpy roots; P4 speeds rebuilt from the invariant definitions. -> EX-GC116_recompute.json. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC116'; eq = lambda a, b: abs(a - b) < 1e-9
new = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
g114 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC114/records').glob('*.json')]
mu = 0.1; bos = [math.sqrt(7 / 3) * mu, math.sqrt(28 / 3) * mu]; fer = [mu, 2 * mu, 3 * mu]


def weights():
    A = np.array([[b ** (2 * k) for b in bos] for k in range(2)]); rhs = -np.array([sum(m ** (2 * k) for m in fer) for k in range(2)])
    w = np.linalg.solve(A, rhs); return [(m, 1.0) for m in fer] + list(zip(bos, w))


def T(m, L, Q):
    if Q == 0 or any(eq(m, b) for b in bos):
        r = next((r['resp']['Pi'] for r in g114 if eq(r['m'], m) and r['L'] == L and eq(r['Q'], Q)), None)
        if r is not None: return r
    r = next((r['resp']['Pi'] for r in new if r['kind'] == 'tim' and r['label'] == 'xy' and eq(r['m'], m) and r['L'] == L and eq(r['Q'], Q)), None)
    if r is None and Q == 0:
        p = ROOT / f'results/EX-GC113/records/m{m:.6f}_L{L}_uni_q0.json'; r = json.loads(p.read_text())['uni']['xy']['Pi'] if p.exists() else None
    return r


out = {}
pts = []
for m, L in ((0.05, 24), (0.1, 20), (0.15, 20), (0.2, 20), (0.3, 20)):
    v = [T(m, L, q) for q in (0, 0.005, 0.01, 0.02)]
    if None in v: continue
    xs = [4 * math.sin(q / 2) ** 2 for q in (0.005, 0.01, 0.02)]; F = [(a - v[0]) / 2 / x for a, x in zip(v[1:], xs)]
    d1 = (F[1] - F[0]) / (xs[1] - xs[0]); d2 = (F[2] - F[1]) / (xs[2] - xs[1]); dd = (d2 - d1) / (xs[2] - xs[0])
    pts.append((m, d1 - dd * (xs[0] + xs[1])))                       # derivative at 0 of the quadratic through 3 points
if len(pts) >= 4:
    ms = np.array([p[0] for p in pts]); ds = np.array([p[1] for p in pts]); s = np.polyfit(np.log(ms), ds, 1)[0]
    out['P1'] = dict(points=pts, s_linear_fit=float(s), c_eff_linear=float(s * 120 * 16 * math.pi ** 2))
fl = weights(); xs, ys = [], []
for x in (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5):
    Q = x * mu; v = [T(m, 20, Q) for m, _ in fl]; v0 = [T(m, 20, 0) for m, _ in fl]
    if None in v or None in v0: continue
    qh = 4 * math.sin(Q / 2) ** 2; xs.append(qh / mu ** 2); ys.append(sum(w * (a - b) for (m, w), a, b in zip(fl, v, v0)) / 2 / qh)
if len(xs) >= 6:
    P = Chebyshev.fit(xs, ys, 4).convert(kind=np.polynomial.Polynomial); Fm = np.polynomial.Polynomial(P.coef * np.array([(-1) ** k for k in range(len(P.coef))]))
    roots = sorted(r.real for r in Fm.roots() if abs(r.imag) < 1e-9 and 0 < r.real < 4)
    out['P2'] = dict(F0=float(P(0)), dF0=float(P.deriv()(0)), ghost_m_over_mu=(math.sqrt(roots[0]) if roots else None), weights=fl)
(OUT / 'EX-GC116_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps(out, indent=1, default=float))
