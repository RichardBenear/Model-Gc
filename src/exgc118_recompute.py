"""EX-GC118 separate recompute (raw records only): weights from a least-squares solve of the supertrace system; K_+ as
2a - xxyy/2 written out; F(0) and F'(0) by a Chebyshev degree-4 fit with numpy roots for F(-y); gauge residuals
re-normalised. -> EX-GC118_recompute.json. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC118'
phys = [0.1, 0.2, 0.3]; sets = dict(A=[0.4, 0.5, 0.6], B=[0.6, 0.75, 0.9])
rec = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
r116 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('*.json')]
r117 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC117/records').glob('lapse_*.json')]
g113 = {m: json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m in phys}
eq = lambda a, b: abs(a - b) < 1e-9


def W(M):
    A = np.array([[m ** (2 * k) for m in M] for k in range(3)]); b = -np.array([sum(f ** (2 * k) for f in phys) for k in range(3)])
    return [(m, 1.0) for m in phys] + list(zip(M, np.linalg.lstsq(A, b, rcond=None)[0]))


def val(kind, m, Q, lab):
    if any(eq(m, p) for p in phys):
        g = g113[min(phys, key=lambda p: abs(p - m))]
        if kind == 'uni' or (kind == 'tim' and Q == 0): return g['uni'][lab]['Pi']
        if kind == 'lapse': return g['lapse']['uni']['Pi'] if lab == 'uni' else next(r['resp']['Pi'] for r in r117 if eq(r['m'], m))
        return next(r['resp']['Pi'] for r in r116 if r['spin'] and r['kind'] == kind and r['L'] == 20 and eq(r['m'], m) and eq(r['Q'], Q) and r['label'] == lab)
    if kind == 'tim' and Q == 0: kind = 'uni'
    return next(r['resp']['Pi'] for r in rec if r['kind'] == kind and r['L'] == 20 and eq(r['m'], m) and eq(r['Q'], Q) and r['label'] == lab)


out = {}
for s, M in sets.items():
    Kp = KN = 0.0
    for m, w in W(M):
        Kp += w * ((2 * val('tim', m, 0.01, 'xx') - val('tim', m, 0.01, 'xxyy') / 2) - (2 * val('uni', m, 0, 'xx') - val('uni', m, 0, 'xxyy') / 2)) / 1e-4
        KN += w * (val('lapse', m, 0.01, 'x') - val('lapse', m, 0, 'uni')) / 1e-4
    out[s] = dict(ratio=2 * Kp / KN)
fl = W(sets['A']); xs, ys = [], []
for x in (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5):
    Q = x * 0.1; qh = 4 * math.sin(Q / 2) ** 2; xs.append(qh / 0.01); ys.append(sum(w * (val('tim', m, Q, 'xy') - val('uni', m, 0, 'xy')) for m, w in fl) / 2 / qh)
P = Chebyshev.fit(xs, ys, 4).convert(kind=np.polynomial.Polynomial); Fm = np.polynomial.Polynomial(P.coef * np.array([(-1) ** k for k in range(len(P.coef))]))
roots = [r.real for r in Fm.roots() if abs(r.imag) < 1e-9 and 0 < r.real < 4]
out['F'] = dict(F0=float(P(0)), dF0=float(P.deriv()(0)), zeros=roots)
B = {(r['m'], r['Q']): np.array(r['P_re']) for r in rec if r['kind'] == 'bil'}
d = sum(w * (B[(m, 0.02)] - B[(m, 0.0)]) for m, w in fl); s = (abs(d[12, 12]) + abs(d[13, 13])) / 2
out['gauge'] = dict(xi_t=float(np.sqrt((d[:10, 10] ** 2).sum()) / s), xi_y=float(np.sqrt((d[:10, 11] ** 2).sum()) / s))
(OUT / 'EX-GC118_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
