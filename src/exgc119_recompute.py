"""EX-GC119 separate recompute (raw records only): PV weights solved here from the supertrace rows (m^0,2,4,6 and
m^4 ln m^2) by least squares; K_+ as 2a - xxyy/2 written out; Pi(0) summed directly; F(0) by a Chebyshev degree-4 fit
with numpy roots for F(-y); gauge residuals re-normalised. -> EX-GC119_recompute.json. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC119'
phys = [0.1, 0.2, 0.3]
rows = dict(c0=lambda m: 1.0, c2=lambda m: m ** 2, c4=lambda m: m ** 4, c6=lambda m: m ** 6, c4l=lambda m: m ** 4 * math.log(m ** 2))
designs = dict(M6=([0.4, 0.5, 0.6, 0.7], ['c0', 'c2', 'c4', 'c6']), M4ln=([0.4, 0.5, 0.6, 0.7], ['c0', 'c2', 'c4', 'c4l']),
               both=([0.4, 0.5, 0.6, 0.7, 0.8], ['c0', 'c2', 'c4', 'c6', 'c4l']))
rec = [json.loads(p.read_text()) for d in ('EX-GC118', 'EX-GC119') for p in (ROOT / 'results' / d / 'records').glob('*.json')]
r116 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('*.json')]
r117 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC117/records').glob('lapse_*.json')]
g113 = {m: json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m in phys}
eq = lambda a, b: abs(a - b) < 1e-9


def W(M, C):
    A = np.array([[rows[c](m) for m in M] for c in C]); b = -np.array([sum(rows[c](f) for f in phys) for c in C])
    return [(m, 1.0) for m in phys] + list(zip(M, np.linalg.lstsq(A, b, rcond=None)[0]))


def val(kind, m, Q, lab):
    if any(eq(m, p) for p in phys):
        g = g113[min(phys, key=lambda p: abs(p - m))]
        if kind == 'uni' or (kind == 'tim' and Q == 0): return g['uni'][lab]['Pi']
        if kind == 'lapse': return g['lapse']['uni']['Pi'] if lab == 'uni' else next(r['resp']['Pi'] for r in r117 if eq(r['m'], m))
        return next(r['resp']['Pi'] for r in r116 if r['spin'] and r['kind'] == kind and r['L'] == 20 and eq(r['m'], m) and eq(r['Q'], Q) and r['label'] == lab)
    if kind == 'tim' and Q == 0: kind = 'uni'
    return next(r['resp']['Pi'] for r in rec if r['kind'] == kind and r['L'] == 20 and eq(r['m'], m) and eq(r['Q'], Q) and r['label'] == lab)


B = {(round(r['m'], 6), r['Q']): np.array(r['P_re']) for r in rec if r['kind'] == 'bil'}
out = {}
for name, (M, C) in designs.items():
    fl = W(M, C); o = dict(weights=[float(w) for _, w in fl[3:]])
    Kp = KN = 0.0
    for m, w in fl:
        Kp += w * ((2 * val('tim', m, 0.01, 'xx') - val('tim', m, 0.01, 'xxyy') / 2) - (2 * val('uni', m, 0, 'xx') - val('uni', m, 0, 'xxyy') / 2)) / 1e-4
        KN += w * (val('lapse', m, 0.01, 'x') - val('lapse', m, 0, 'uni')) / 1e-4
    o['oneG'] = 2 * Kp / KN
    xs, ys = [], []
    for x in (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5):
        Q = x * 0.1; qh = 4 * math.sin(Q / 2) ** 2; xs.append(qh / 0.01); ys.append(sum(w * (val('tim', m, Q, 'xy') - val('uni', m, 0, 'xy')) for m, w in fl) / 2 / qh)
    P = Chebyshev.fit(xs, ys, 4).convert(kind=np.polynomial.Polynomial); Fm = np.polynomial.Polynomial(P.coef * np.array([(-1) ** k for k in range(len(P.coef))]))
    o.update(F0=float(P(0)), dF0=float(P.deriv()(0)), zeros=[r.real for r in Fm.roots() if abs(r.imag) < 1e-9 and 0 < r.real < 4])
    Pi0 = sum(w * val('uni', m, 0, 'xy') for m, w in fl) / 2; o.update(Pi0=float(Pi0), m_g_over_mu=float(math.sqrt(abs(Pi0) / P(0)) / 0.1))
    d = sum(w * (B[(round(m, 6), 0.02)] - B[(round(m, 6), 0.0)]) for m, w in fl); s = (abs(d[12, 12]) + abs(d[13, 13])) / 2
    o['gauge'] = dict(xi_t=float(np.sqrt((d[:10, 10] ** 2).sum()) / s), xi_y=float(np.sqrt((d[:10, 11] ** 2).sum()) / s))
    out[name] = o
(OUT / 'EX-GC119_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
