"""EX-GC124 separate recompute: reads raw records only (no import of the scorer or driver).
Different routes: least-squares PV weights; m_g from invariants written out by hand; C(tau) by direct cosine sum;
B3 zeros from a Chebyshev fit with numpy roots. Shared dependencies: raw records, GC118 result json (s = 1 values).
CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC124'
R = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(r['kind'], round(r['m'], 6), r['L'], round(r['Q'], 6), r['label'])] = r['resp']['Pi']
PH = [0.1, 0.2, 0.3]


def W(M, extra=None):
    rows = [lambda m: 1.0, lambda m: m * m, lambda m: m ** 4] + ([extra] if extra else [])
    A = np.array([[f(m) for m in M] for f in rows]); b = -np.array([sum(f(x) for x in PH) for f in rows])
    w = np.linalg.lstsq(A, b, rcond=None)[0]; return list(zip(PH + list(M), [1.0] * 3 + list(w)))


D = dict(A=W([0.4, 0.5, 0.6]), M6=W([0.4, 0.5, 0.6, 0.7], lambda m: m ** 6), M4ln=W([0.4, 0.5, 0.6, 0.7], lambda m: m ** 4 * math.log(m * m)))
g = lambda *k: R.get((k[0], round(k[1], 6), k[2], round(k[3], 6), k[4]))
out = {}
for d, fl in D.items():
    for s, L in ((0.5, 28), (0.5, 32), (math.sqrt(0.5), 24)):
        q = 0.01 * s; P = F = 0.0; ok = True
        for m, w in fl:
            u, t = g('uni', m * s, L, 0.0, 'xy'), g('tim', m * s, L, q, 'xy')
            if u is None or t is None: ok = False; break
            P += 0.5 * w * u; F += 0.5 * w * (t - u) / (2 * math.sin(q / 2)) ** 2
        out[f'{d}_s{s:.4f}_L{L}'] = dict(Pi0=P, F0=F, mg_over_mu=math.sqrt(abs(P) / F) / (0.1 * s)) if ok and F > 0 else None
# one G at s = 1/2: K+ for + pol along x: 2a - xxyy/2 (diag(0,1,-1)/sqrt2 has a = 1, b-part -1)
s, L, q = 0.5, 28, 0.005; Kp = KN = 0.0; ok = True
for m, w in D['A']:
    m = m * s; vals = [g('tim', m, L, q, 'xx'), g('uni', m, L, 0.0, 'xx'), g('tim', m, L, q, 'xxyy'), g('uni', m, L, 0.0, 'xxyy'), g('lapse', m, L, q, 'x'), g('lapse', m, L, 0.0, 'uni')]
    if None in vals: ok = False; break
    tx, ux, txy, uxy, lx, lu = vals
    Kp += w * ((2 * tx - txy / 2) - (2 * ux - uxy / 2)) / q ** 2; KN += w * (lx - lu) / q ** 2
out['oneG_s0.5'] = 2 * Kp / KN if ok else None
# C(tau) by direct sum
NQ = 64; C = {}
for m, lab in ((0.1, 'xy_s1'), (0.1, 'p_s1'), (0.2, 'xy_s1'), (0.3, 'xy_s1'), (0.1, 'xy_s0')):
    v = [g('ct', m, 20, 2 * math.pi * n / NQ, lab) for n in range(NQ // 2 + 1)]
    if None in v: C[f'{m}_{lab}'] = None; continue
    c = {}
    for tau in range(0, 21, 2):
        tot = v[0] + v[32] * (-1) ** tau + 2 * sum(v[n] * math.cos(2 * math.pi * n * tau / NQ) for n in range(1, 32))
        c[tau] = tot / NQ
    Hm = np.array([[c[4 + 2 * i + 2 * j] for j in range(4)] for i in range(4)]) * np.sign(c[4]); e = np.linalg.eigvalsh(Hm)
    C[f'{m}_{lab}'] = dict(C=c, signs=[int(np.sign(c[t])) for t in range(4, 21, 2)], eig_min_rel=float(e[0] / e[-1]))
out['C'] = C
# B3 by Chebyshev
B3 = {}
for d in ('100', '111'):
    for pol in ('p', 'x'):
        lab = f'{d}_{pol}'; ys, Ds = [], []
        for x in (0.0, 0.35, 0.75, 1.0, 1.5):
            Q = 0.1 * x; v = [g('b3', m, 20, Q, lab) for m, _ in D['A']]; u = [g('b3u', m, 20, 0.0, lab) for m, _ in D['A']]
            if None in v or None in u: break
            ys.append(4 * math.sin(Q / 2) ** 2); Ds.append(sum(w * (a - b) for (m, w), a, b in zip(D['A'], v, u)) / 2)
        if len(ys) < 5: B3[lab] = None; continue
        ch = Chebyshev.fit(ys, Ds, 4, domain=[-0.04, 0.03]); ymin = -4 * math.sinh(0.09) ** 2
        rr = [z.real for z in ch.roots() if abs(z.imag) < 1e-10 and ymin <= z.real <= 0]
        B3[lab] = dict(omegas_over_mu=sorted(2 * math.asinh(math.sqrt(-z) / 2) / 0.1 for z in rr),
                       c=[2 * math.asinh(math.sqrt(-z) / 2) / 0.05 for z in rr], dDdy=[float(ch.deriv()(z)) for z in rr])
out['B3'] = B3
(OUT / 'EX-GC124_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print(json.dumps(out, indent=1, default=float)[:4000])
