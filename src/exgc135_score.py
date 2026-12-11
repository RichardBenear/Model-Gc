"""EX-GC135 scorer (forecasts frozen in spec/EX-GC135_plan.md, 61f1340) -> results/EX-GC135/EX-GC135_results.json.
Balanced real-frequency kernel on each complex-Q circle (mirror points from K(-conj Q) = T conj K(Q) T), Taylor
interpolation (FFT, degree 7), GC132 Stage 0 projection with u = Q/k and form = K(uk)/k^2, roots in the disk
|u + i| < 0.9 RF by argument principle + Newton, TT residues vs GC132's static S1 amplitude. CVM, our construction."""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc132_stage0 as S0, exgc132_score as SC
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC135'
REC = Path(os.environ.get('GC135_REC', OUT / 'records')); R132 = ROOT / 'results/EX-GC132/records'
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6); MU = 0.1; RF = 0.35; M = 8; JS = (0, 1, 4, 5)
MIRROR = {0: 3, 1: 2, 4: 7, 5: 6}
TSIGN = np.where(SC.TPAR == 1, -1.0, 1.0)
k6 = lambda v: round(float(v), 6)


def load():
    R = {}
    for p in REC.glob('*.json'):
        r = json.loads(p.read_text()); R[(r['kind'], k6(r['m']), r['L'], k6(r['k']), r['j'])] = r
    return R


RECS = load()


def sym(P):
    P = np.array(P, complex); Mx = np.zeros((8, 8), complex)
    for a, b in SC.PAIRS: Mx[a, b] = Mx[b, a] = P[a][b] if a <= b else P[b][a]
    return Mx


def Pc(r): return sym(np.array(r['P_re']) + 1j * np.array(r['P_im']))


def uni(m, L):
    if L == 20:
        g = lambda k: json.loads((R132 / f"uni_m{m:.6f}_L20_q0.000000_{k}.json").read_text())['resp']['Pi']
    else:
        g = lambda k: RECS[('uni', k6(m), L, 0.0, ('xx', 'xxyy', 'xy').index(k))]['Pi']
    a = g('xx'); b = (g('xxyy') - 2 * a) / 2; c = g('xy') / 2
    def B(e, f):
        de, df = np.diag(e), np.diag(f); off = ~np.eye(4, dtype=bool)
        return a * (de * df).sum() + b * np.outer(de, df)[off].sum() + c * (e * f)[off].sum()
    return np.array([[B(e, f) for f in SC.ES] for e in SC.ES])


def circle(k, L):
    """Balanced kernel at the 8 circle points (index j), or None if records are missing."""
    W = SC.weights(); V = {}
    for j in JS:
        tot = 0
        for m0, w in W:
            r = RECS.get(('c', k6(m0), L, k6(k), j))
            if r is None: return None
            tot = tot + w * (Pc(r) - uni(m0, L))
        V[j] = tot; V[MIRROR[j]] = TSIGN[:, None] * np.conj(tot) * TSIGN[None, :]
    return np.array([V[j] for j in range(M)])


def taylor(vals, R, deg=7):
    th = 2 * np.pi * (np.arange(M) + 0.5) / M; z = R * np.exp(1j * th)
    if deg == M - 1:
        Vm = np.vander(z, M, increasing=True); return np.linalg.solve(Vm, vals.reshape(M, -1)).reshape((M,) + vals.shape[1:])
    Vm = np.vander(z, deg + 1, increasing=True); c = np.linalg.lstsq(Vm, vals.reshape(M, -1), rcond=None)[0]
    return c.reshape((deg + 1,) + vals.shape[1:])


def ext10(Mx):
    N = np.zeros((10, 10), complex); N[:8, :8] = Mx; N[8:, 8:] = Mx[4:6, 4:6]; return N


def make_form(c, k):
    Q0 = -1j * k
    def Kof(Q):
        d = Q - Q0; return sum(cn * d ** n for n, cn in enumerate(c))
    def form(p, h1, h2):
        u = p[3]; Mx = ext10(Kof(u * k)) / k ** 2
        c1 = np.array([np.sum(e * h1) for e in SC.ES10]); c2 = np.array([np.sum(e * h2) for e in SC.ES10]); return c1 @ Mx @ c2
    return form


def detf(form, block):
    def f(u):
        p = np.array([1, 0, 0, u], complex); B = S0.phys_basis(u)[block]
        return np.linalg.det(np.array([[form(p, a, b) for b in B] for a in B]))
    return f


RD = 0.9 * RF                                                  # search disk radius in u (centre -i)


def count(f, n=4096):
    th = 2 * np.pi * np.arange(n) / n; vals = np.array([f(-1j + RD * np.exp(1j * t)) for t in th])
    ph = np.unwrap(np.angle(np.append(vals, vals[0]))); return int(round((ph[-1] - ph[0]) / (2 * np.pi)))


def roots(f, ngrid=7):
    found = []
    xs = np.linspace(-0.8 * RD, 0.8 * RD, ngrid)
    for a in xs:
        for b in xs:
            u = -1j + a + 1j * b
            for _ in range(60):
                h = 1e-7; d = (f(u + h) - f(u - h)) / (2 * h); fu = f(u)
                if d == 0: break
                st = fu / d; u = u - st
                if abs(u + 1j) > 1.5 * RD: break
                if abs(st) < 1e-13: break
            if abs(u + 1j) < RD and abs(f(u)) < 1e-9 * max(1e-300, abs(f(-1j + 0.5 * RD))):
                if all(abs(u - w) > 1e-7 for w in found): found.append(u)
    return found


def newton132():
    form = SC.make_form(SC.coeffs(1.0, 20)); return S0.TGT(form, 0.0, 'S', 'S1'), SC.measures(form)


def analyse(vals, k, deg=7):
    c = taylor(vals, RF * k, deg); form = make_form(c, k); out = dict(blocks={})
    tail = float(np.abs(c[-1]).max() * (RF * k) ** (len(c) - 1) / np.abs(c[0]).max()); out['taylor_tail'] = tail
    for blk in ('S', 'V', 'P', 'C'):
        f = detf(form, blk); n = count(f); rs = roots(f)
        out['blocks'][blk] = dict(count=n, v=[[float((1j * u).real), float((1j * u).imag)] for u in rs], u=[[u.real, u.imag] for u in rs])
    nw, _ = newton132(); G = {}
    for X in ('P', 'C'):
        us = out['blocks'][X]['u']
        if len(us) == 1:
            u0 = us[0][0] + 1j * us[0][1]; r = S0.residues(lambda u: S0.TGT(form, u, X, X), [u0])[0]; G[X] = float(abs(r) / abs(nw) / 2)
    out['G_rad'] = G; out['G_rad_mean'] = float(np.mean(list(G.values()))) if G else None
    return out


def match(a, b):
    """max over a's roots of distance to the nearest of b's roots (speed units)."""
    if len(a) != len(b) or not a: return None
    return float(max(min(abs(complex(*x) - complex(*y)) for y in b) for x in a))


def score():
    _, m132 = newton132(); GREF = m132['G_ratio_mean']
    res = dict(GC132_G_ratio_mean=GREF, gates={}, runs={})
    g = RECS.get(('g1a', 0.1, 20, 0.01, 0))
    if g:
        ref = json.loads((R132 / 'ax_m0.100000_L20_q0.010000_B.json').read_text())['resp']['P']
        A = Pc(g).real; B = SC.sym8(ref); res['gates']['G1a'] = float(np.abs(A - B).max() / np.abs(B).max())
    g = RECS.get(('g1b', 0.1, 16, k6(MU), 2)); s = RECS.get(('c', 0.1, 16, k6(MU), 1))
    if g and s:
        mir = TSIGN[:, None] * np.conj(Pc(s)) * TSIGN[None, :]; res['gates']['G1b'] = float(np.abs(Pc(g) - mir).max() / np.abs(Pc(g)).max())
    g = RECS.get(('g1c', 0.3, 8, 0.0, 0))
    if g: res['gates']['G1c'] = g['cauchy_rel']
    for k, L in ((MU, 20), (MU, 16), (0.5 * MU, 16)):
        v = circle(k, L)
        if v is None: continue
        a7 = analyse(v, k); a5 = analyse(v, k, deg=5); a7['deg5'] = a5
        res['runs'][f'k{k6(k)}_L{L}'] = a7
    json.dump(res, open(OUT / 'EX-GC135_raw.json', 'w'), indent=1, default=lambda o: [o.real, o.imag] if isinstance(o, complex) else str(o))
    # ---------------- scoring (frozen) ----------------
    sc = {}; R = res['runs']; tol = dict(speed=0.01, im=0.09, G=0.02)
    def scored(key):
        r = R.get(key);
        if r is None: return None
        ok = {}
        tt = [complex(*v) for X in ('P', 'C') for v in r['blocks'][X]['v']]
        ok['T1'] = bool(len(tt) == 2 and all(abs(v.real - 1) <= 0.01 and abs(v.imag) <= 1e-3 for v in tt))
        ok['T2'] = bool(r['G_rad_mean'] is not None and abs(r['G_rad_mean'] / GREF - 1) <= 0.02)
        S = [complex(*v) for v in r['blocks']['S']['v']]; Vv = [complex(*v) for v in r['blocks']['V']['v']]
        ok['X1'] = bool(len(S) == 4 and len(Vv) == 2 and all(0.09 <= abs(v.imag) <= 0.30 for v in S + Vv))
        ok['X2'] = bool(S + Vv and all(0.85 <= v.real <= 1.15 for v in S + Vv))
        ok['counts_match_roots'] = {X: r['blocks'][X]['count'] == len(r['blocks'][X]['v']) for X in r['blocks']}
        # G3: degree 7 vs 5
        g3 = {}
        for X in ('S', 'V', 'P', 'C'):
            g3[X] = match(r['blocks'][X]['v'], r['deg5']['blocks'][X]['v'])
        ok['G3'] = g3; ok['G3_pass'] = bool(all(g3[X] is not None for X in g3) and max(g3['S'], g3['V']) <= 0.03 and max(g3['P'], g3['C']) <= 0.0033)
        return ok
    for key in R: sc[key] = scored(key)
    a, b = R.get(f'k{k6(MU)}_L20'), R.get(f'k{k6(MU)}_L16')
    if a and b:
        g2 = {X: match(a['blocks'][X]['v'], b['blocks'][X]['v']) for X in ('S', 'V', 'P', 'C')}
        gG = abs(a['G_rad_mean'] - b['G_rad_mean']) / GREF if a['G_rad_mean'] and b['G_rad_mean'] else None
        sc['G2'] = dict(shift=g2, G_rad=gG, pass_TT=bool(g2['P'] is not None and g2['C'] is not None and max(g2['P'], g2['C']) <= 0.0033),
                        pass_extra=bool(g2['S'] is not None and g2['V'] is not None and max(g2['S'], g2['V']) <= 0.03),
                        pass_G=bool(gG is not None and gG <= 0.0067))
    res['scores'] = sc
    # growth summary
    res['growth'] = {key: dict(max_im_v=max([abs(v[1]) for X in ('S', 'V') for v in r['blocks'][X]['v']] or [0])) for key, r in R.items()}
    json.dump(res, open(OUT / 'EX-GC135_results.json', 'w'), indent=1, default=lambda o: [o.real, o.imag] if isinstance(o, complex) else str(o))
    return res


if __name__ == '__main__':
    print(json.dumps(score(), indent=1, default=str))
