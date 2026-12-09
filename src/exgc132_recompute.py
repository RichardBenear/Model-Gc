"""EX-GC132 separate recompute. Reads only the raw records (and GC124's L 28 uniform records). Different paths:
PV weights by least squares; uniform matrix written out element by element; kernel assembled in the full 10-component
coordinate list directly; modes from the bordered quadratic eigenproblem [[M(u), G(u)], [G(u)^T, 0]] (M = alpha +
gamma u + beta u^2, G = gauge columns) linearised and solved with scipy.linalg.eig (scorer: FFT-sampled determinants
of the transverse-basis blocks); amplitudes by the bordered solve (scorer: transverse basis). Residues by a 1024-point
contour of the bordered amplitude (deviation from the plan's 'partial fractions', logged before production).
Shared: the raw records, exgc132_stage0.gauge_residual definition is re-implemented here. CVM, our construction."""
import json, os, sys
from pathlib import Path
import numpy as np, scipy.linalg as sl
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC132'
REC = Path(os.environ.get('GC132_REC', OUT / 'records')); R124 = ROOT / 'results/EX-GC124/records'
MS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6); MU1 = 0.1
IDX = [(3, 3), (0, 3), (0, 0), 's', (1, 3), (0, 1), 'p', (1, 2), (2, 3), (0, 2)]          # 10 coordinates


def T10(i):
    e = np.zeros((4, 4)); k = IDX[i]
    if k == 's': e[1, 1] = e[2, 2] = np.sqrt(0.5)
    elif k == 'p': e[1, 1], e[2, 2] = np.sqrt(0.5), -np.sqrt(0.5)
    else:
        a, b = k; e[a, b] = e[b, a] = 1.0; e /= np.linalg.norm(e)
    return e


TS = [T10(i) for i in range(10)]
coord = lambda h: np.array([np.sum(t * h) for t in TS])
load = lambda f: json.loads(f.read_text())


def rec(kind, m, L):
    f = REC / f"{kind}_m{m:.6f}_L{L}_q{0.1 * MU1 * (m / m):.6f}_B.json"
    for p in REC.glob(f"{kind}_m{m:.6f}_L{L}_q*_B.json"): return load(p)
    return None


def uniform10(m, L):
    if L == 28: v = {k: load(R124 / f"uni_m{m:.6f}_L28_Q0.000000_{k}.json")['resp']['Pi'] for k in ('xx', 'xxyy', 'xy')}
    else: v = {k: load(REC / f"uni_m{m:.6f}_L{L}_q0.000000_{k}.json")['resp']['Pi'] for k in ('xx', 'xxyy', 'xy')}
    a = v['xx']; b = (v['xxyy'] - 2 * a) / 2; c = v['xy'] / 2; U = np.zeros((10, 10))
    for i in range(10):
        for j in range(10):
            e, f = TS[i], TS[j]; s_ = 0.0
            for x in range(4):
                for y in range(4):
                    if x == y: s_ += a * e[x, x] * f[y, y]
                    else: s_ += b * e[x, x] * f[y, y] + c * e[x, y] * f[x, y]
            U[i, j] = s_
    return U


def p10(P8):
    """8x8 record (upper pairs) -> 10x10 in this file's coordinate order (vector block copied to z)."""
    P = np.array(P8); P = np.where(P != 0, P, P.T); M = np.zeros((10, 10)); M[:8, :8] = P; M[8:, 8:] = P[4:6, 4:6]; return M


def wts():
    A = np.array([[m ** e for m in MS] for e in (0, 2, 4)]); b = np.zeros(3)
    phys = np.diag([1, 1, 1, 0, 0, 0]); A6 = np.vstack([A, np.eye(6)[:3]]); b6 = np.concatenate([b, np.ones(3)])
    return np.linalg.lstsq(A6, b6, rcond=None)[0]


def kernel(kind, s, L, Lu=None):
    q = 0.1 * MU1 * s * (2 if kind == 'ax2' else 1); K = np.zeros((10, 10))
    for m0, w in zip(MS, wts()):
        m = round(m0 * s, 12); r = rec(kind, m, L)
        if r is None: return None
        K += w * (p10(r['resp']['P']) - uniform10(m, Lu or L)) / q ** 2
    return K


SW = [2, 1, 0, 3, 5, 4, 6, 7, 9, 8]
TP = np.array([0, 1, 0, 0, 1, 0, 0, 0, 1, 0])


def abg(s, L):
    b = kernel('ax', s, L); d = kernel('dg', s, L)
    if b is None or d is None: return None
    a = b[np.ix_(SW, SW)]; g = (2 * d - a - b) * (TP[:, None] != TP[None, :]); return a, b, g


def gauge_cols(u):
    p = np.array([1, 0, 0, u], complex); return np.array([coord(np.outer(p, e) + np.outer(e, p)) for e in np.eye(4)]).T


def modes(a, b, g):
    """Finite roots u of det [[a + g u + b u^2, G(u)], [G(u)^T, 0]] by companion linearisation."""
    G0 = gauge_cols(0.0).real; G1 = (gauge_cols(1.0) - gauge_cols(0.0)).real
    Z = np.zeros((4, 4))
    A0 = np.block([[a, G0], [G0.T, Z]]); A1 = np.block([[g, G1], [G1.T, Z]]); A2 = np.block([[b, np.zeros((10, 4))], [np.zeros((4, 10)), Z]])
    n = 14; I = np.eye(n); O = np.zeros((n, n))
    L = np.block([[O, I], [-A0, -A1]]); R = np.block([[I, O], [O, A2]])
    w = sl.eig(L, R, right=False); w = w[np.isfinite(w)]; return w[np.abs(w) < 1e3]


def amp(a, b, g, u, Tt, O):
    M = a + g * u + b * u * u; G = gauge_cols(u); n = 10
    Bm = np.block([[M, G], [G.T, np.zeros((4, 4))]]); rhs = np.concatenate([coord(Tt), np.zeros(4)])
    h = np.linalg.solve(Bm, rhs)[:n]; return coord(O) @ h


def src(u, key):
    e = lambda i, j: (lambda z: (z.__setitem__((i, j), 1.0), z.__setitem__((j, i), 1.0), z)[2])(np.zeros((4, 4), complex))
    if key == 'S1': return e(3, 3) - u * e(0, 3) + u * u * e(0, 0)
    if key == 'C': return e(1, 2)
    if key == 'P': return e(1, 1) - e(2, 2)


def res(f, z, r=1e-3, n=1024):
    th = 2 * np.pi * (np.arange(n) + 0.5) / n; return np.mean([f(z + r * np.exp(1j * t)) * r * np.exp(1j * t) for t in th])


def main():
    out = {}
    for s, L in ((1.0, 20), (0.5, 28)):
        c = abg(s, L)
        if c is None: continue
        a, b, g = c; o = {}
        u = modes(a, b, g); v = 1j * u; v = v[v.real >= -1e-9]
        far = [x for x in v if abs(x - 1) > 1e-6]
        o['speeds_non_lightcone'] = sorted([[float(x.real), float(x.imag)] for x in far])
        o['max_dev'] = float(max(abs(x - 1) for x in far)) if far else 0.0
        newton = amp(a, b, g, 0.0, src(0.0, 'S1'), src(0.0, 'S1'))
        o['G_ratio'] = {X: float(abs(res(lambda uu: amp(a, b, g, uu, src(uu, X), src(uu, X)), 1j)) / abs(newton) / 2) for X in ('C', 'P')}
        o['eps_N'] = float(b[0, 0] / a[7, 7])
        # gauge residual, re-implemented: max_mu |K g| / (|K|_2 |g|) at axis-t and diagonal, |p| = 1
        rg = 0.0
        for p in (np.array([0, 0, 0, 1.0]), np.array([1, 0, 0, 1.0]) / np.sqrt(2)):
            K = a * p[0] ** 2 + b * p[3] ** 2 + g * p[0] * p[3]; nK = np.linalg.norm(K, 2)
            for mu in range(4):
                e = np.eye(4)[mu]; gv = coord(np.outer(p, e) + np.outer(e, p)); rg = max(rg, np.linalg.norm(K @ gv) / nK / np.linalg.norm(gv))
        o['rho_g'] = float(rg); out[str(s)] = o
    (OUT / 'EX-GC132_recompute.json').write_text(json.dumps(out, indent=1) + '\n') if REC == OUT / 'records' else None
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
