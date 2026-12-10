"""EX-GC135 separate recompute (reads raw records only) -> results/EX-GC135/EX-GC135_recompute.json.
Differences from the scorer: least-squares PV weights; t-parity of each tensor counted from its components; polynomial
fit in z = (Q - Q0)/R by numpy.polyfit; modes from BORDERED determinants (block kernel plus the transversality
constraints (h p)_mu = 0 as Lagrange rows, no transverse basis); roots by Delves-Lyness contour moments then secant
refinement; TT residues from the analytic derivative of the fitted kernel. Shared: raw records, GC132 L 20 uniform
records, GC132 static S1 amplitude (via exgc132_score). CVM, our construction."""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc132_score as SC, exgc132_stage0 as S0
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC135'
REC = Path(os.environ.get('GC135_REC', OUT / 'records')); R132 = ROOT / 'results/EX-GC132/records'
BASE = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]; MU = 0.1; RF = 0.35
ES = SC.ES; NT = len(ES)
PAR = np.array([-1.0 if abs(e[3, :3]).sum() > 0 else 1.0 for e in ES])      # one time index -> odd
BLOCKS = dict(S=[0, 1, 2, 3], V=[4, 5], P=[6], C=[7]); DIRS = dict(S=[3, 0], V=[1], P=[], C=[])


def recs():
    out = {}
    for p in REC.glob('*.json'):
        r = json.loads(p.read_text()); out[(r['kind'], round(r['m'], 6), r['L'], round(r['k'], 6), r['j'])] = r
    return out


R = recs()


def full(r):
    A = np.array(r['P_re']) + 1j * np.array(r['P_im']); B = np.zeros((NT, NT), complex)
    for a in range(NT):
        for b in range(a, NT): B[a, b] = B[b, a] = A[a, b] if A[a, b] != 0 else A[b, a]
    return B


def uni(m, L):
    def g(k):
        if L == 20: return json.loads((R132 / f"uni_m{m:.6f}_L20_q0.000000_{k}.json").read_text())['resp']['Pi']
        return R[('uni', m, L, 0.0, ['xx', 'xxyy', 'xy'].index(k))]['Pi']
    xx, xxyy, xy = g('xx'), g('xxyy'), g('xy'); U = np.zeros((NT, NT))
    for a, e in enumerate(ES):
        for b, f in enumerate(ES):
            de, df = np.diag(e), np.diag(f)
            U[a, b] = xx * (de * df).sum() + 0.5 * (xxyy - 2 * xx) * (np.outer(de, df).sum() - (de * df).sum()) + 0.5 * xy * (e * f * (1 - np.eye(4))).sum()
    return U


def pvw():
    phys = BASE[:3]; pv = BASE[3:]; A = np.array([[m ** e for m in pv] for e in (0, 2, 4)])
    b = -np.array([sum(m ** e for m in phys) for e in (0, 2, 4)]); w = np.linalg.lstsq(A, b, rcond=None)[0]
    return list(zip(BASE, [1.0, 1.0, 1.0] + list(w)))


def points(k, L):
    W = pvw(); th = 2 * np.pi * (np.arange(8) + 0.5) / 8; Q0 = -1j * k; V = {}
    for j in (0, 1, 4, 5):
        V[j] = sum(w * (full(R[('c', m, L, round(k, 6), j)]) - uni(m, L)) for m, w in W)
    for j in (0, 1, 4, 5):
        jm = (3 - j) % 8; V[jm] = PAR[:, None] * np.conj(V[j]) * PAR[None, :]
    z = np.exp(1j * th); return z, np.array([V[j] for j in range(8)])


def fit(z, V):
    C = np.zeros((8, NT, NT), complex)
    for a in range(NT):
        for b in range(NT): C[:, a, b] = np.polyfit(z, V[:, a, b], 7)
    return C


def Kz(C, z): return sum(C[n] * z ** (7 - n) for n in range(8))
def dKz(C, z): return sum((7 - n) * C[n] * z ** (6 - n) for n in range(7))


def bordered(C, k, blk, u):
    z = (u * k - (-1j * k)) / (RF * k); Kf = Kz(C, z) / k ** 2; idx = BLOCKS[blk]; Kb = Kf[np.ix_(idx, idx)]
    p = np.array([1, 0, 0, u], complex); rows = [[(ES[a] @ p)[mu] for a in idx] for mu in DIRS[blk]]
    if not rows: return np.linalg.det(Kb)
    Cm = np.array(rows); nr = len(rows); Mx = np.zeros((len(idx) + nr, len(idx) + nr), complex)
    Mx[:len(idx), :len(idx)] = Kb; Mx[len(idx):, :len(idx)] = Cm; Mx[:len(idx), len(idx):] = Cm.T
    return np.linalg.det(Mx)


def dl_roots(f, c=-1j, r=0.9 * RF, n=2048):
    th = 2 * np.pi * np.arange(n) / n; u = c + r * np.exp(1j * th); h = 1e-6
    fv = np.array([f(x) for x in u]); dv = np.array([(f(x + h) - f(x - h)) / (2 * h) for x in u])
    g = dv / fv * (u - c) / n                              # (1/2 pi i) oint ... du with du = i (u - c) dth
    N = int(round(g.sum().real))
    if N == 0: return []
    s = [((u - c) ** m * g).sum() for m in range(1, N + 1)]    # power sums of (root - c)
    e = [1.0]
    for m in range(1, N + 1): e.append(sum((-1) ** (i - 1) * e[m - i] * s[i - 1] for i in range(1, m + 1)) / m)
    poly = [(-1) ** m * e[m] for m in range(N + 1)]; rts = np.roots(poly) + c; out = []
    for x in rts:                                          # secant refinement
        x0, x1 = x, x + 1e-6
        for _ in range(50):
            f0, f1 = f(x0), f(x1)
            if f1 == f0: break
            x2 = x1 - f1 * (x1 - x0) / (f1 - f0); x0, x1 = x1, x2
            if abs(x1 - x0) < 1e-14: break
        out.append(x1)
    return out


def main():
    nw = S0.TGT(SC.make_form(SC.coeffs(1.0, 20)), 0.0, 'S', 'S1'); res = {}
    for k, L in ((MU, 20), (MU, 16), (0.5 * MU, 16)):
        try: z, V = points(k, L)
        except KeyError: continue
        C = fit(z, V); r = dict()
        for blk in BLOCKS:
            rts = dl_roots(lambda u: bordered(C, k, blk, u), )
            r[blk] = [[float((1j * u).real), float((1j * u).imag)] for u in rts]
        G = []
        for blk in ('P', 'C'):
            if len(r[blk]) == 1:
                u0 = 1j * complex(*r[blk][0]) * -1                     # v = i u -> u = -i v
                zz = (u0 * k + 1j * k) / (RF * k); a = BLOCKS[blk][0]
                dK = dKz(C, zz)[a, a] / (RF * k) * k / k ** 2              # dK/du of K(uk)/k^2
                G.append(abs(2 / dK) / abs(nw) / 2)
        r['G_rad_mean'] = float(np.mean(G)) if G else None
        res[f'k{round(k, 6)}_L{L}'] = r
    json.dump(res, open(OUT / 'EX-GC135_recompute.json', 'w'), indent=1); return res


if __name__ == '__main__':
    print(json.dumps(main(), indent=1))
