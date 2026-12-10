"""EX-GC133 Stage E helper: exact Bloch momentum sums for the regular (Kuhn) d-dim complex (generic engine
exgc133e).  W(L) = -2 sum_k [ln|det H(k)| - sum_deg ln det M_deg(k)].  CVM, our construction."""
import os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133e as G
LT = 5


def perm_parity(a):
    a = list(a); s = 1
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] > a[j]: s = -s
    return s


def template(d):
    L = LT; U = G.grid_u(L, d); cx = G.complex_for("R", U, L, L * np.eye(d)); I = np.rint(cx.Pu * L - 0.5).astype(int)
    info = {}
    for k in range(d + 1):
        for p, s in enumerate(cx.sub[k]):
            gids = cx.loc[k][:, p]
            for t in range(len(cx.T)):
                g = int(gids[t])
                if (k, g) in info: continue
                can = I[t, list(s)]                                   # canonical (id-sorted) order
                lex = sorted(range(k + 1), key=lambda i: tuple(can[i]))
                anc = can.min(0); typ = tuple(map(tuple, can[lex] - anc))
                info[(k, g)] = (typ, anc % L, perm_parity(lex))
    types = {k: sorted({v[0] for (kk, g), v in info.items() if kk == k}) for k in range(d + 1)}
    return cx, info, types


def parts(cx, info, types, A):
    d = cx.d; L = LT; Ms, _ = G.whitney(cx, L * A); out = {}
    def add(name, Mat, rk, ck):
        C = Mat.tocoo(); ent = {}; ti_ = {t: i for i, t in enumerate(types[rk])}; tj_ = {t: i for i, t in enumerate(types[ck])}
        for i, j, v in zip(C.row, C.col, C.data):
            ti, ci, si = info[(rk, int(i))]
            if np.any(ci != 0): continue
            tj, cj, sj = info[(ck, int(j))]
            dsp = tuple(((cj - ci + 2) % L) - 2); key = (ti_[ti], tj_[tj], dsp); ent[key] = ent.get(key, 0.0) + si * sj * v
        out[name] = (len(types[rk]), len(types[ck]), ent)
    for k in range(d + 1): add(f"M{k}", Ms[k], k, k)
    for k in range(d): add(f"d{k}", cx.dk[k], k + 1, k)
    return out


def _blk(P, name, ks):
    nr, nc, ent = P[name]; B = np.zeros((len(ks), nr, nc), complex)
    for (i, j, dd), v in ent.items(): B[:, i, j] += v * np.exp(1j * ks @ np.array(dd, float))
    return B


def W_bloch(P, L, d, masses, chunk=4000):
    n = np.arange(L); KS = 2 * np.pi * np.array(np.meshgrid(*([n] * d), indexing="ij")).reshape(d, -1).T / L
    tot = {m: 0.0 for m in masses}
    for c0 in range(0, len(KS), chunk):
        ks = KS[c0:c0 + chunk]; M = [_blk(P, f"M{k}", ks) for k in range(d + 1)]; D = [_blk(P, f"d{k}", ks) for k in range(d)]
        ldM = sum(np.linalg.slogdet(Mk)[1].sum() for Mk in M); s = [Mk.shape[1] for Mk in M]; o = np.cumsum([0] + s); N = o[-1]
        for m in masses:
            H = np.zeros((len(ks), N, N), complex)
            for k in range(d + 1): H[:, o[k]:o[k + 1], o[k]:o[k + 1]] = ((-1) ** k) * m * M[k]
            for k in range(d):
                Bx = M[k + 1] @ D[k]; H[:, o[k + 1]:o[k + 2], o[k]:o[k + 1]] = Bx; H[:, o[k]:o[k + 1], o[k + 1]:o[k + 2]] = np.conj(np.swapaxes(Bx, 1, 2))
            tot[m] += float(-2 * (np.linalg.slogdet(H)[1].sum() - ldM))
    return tot
