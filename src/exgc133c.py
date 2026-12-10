"""EX-GC133 Stage C: exact Bloch momentum sums for the Stage B regular (Freudenthal) DK complex under uniform strain.
Plan spec/EX-GC133C_plan.md.  CVM, our construction.   python src/exgc133c.py"""
import os, sys, json, platform, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np, scipy
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133b as E, exgc133b_run as D
LT = 5   # template size


def template():
    """Element types, anchors and TI orientation signs from the L=5 regular complex."""
    L = LT; cx = E.complex_for("R", E.grid_u(L), L, L * np.eye(3)); I = np.rint(cx.Pu * L - 0.5).astype(int)
    info = {}
    def reg(kind, gid, ids, coords):
        if (kind, gid) in info: return
        o = np.argsort(ids, kind="stable"); can = coords[o]               # canonical (id-sorted) order
        lex = sorted(range(len(can)), key=lambda i: tuple(can[i])); sign = E.perm_parity(lex)
        anc = can.min(0); typ = tuple(map(tuple, (can[lex] - anc)))
        info[(kind, gid)] = (typ, anc % L, sign)
    for t in range(cx.Tn):
        ids = cx.T[t]
        for p, (a, b) in enumerate(E.LE): reg(1, cx.te[t, p], ids[[a, b]], I[t, [a, b]])
        for p, fv in enumerate(E.LF): reg(2, cx.tf[t, p], ids[list(fv)], I[t, list(fv)])
        info[(3, t)] = (tuple(map(tuple, np.sort(I[t], 0) - I[t].min(0))) + (tuple(sorted(map(tuple, I[t] - I[t].min(0)))),), I[t].min(0) % L, 1)
    for v in range(cx.N): info[(0, v)] = (((0, 0, 0),), np.array([v // (L * L), (v // L) % L, v % L]), 1)
    types = {k: sorted({info[(k, g)][0] for (kk, g) in info if kk == k}) for k in range(4)}
    return cx, info, types


def bloch_parts(cx, info, types, A):
    """Real-space type-blocks: list of (row kind, col kind, ti, tj, displacement, value) for M_k and d_k."""
    L = LT; Ms, ds, _ = E.operators(cx, L * A); out = {}
    def add(name, Mat, rk, ck):
        C = Mat.tocoo(); ent = {}
        tix = {t: i for i, t in enumerate(types[rk])}; tjx = {t: i for i, t in enumerate(types[ck])}
        for i, j, v in zip(C.row, C.col, C.data):
            ti, ci, si = info[(rk, i)]; tj, cj, sj = info[(ck, j)]
            if np.any(ci != 0): continue
            dsp = tuple(((cj - ci + 2) % L) - 2)
            key = (tix[ti], tjx[tj], dsp); ent[key] = ent.get(key, 0.0) + si * sj * v
        out[name] = (len(types[rk]), len(types[ck]), ent)
    for k in range(4): add(f"M{k}", Ms[k], k, k)
    for k in range(3): add(f"d{k}", ds[k], k + 1, k)
    return out


def blocks(parts, name, ks):
    nr, nc, ent = parts[name]; Bk = np.zeros((len(ks), nr, nc), complex)
    for (i, j, d), v in ent.items(): Bk[:, i, j] += v * np.exp(1j * ks @ np.array(d, float))
    return Bk


def W_bloch(parts, L, masses, chunk=40000):
    n = np.arange(L); KS = 2 * np.pi * np.array(np.meshgrid(n, n, n, indexing="ij")).reshape(3, -1).T / L
    tot = {m: 0.0 for m in masses}
    for i in range(0, len(KS), chunk):
        w = _W_chunk(parts, KS[i:i + chunk], masses)
        for m in masses: tot[m] += w[m]
    return tot


def _W_chunk(parts, ks, masses):
    M = [blocks(parts, f"M{k}", ks) for k in range(4)]; d = [blocks(parts, f"d{k}", ks) for k in range(3)]
    ldM = sum(np.linalg.slogdet(Mk)[1].sum() for Mk in M)
    B01, B12, B23 = M[1] @ d[0], M[2] @ d[1], M[3] @ d[2]; H = lambda X: np.conj(np.swapaxes(X, 1, 2))
    s = [1, 7, 12, 6]; o = np.cumsum([0] + s); out = {}
    for m in masses:
        Hk = np.zeros((len(ks), 26, 26), complex)
        for k, sg in zip(range(4), (1, -1, 1, -1)): Hk[:, o[k]:o[k + 1], o[k]:o[k + 1]] = sg * m * M[k]
        for k, Bx in zip(range(3), (B01, B12, B23)):
            Hk[:, o[k + 1]:o[k + 2], o[k]:o[k + 1]] = Bx; Hk[:, o[k]:o[k + 1], o[k + 1]:o[k + 2]] = H(Bx)
        out[m] = float(-2 * (np.linalg.slogdet(Hk)[1].sum() - ldM))
    return out


def job(a):
    L, ch = a; t = time.process_time(); cx, info, types = template(); res = {}
    for e in (-0.05, 0.0, 0.05):
        P = bloch_parts(cx, info, types, E.strain(e, ch)); W = W_bloch(P, L, D.MS); res[f"{e:+.2f}"] = [W[m] for m in D.MS]
    return dict(L=L, ch=ch, W=res, cpu_s=time.process_time() - t)


def main():
    OUT = os.path.join(D.OUT, "..", "stageC"); os.makedirs(OUT, exist_ok=True)
    # C1 gate vs sparse engine
    cx, info, types = template(); g = 0.0
    for L in (6, 8):
        for ch in ("diag", "off"):
            A = E.strain(0.05, ch); Wb = W_bloch(bloch_parts(cx, info, types, A), L, D.MS)
            c2 = E.complex_for("R", E.grid_u(L), L, L * A); Ms, ds, _ = E.operators(c2, L * A); Ws = E.W_fast(Ms, ds, D.MS)
            g = max(g, max(abs(Wb[m] / Ws[m] - 1) for m in D.MS))
    print("C1", g, flush=True)
    Ls = (6, 8, 10, 12, 16, 20, 24, 28, 32, 40, 48, 64, 96)
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        recs = list(ex.map(job, [(L, ch) for L in Ls for ch in ("diag", "off")]))
    K = {}
    for r in recs:
        W = {k: np.array(v) for k, v in r["W"].items()}
        K[(r["L"], r["ch"])] = float(D.C @ (W["+0.05"] + W["-0.05"] - 2 * W["+0.00"])) / 0.05 ** 2 / r["L"] ** 3
    S, rep = {"C1": g <= 1e-9}, {"K": {f"{L}|{ch}": K[(L, ch)] for (L, ch) in K}}
    c2 = c3 = c4 = True; rate = {}
    for ch in ("diag", "off"):
        a = K[(96, ch)]; r = lambda L: abs(K[(L, ch)] - a)
        c2 &= r(24) <= 0.1 * r(16) and r(32) <= 0.1 * r(24); c3 &= abs(a) <= 5e-4; c4 &= abs(K[(96, ch)] - K[(64, ch)]) <= 1e-6
        LL = [L for L in Ls if 12 <= L <= 40]; y = [np.log(max(r(L), 1e-300)) for L in LL]; rate[ch] = float(-np.polyfit(LL, y, 1)[0])
        rep[f"a|{ch}"] = a; rep[f"ratios|{ch}"] = [r(24) / r(16), r(32) / r(24)]
    S.update(C2=bool(c2), C3=bool(c3), C4=bool(c4)); rep["kappa"] = rate
    rep["cpu_core_h"] = sum(r["cpu_s"] for r in recs) / 3600
    rep["meta"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    res = dict(scores={k: "pass" if v else "FAIL" for k, v in S.items()}, C1_maxrel=g, report=rep, records=recs)
    json.dump(res, open(os.path.join(OUT, "EX-GC133C_results.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "records"}, indent=1))


if __name__ == "__main__":
    main()
