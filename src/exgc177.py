"""EX-GC177: uniform Delaunay springs on the random 4D substrate (plan: spec/EX-GC177_plan.md). Our construction.
  python src/exgc177.py gate | run   -> results/EX-GC177/{G0.json, results.json}
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, json, platform, sys, time
from pathlib import Path
import numpy as np, scipy, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import Delaunay
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC177'
d = 4; EPS = 0.01; PAD = 2.5


def seed(L, s): return int(np.random.SeedSequence([20261224, 177, L, s]).generate_state(1)[0])


def points(L, s):
    rng = np.random.default_rng(seed(L, s)); return rng.random((rng.poisson(L ** d), d)) * L


def edges(X, L):
    N = len(X); sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)))
    Xt = (X[None] + L * sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N), len(sh)); off = np.repeat(sh, N, axis=0)
    keep = np.all((Xt > -PAD) & (Xt < L + PAD), axis=1); Xt, idx, off = Xt[keep], idx[keep], off[keep]
    home = np.all(off == 0, axis=1)
    S = Delaunay(Xt).simplices; E = set()
    for a, b in itertools.combinations(range(d + 1), 2):
        u, v = S[:, a], S[:, b]
        for p, q in ((u, v), (v, u)):
            m = home[p]
            for i, j, o in zip(idx[p[m]], idx[q[m]], off[q[m]]):
                key = (i, j, tuple(o)) if (i, j, tuple(o)) <= (j, i, tuple(-o)) else (j, i, tuple(-o))
                E.add((int(key[0]), int(key[1]), tuple(int(x) for x in key[2])))
    E = sorted(E); I = np.array([e[0] for e in E]); J = np.array([e[1] for e in E]); O = np.array([e[2] for e in E])
    return I, J, O


def sqrtM(eps):
    a = np.sqrt(1 + eps * eps); M = np.eye(d); M[0, 0] = M[1, 1] = a; M[0, 1] = M[1, 0] = eps
    w, V = np.linalg.eigh(M); return (V * np.sqrt(w)) @ V.T


def hessian(X, L, I, J, O, eps, rule):
    A = sqrtM(eps); dx = X[J] + L * O - X[I]; l = dx @ A.T; ll = np.linalg.norm(l, axis=1); lh = l / ll[:, None]
    l0 = np.linalg.norm(dx, axis=1) if rule == 'fixed' else ll
    H = np.einsum('ea,eb->eab', lh, lh) + (1 - l0 / ll)[:, None, None] * (np.eye(d)[None] - np.einsum('ea,eb->eab', lh, lh))
    N = len(X); rows, cols, vals = [], [], []
    ar = np.arange(d)
    for (p, q, sgn) in ((I, I, 1.0), (J, J, 1.0), (I, J, -1.0), (J, I, -1.0)):
        r = (d * p)[:, None, None] + ar[None, :, None]; c = (d * q)[:, None, None] + ar[None, None, :]
        rows.append(np.broadcast_to(r, H.shape).ravel()); cols.append(np.broadcast_to(c, H.shape).ravel()); vals.append((sgn * H).ravel())
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(d * N, d * N))


def logdet_pinned(H):
    K = H[d:, d:].tocsc(); lu = sl.splu(K, permc_spec='COLAMD'); dg = lu.U.diagonal()
    if np.any(dg.real <= 0) and False: pass
    return float(np.sum(np.log(np.abs(dg))))


def coef(X, L, E, rule):
    F = {e: 0.5 * logdet_pinned(hessian(X, L, *E, e, rule)) / len(X) for e in (0.0, EPS, -EPS)}
    return (F[EPS] + F[-EPS] - 2 * F[0.0]) / EPS ** 2


def gate():
    L, s = 4, 0; X = points(L, s); E = edges(X, L); out = {}
    for rule in ('fixed', 'relaxed'):
        def Fd(e):
            ev = np.sort(np.linalg.eigvalsh(hessian(X, L, *E, e, rule).toarray())); return 0.5 * np.log(ev[d:]).sum() / len(X), ev[:d + 1]
        F = {e: Fd(e) for e in (0.0, EPS, -EPS)}
        cd = (F[EPS][0] + F[-EPS][0] - 2 * F[0.0][0]) / EPS ** 2; cp = coef(X, L, E, rule)
        out[rule] = dict(dense=cd, pinned=cp, rel=abs(cd - cp) / abs(cd), low_modes=[float(v) for v in F[0.0][1]])
    out['pass_'] = bool(max(out[r]['rel'] for r in ('fixed', 'relaxed')) < 1e-8)
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'G0.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)


def run():
    t0 = time.process_time(); rows = []
    for L in (4, 5, 6):
        for s in range(8):
            X = points(L, s); E = edges(X, L)
            r = dict(L=L, s=s, N=len(X), edges=len(E[0]), fixed=coef(X, L, E, 'fixed'), relaxed=coef(X, L, E, 'relaxed'))
            rows.append(r); print(r, flush=True)
            if (time.process_time() - t0) / 3600 > 0.5: raise SystemExit('own stop')
    summ = {}
    for L in (4, 5, 6):
        for rule in ('fixed', 'relaxed'):
            v = np.array([r[rule] for r in rows if r['L'] == L]); summ[f'{rule}_L{L}'] = dict(mean=float(v.mean()), se=float(v.std(ddof=1) / np.sqrt(len(v))))
    f1 = all(abs(summ[f'relaxed_L{L}']['mean']) < 3 * summ[f'relaxed_L{L}']['se'] or
             abs(summ[f'relaxed_L{L}']['mean']) < 0.1 * abs(summ[f'fixed_L{L}']['mean']) for L in (4, 5, 6))
    f2 = all(summ[f'fixed_L{L}']['mean'] > 5 * summ[f'fixed_L{L}']['se'] for L in (4, 5, 6))
    f3 = abs(summ['fixed_L6']['mean'] / summ['fixed_L4']['mean'] - 1) < 0.2
    res = dict(rows=rows, summary=summ, F1=bool(f1), F2=bool(f2), F3=bool(f3), cpu_core_h=(time.process_time() - t0) / 3600,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, os=platform.platform()))
    (OUT / 'results.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(summ, indent=1)); print({k: res[k] for k in ('F1', 'F2', 'F3', 'cpu_core_h')})


if __name__ == '__main__':
    {'gate': gate, 'run': run}[sys.argv[1]]()
