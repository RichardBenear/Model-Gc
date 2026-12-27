"""EX-GC206 amendment 1: true curved cells with exact proper volumes and areas (exgc206_exact.cpp) on networks already run; paired differences from the flat-built cells.
python src/exgc206_exact.py run | test"""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import ctypes, json, math, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.spatial import ConvexHull
import exgc205 as G, exgc206 as F
from exgc205_score import IR
SO = G.Path('/tmp/exgc205/exact.so'); COUNT = {96: 300, 192: 200, 384: 120, 768: 50, 1536: 14}
if __name__ == '__main__': SO.parent.mkdir(exist_ok=True); subprocess.run(['g++', '-O3', '-march=native', '-ffast-math', '-shared', '-fPIC', str(G.SRC / 'exgc206_exact.cpp'), '-o', str(SO)], check=True)
LIB = ctypes.CDLL(str(SO)); v_ = ctypes.c_void_p


def cells(X, R):
    n = len(X); s = np.zeros((n, n)); V = np.zeros(n); L = np.ones((n, n))
    for i in range(n):
        J, D, r, _ = G.near(X, i, -R); L[i, J] = np.where(r > 1e-9, r, 1.); g = 2 * R * np.tan(np.minimum(r / (2 * R), 1.5)); Y = D * (g / np.maximum(r, 1e-300))[:, None]; rc = 2.6
        while True:
            k = np.flatnonzero((r > 1e-9) & (g < rc)); need = np.inf
            if len(k) > 5:
                y = np.ascontiguousarray(Y[k]); H = ConvexHull(y / (y * y).sum(1)[:, None])
                if (H.equations[:, 4] < -1e-9).all(): need = (np.linalg.norm(H.equations[:, :4], axis=1) / -H.equations[:, 4]).max()
            if need <= rc: break
            rc = min(need + 1e-9, 1.4 * rc)
        S = np.ascontiguousarray(H.simplices.astype(np.int32)); a = np.zeros(len(k)); v = ctypes.c_double(); LIB.exact(y.ctypes.data_as(v_), len(S), S.ctypes.data_as(v_), ctypes.c_double(R), a.ctypes.data_as(v_), ctypes.byref(v)); s[i, k] = a; V[i] = v.value
    return L, s, V


def one(a):
    n, seed = a; t = time.process_time(); X = F.points(n, seed); R = (3 * n / (8 * math.pi ** 2)) ** .25; L, s, V = cells(X, R); asym = float(abs(s - s.T).max()); s = (s + s.T) / 2; i, j = np.nonzero(s > 0); S = F.spin(X, i, j); w = s / L; K = np.diag(w.sum(1) + .36 * V) - w
    return n, seed, [*(F.lndet(s, V, i, j, S, r) for r in F.RS), -float(np.log(np.diag(np.linalg.cholesky(K))).sum()), float(np.log(V).sum())], float(V.sum() / n - 1), asym, time.process_time() - t


def run():
    Z = np.load(F.OUT / 'sphere.npz'); todo = [(n, int(k)) for n, c in COUNT.items() for k in Z[f'n{n}'][:c, 0]]; todo.sort(reverse=True)
    with Pool(4) as P: Rr = list(P.imap_unordered(one, todo, chunksize=1))
    o = dict(core_h=sum(r[5] for r in Rr) / 3600, networks=COUNT, volume_error=max(abs(r[3]) for r in Rr), asymmetry=max(r[4] for r in Rr), shift={}); ns = np.array(list(COUNT), float); D = []
    for n in COUNT: rec = {int(z[0]): z for z in Z[f'n{n}']}; D.append(np.array([[r[2][0] - 4 * r[2][3] - (rec[r[1]][1] - 4 * rec[r[1]][6]), r[2][1] - 4 * r[2][3] - (rec[r[1]][2] - 4 * rec[r[1]][6]), r[2][2] + .5 * r[2][3] - (rec[r[1]][4] + .5 * rec[r[1]][6]), r[2][3] - rec[r[1]][6]] for r in Rr if r[0] == n]))
    np.savez_compressed(F.OUT / 'exact_shift.npz', **{f'n{int(n)}': d for n, d in zip(ns, D)})
    for q, name in enumerate(('r1', 'r0.5', 'scalar', 'ln V')):
        y = np.array([d[:, q].mean() for d in D]); e = np.array([d[:, q].std(ddof=1) / len(d) ** .5 for d in D]); r = {}
        for lab, k, p in (('main', slice(None), 3), ('from 192', slice(1, None), 3), ('four terms', slice(None), 4)): A = np.stack([ns[k] ** ((1 - i) / 2) for i in range(p)], 1) / e[k][:, None]; C = np.linalg.inv(A.T @ A); x = C @ A.T @ (y[k] / e[k]); r[lab] = [float(x[0] / IR), float(C[0, 0] ** .5 / IR), float(((y[k] / e[k] - A @ x) ** 2).sum())]
        o['shift'][name] = r; print(name, {k: [round(z, 5) for z in v] for k, v in r.items()})
    B = json.loads((F.OUT / 'score.json').read_text())['kappa']; o['true'] = {}
    for q in o['shift']: m = o['shift'][q]; b = B[f'built {q}']; sy = max(abs(m['main'][0] - m[k][0]) for k in ('from 192', 'four terms')); o['true'][q] = [b['kappa'] + m['main'][0], math.sqrt(b['err'] ** 2 + b['syst'] ** 2 + m['main'][1] ** 2 + sy ** 2)]
    print({k: o[k] for k in ('true', 'core_h', 'volume_error', 'asymmetry')}); (F.OUT / 'exact.json').write_text(json.dumps(o, indent=1) + '\n')


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    else:
        for n in (96, 384, 768): X = F.points(n, 10 ** 7); R = (3 * n / (8 * math.pi ** 2)) ** .25; t = time.process_time(); L, s, V = cells(X, R); print(n, 'volumes add up to n within', V.sum() / n - 1, 'two ends agree', abs(s - s.T).max(), 'time', round(time.process_time() - t, 2))
