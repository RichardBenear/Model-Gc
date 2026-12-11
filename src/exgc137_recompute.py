"""EX-GC137 separate recompute path: dense log-dets, Voronoi volumes via scipy.spatial.Voronoi, continuum targets by
heat-kernel quadrature, grid via the sparse engine.  -> results/EX-GC137/EX-GC137_recompute.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, sys, itertools
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi, ConvexHull
from scipy.integrate import quad
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc137 as G, exgc137_run as Rn
OUT = ROOT / 'results/EX-GC137'; REC = OUT / 'records'; PV = Rn.PV


def vor_volumes(u, B):
    N = len(u); sh = np.array(list(itertools.product((-1, 0, 1), repeat=4)), float)
    Ut = (u[None] + sh[:, None]).reshape(-1, 4); m = 3.5 / np.linalg.svd(B, compute_uv=False).min()
    keep = np.all((Ut > -m) & (Ut < 1 + m), axis=1); idx = np.tile(np.arange(N), len(sh))[keep]; Ut = Ut[keep]
    cen = np.all((Ut >= 0) & (Ut < 1), axis=1); V = Voronoi(Ut @ B.T); out = np.zeros(N)
    for k in np.where(cen)[0]:
        reg = V.regions[V.point_region[k]]; out[idx[k]] = ConvexHull(V.vertices[reg]).volume
    return out


def contF_quad(B, m, R=12):
    """F = -(2V/16pi^2) sum_w chi int_0^inf t^-3 exp(-a/t - m^2 t) dt, integrated numerically per shell of equal a."""
    B = np.asarray(B, float); V = abs(np.linalg.det(B)); r = np.arange(-R, R + 1)
    W = np.array(np.meshgrid(*([r] * 4), indexing='ij')).reshape(4, -1).T; W = W[np.any(W != 0, axis=1)]
    a = np.round(np.sum((W @ B.T) ** 2, axis=1) / 4, 10); chi = (-1.0) ** (W.sum(1) % 2)
    ua, inv = np.unique(a, return_inverse=True); wsum = np.bincount(inv.ravel(), chi); tot = 0.0
    for av, ws in zip(ua, wsum):
        if ws == 0 or av > 400: continue
        f = lambda s: np.exp(-av * s - m * m / s) * s          # t = 1/s: t^-3 dt = s ds
        tot += ws * quad(f, 0, np.inf, limit=200, epsabs=0, epsrel=1e-12)[0]
    return -2 * V / (16 * np.pi ** 2) * tot


def main():
    res = dict(logdet=[], voronoi=[], target=[], grid=[])
    for L, s in ((4, 0), (4, 1), (5, 0), (5, 1), (6, 0), (6, 1)):
        p = REC / f'tor_{L}_{s:04d}.json'
        if not p.exists(): continue
        r = json.loads(p.read_text()); u = Rn.points(L, s)
        for e in ('0.0', '0.3'):
            C = G.Complex4(u, G.strainB(L, float(e)))
            for m, _ in PV:
                if L == 6 and m != 0.0: continue
                d = G.logdet_dense(C.operator(m)); res['logdet'].append(dict(L=L, s=s, e=e, m=m, diff=abs(d - r['F'][e][str(m)])))
            if s == 0 and L in (4, 5) and e == '0.3':
                Vv = vor_volumes(u, G.strainB(L, 0.3)); res['voronoi'].append(dict(L=L, rel=float(np.abs(Vv / C.V - 1).max())))
    for L in (4, 5, 6):
        for m, _ in PV:
            if m == 0.0: continue                                  # massless: closed form only (checked by the image-sum gate)
            for e in (0.0, 0.3):
                res['target'].append(dict(L=L, m=m, e=e, diff=abs(contF_quad(G.strainB(L, e), m) - G.cont_F(G.strainB(L, e), m))))
    for L in (4, 5):
        for e in (0.0, 0.3):
            C = G.Complex4(G.grid_u(L), G.strainB(L, e), grid=L)
            for m, _ in PV: res['grid'].append(dict(L=L, e=e, m=m, diff=abs(G.logdet_dense(C.operator(m)) - G.grid_fourier(L, e, m))))
    res['max'] = {k: max(x.get('diff', x.get('rel')) for x in res[k]) for k in ('logdet', 'voronoi', 'target', 'grid') if res[k]}
    (OUT / 'EX-GC137_recompute.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res['max']))


if __name__ == '__main__':
    main()
