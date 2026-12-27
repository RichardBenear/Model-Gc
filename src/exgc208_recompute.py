"""EX-GC208, separate path.  (1) both cuts and the tick cut in 30-digit arithmetic, from the definitions; (2) powers when two points merge from EX-GC207's separate link construction (Voronoi polygons, no tree), and,
post hoc, smaller distances with the main code; (3) added-point changes from the separate construction."""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import json, math
from multiprocessing import Pool
import mpmath as mp, numpy as np
import exgc206 as F, exgc207 as G, exgc207_recompute as C, exgc208 as H


def cuts():
    mp.mp.dps = 30; fl = lambda x, t: mp.nsum(lambda m: mp.exp(-m * m / (2 * x)) * mp.cos(m * t), [-mp.inf, mp.inf]); an = lambda x, t: mp.exp(-x * (1 - mp.cos(t))); o = []
    for a, b in ((mp.mpf(3) / 10, mp.mpf(7) / 10), (mp.mpf(2), mp.mpf(5))):
        for name, f in (('flux', fl), ('angle', an)): t = mp.mpf(1); s = mp.quad(lambda u: f(a, u) * f(b, t - u), mp.linspace(-mp.pi, mp.pi, 9)) / (2 * mp.pi); o.append([name, float(a), float(b), 'triangle cut', float(mp.log(s / f(a * b / (a + b), t))), 'dual cut', float(mp.log(f(a, t) * f(b, t) / f(a + b, t)))])
    return o


def merged(a):
    n, sd, d, main = a; X = F.points(n, 10 ** 7 + sd); u = np.random.default_rng([208, sd]).normal(size=5); u -= (u @ X[0]) * X[0]; u /= np.linalg.norm(u); Y = np.vstack([X, math.cos(d) * X[0] + math.sin(d) * u])
    if main: N = G.network(Y, G.radius(n + 1)); la = G.half(G.Kmat(N, N['w2'])); return [la, la + .5 * float(np.log(np.abs(N['w2'])).sum())]
    keep = F.points; F.points = lambda *_: Y; q = C.link(n + 1, 0); F.points = keep; return [q[4], q[4] + q[3]]


def main():
    o = dict(cuts=cuts()); [print(x) for x in o['cuts']]; ds = (1e-3, 3e-4); dd = (1e-4, 3e-5, 1e-5, 3e-6); P0 = json.loads((H.OUT / 'pinch.json').read_text())
    with Pool(4) as P: A = P.map(merged, [(n, s, d, False) for n, s in ((12, 1), (24, 2)) for d in ds]); B = P.map(merged, [(48, s, d, True) for s in (3, 4) for d in dd])
    o['merge_separate'] = [[(np.subtract(A[2 * i + 1], A[2 * i]) / math.log(ds[1] / ds[0])).tolist(), [P0[i]['power'][k][-1] for k in ('angle', 'flux')]] for i in range(2)]; print(o['merge_separate']); o['merge_closer_post_hoc'] = {f'k{k}': [(np.subtract(B[4 * i + j + 1], B[4 * i + j]) / math.log(dd[j + 1] / dd[j])).tolist() for j in range(3)] for i, k in enumerate((13, 17))}; print(o['merge_closer_post_hoc'])
    Z = np.load(H.OUT / 'idle.npz')['n96']; keep = F.points; X = keep(96, 2 * 10 ** 7); f = lambda Y: (setattr(F, 'points', lambda *_: Y), C.link(len(Y), 0))[1]; a = f(X); o['added_point'] = []
    for p in range(3): b = f(np.delete(X, p, 0)); o['added_point'].append([float(x) for x in np.subtract([a[0] - b[0], a[4] - b[4], a[3] - b[3]], Z[0, p, :3])])
    F.points = keep; print('difference from main', o['added_point']); (H.OUT / 'recompute.json').write_text(json.dumps(o, indent=1) + '\n')


if __name__ == '__main__': main()
