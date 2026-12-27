"""EX-GC208 desk: does "cutting something in two changes nothing" pick the photon's link law on the 4D random network?  Laws of EX-GC204/207, x = w2/e^2 = dual area / (area e^2):
angle law f_x(t) = exp(-x (1 - cos t));  flux law f_x(t) = sum_m exp(-m^2/(2x) + i m t).
cuts    one shared link, exactly: triangle cut in two (1/x adds, the shared angle is summed) and dual polygon cut in two (x adds, factors multiply)
pinch   two points of a 5-, 6-, 7-... point network on the 4-sphere brought together (distance delta): powers of delta in each field's weight
idle    remove points one at a time: the constant per link that makes an added point idle on average, for each law, and the kappa that follows
python src/exgc208.py cuts | pinch | idle"""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import json, math, sys, time
from multiprocessing import Pool
import numpy as np
import exgc206 as F, exgc206_exact as E, exgc207 as G
OUT = F.OUT.parent / 'EX-GC208'; T = 2 * np.pi * np.arange(4096) / 4096; M = np.arange(-60, 61)
angle = lambda x: np.exp(-x * (1 - np.cos(T))); flux = lambda x: (np.exp(-M[:, None] ** 2 / (2 * x)) * np.cos(M[:, None] * T)).sum(0)
glue = lambda f, g: np.fft.ifft(np.fft.fft(f) * np.fft.fft(g)).real / len(T)               # average over the shared angle


def cuts():
    o = []
    for a, b in ((.05, .05), (.3, .7), (2., 5.), (30., 30.)):
        s = a * b / (a + b); r = dict(x=[a, b])
        for n, f in (('angle', angle), ('flux', flux)): p, q = glue(f(a), f(b)), f(s); u, v = f(a) * f(b), f(a + b); k = q > 1e-8 * q.max(); l = v > 1e-8 * v.max(); r[n] = dict(triangle_cut=[float(np.log(p[k] / q[k]).min()), float(np.log(p[k] / q[k]).max())], dual_cut=[float(np.log(u[l] / v[l]).min()), float(np.log(u[l] / v[l]).max())])
        o.append(r); print(r)
    return o


def weights(X, R):
    N = G.network(X, R); la = G.half(G.Kmat(N, N['w2'])); S = float(np.log(N['V']).sum()); L, s, V = E.cells(X, R); s = (s + s.T) / 2; w = s / L; i, j = np.nonzero(s > 0); n = len(X); K = np.diag(w.sum(1) + .36 * V) - w
    return dict(angle=la, flux=la + .5 * float(np.log(np.abs(N['w2'])).sum()), scalar=G.half(K) + .5 * S, fermion=F.lndet(s, V, i, j, F.spin(X, i, j), 1.) - 4 * S), N


def pinch():
    o = []
    for n, sd in ((12, 1), (24, 2), (48, 3), (48, 4)):
        X = F.points(n, 10 ** 7 + sd); u = np.random.default_rng([208, sd]).normal(size=5); u -= (u @ X[0]) * X[0]; u /= np.linalg.norm(u); R = G.radius(n + 1); ds = np.array([1e-2, 3e-3, 1e-3, 3e-4]); W = []
        for t in ds: W.append(weights(np.vstack([X, math.cos(t) * X[0] + math.sin(t) * u]), R))
        k = [sum(set(e) >= {0, n} for e in N['U'].tolist()) for _, N in W]; o.append(dict(points=n + 1, triangles_on_short_link=k, power={f: [float((b[0][f] - a[0][f]) / math.log(y / x)) for a, b, x, y in zip(W, W[1:], ds, ds[1:])] for f in W[0][0]})); print(o[-1], flush=True)
    return o


def job(a):
    """full network minus one point: change of [N1, -(1/2) ln det K_red, half sum ln w2, scalar] caused by adding that point, and its cell volume"""
    n, seed, drops = a; t = time.process_time(); R = G.radius(n); X = F.points(n, 2 * 10 ** 7 + seed); f = lambda N: np.array([len(N['lk']), G.half(G.Kmat(N, N['w2'])), .5 * float(np.log(np.abs(N['w2'])).sum())]); N = G.network(X, R); A = f(N); return n, seed, [[*(A - f(G.network(np.delete(X, p, 0), R))), N['V'][p]] for p in range(drops)], time.process_time() - t


def idle():
    with Pool(4) as P: Rr = P.map(job, [(n, s, 8) for n, c in ((192, 72), (96, 100)) for s in range(c)], chunksize=1)
    np.savez_compressed(OUT / 'idle.npz', **{f'n{n}': np.array([r[2] for r in Rr if r[0] == n]) for n in (96, 192)}); S = json.loads((G.OUT / 'amend.json').read_text()); L = json.loads((G.OUT / 'score.json').read_text())['link']['-(1/2) ln det K']; h = S['geometry']['half sum ln w2']; o = dict(core_h=sum(r[3] for r in Rr) / 3600, law={}); c1 = -1.1555
    for n in (96, 192):
        D = np.array([r[2] for r in Rr if r[0] == n])
        for law, y, k0, e0 in (('angle', D[..., 1], L['kappa'], math.hypot(L['stat'], L['syst'])), ('flux', D[..., 1] + D[..., 2], L['kappa'] + h['kappa'], math.sqrt(L['stat'] ** 2 + L['syst'] ** 2 + h['stat'] ** 2 + h['syst'] ** 2))):
            g = lambda q: np.polyfit(D[q][..., 0].ravel(), y[q].ravel(), 1)[0]; al = np.ones(len(D), bool); b = g(al); J = []
            for i in range(len(D)): al[i] = False; J.append(g(al)); al[i] = True
            e = math.sqrt((len(J) - 1) * np.var(J)); o['law'][f'{law} n{n}'] = dict(change_per_added_link=float(b), err=float(e), spread=[float(y.std()), float((y - b * D[..., 0]).std())], kappa_no_constant=k0, kappa_idle=float(k0 - c1 * b), kappa_err=math.hypot(e0, c1 * e))
    print(json.dumps(o, indent=1)); return o


if __name__ == '__main__': OUT.mkdir(parents=True, exist_ok=True); r = globals()[sys.argv[1]](); (OUT / f'{sys.argv[1]}.json').write_text(json.dumps(r, indent=1) + '\n')
