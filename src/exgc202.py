"""EX-GC202 engine: ONE Wilson-Dirac field (no balancing partners) on the rebuilt 4D Poisson network, shear ripple (tt1) and size ripple (conf1), second
derivative in the ripple amplitude.  Geometry = exgc147 (exact geodesic cells) with the geodesic shooting moved to C++ (exgc202_geo.cpp); estimator = exgc148.
Recorded per channel: d2 ln|det K| for each (mass, Wilson r), and d2 of 4 * sum ln V_i (cell volumes), because the assembled K is V * (D + m):
ln det(D + m) = ln det K - 4 sum ln V.   CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
os.environ.setdefault('GC147_LOGMAP_CHUNK', '200000'); os.environ.setdefault('GC147_TRI_CHUNK', '100000')
import ctypes, subprocess, sys, time
from pathlib import Path
import numpy as np
SRC = Path(__file__).resolve().parent; sys.path.insert(0, str(SRC))
import exgc137b as B, exgc139 as N, exgc147 as F, exgc147_dev2 as D2, exgc147_dev4 as D4
BUILD = Path(os.environ.get('GC202_BUILD', '/tmp/exgc202')); DL = float(os.environ.get('GC202_DL', 3e-4)); d = 4; NS_FAST = int(os.environ.get('GC202_NS', 12))
_slow = N.logmap; _lib = None


def lib():
    global _lib
    if _lib is None:
        BUILD.mkdir(exist_ok=True); so = BUILD / 'geo.so'
        if not so.exists() or so.stat().st_mtime < (SRC / 'exgc202_geo.cpp').stat().st_mtime:
            tmp = BUILD / f'geo_{os.getpid()}.so'; subprocess.run(['g++', '-O3', '-march=native', '-shared', '-fPIC', str(SRC / 'exgc202_geo.cpp'), '-o', str(tmp)], check=True); tmp.rename(so)
        _lib = ctypes.CDLL(str(so))
    return _lib


def fast_logmap(G, xa, xb, ns=24, iters=12, tol=1e-13):
    """same result as exgc139.logmap for near-flat metrics; pairs that do not converge go to the original routine."""
    xa = np.ascontiguousarray(xa, float); xb = np.ascontiguousarray(xb, float); n = len(xa); v = np.zeros((n, 4)); res = np.zeros(n)
    comp = np.array(G.comps, np.int32).reshape(-1, 3).copy(); tab = np.ascontiguousarray(np.array(G.tab, float).reshape(len(comp), -1) if len(comp) else np.zeros((1, G.M + 1)))
    p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    lib().logmap4(ctypes.c_int64(n), p(xa), p(xb), len(comp), p(comp), p(tab), G.M, ctypes.c_double(float(G.L)), NS_FAST, 15, ctypes.c_double(tol), p(v), p(res))
    bad = ~(res < 1e-11); ok = np.ones(n, bool)
    if bad.any(): vb, _, okb = _slow(G, xa[bad], xb[bad], ns); v[bad] = vb; ok[bad] = okb; res[bad] = 0.0
    return v, float(res.max()) if n else 0.0, ok


N.logmap = fast_logmap


class Solver:
    """BiCGStab for all probe columns at once (one sparse product per step for the whole block; same recurrences as scipy, column by column)."""
    def __init__(self, K, tol=1e-7): self.K = K.tocsr(); self.KH = K.conj().T.tocsr(); self.tol = tol; self.it = 0

    def solve(self, b, H=False):
        A = self.KH if H else self.K; dot = lambda a, c: np.einsum('ij,ij->j', a.conj(), c); X = np.zeros_like(b); act = np.arange(b.shape[1]); r = b.copy(); r0 = r.copy(); p = r.copy(); rho = dot(r0, r); lim = self.tol * np.sqrt(dot(b, b).real); x = X.copy()
        for it in range(3000):
            v = A @ p; al = rho / dot(r0, v); s = r - al * v; t = A @ s; w = dot(t, s) / dot(t, t); x += al * p + w * s; r = s - w * t; self.it += 1; done = np.sqrt(dot(r, r).real) <= lim
            if done.any():
                X[:, act[done]] = x[:, done]; k = ~done; act = act[k]
                if not len(act): break
                x, r, r0, p, v, s, t = (q[:, k] for q in (x, r, r0, p, v, s, t)); rho, al, w, lim = rho[k], al[k], w[k], lim[k]
            rn = dot(r0, r); p = r + (rn / rho) * (al / w) * (p - w * v); rho = rn
        if len(act): raise RuntimeError('BiCGStab did not converge')
        if np.max(np.sqrt(dot(z := b - A @ X, z).real) / np.sqrt(dot(b, b).real)) > 20 * self.tol: raise RuntimeError('BiCGStab residual')
        return X


class Ripple(B.Metric):
    """tt1 or conf1 with the wave cos(k(x2 - q)); remap keeps the number of points per proper volume."""
    def __init__(self, kind, eps, n, L, sin=False): super().__init__(kind, eps=eps, n=n, L=L, d=d); self.q = L / (4 * n) if sin else 0.0
    def g(self, X): X = np.atleast_2d(X).copy(); X[:, 2] -= self.q; return super().g(X)


CH = {f'{k}_{p}{n}': (k, n, p == 'sin') for k in ('tt1', 'conf1') for n in (1, 2, 3) for p in ('cos', 'sin')} | {'tt1_uni': ('uni', 0, False)}


def metric(ch, e, Lz):
    """uni = uniform shear (no wave); cos + sin minus uni removes the placement noise of the shear ripple (exgc147_dev4)."""
    k, n, sn = CH[ch]; return D4.uniform(e) if k == 'uni' else Ripple(k, e, n, Lz, sn)


def sample(L, seed, combos, channels=tuple(CH), log=lambda *a: None, Y=None):
    """L = box (4 lengths; the wave runs along L[2]).  combos = [(mass, wilson r), ...].  One network, all channels, the same probes for all."""
    t0 = time.process_time(); L = np.array(L, float); Lz = float(L[2]); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(L.prod()), d)) * L if Y is None else Y
    flat = Ripple('tt1', 0.0, 1, Lz); cb = F.Combi(Y, flat, L); g0 = F.Geo(cb, Y, flat, risky=np.zeros(cb.N, bool)); t1 = time.process_time()
    col = D2.colours(g0, 1); nc = int(col.max() + 1); prng = np.random.default_rng(seed + 1); Z = np.zeros((4 * cb.N, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
    for s in range(4): Z[4 * np.arange(cb.N) + s, 4 * col + s] = ph
    K0 = [g0.operator(m, r) for m, r in combos]; sol = [Solver(K) for K in K0]; y = [s.solve(Z, H=True) for s in sol]; lV0 = np.log(g0.V)
    for s in sol: s.KH = None
    out = dict(L=L.tolist(), seed=int(seed), N=cb.N, incomplete=int(cb.incomplete), ncol=nc, combos=combos, t_setup=t1 - t0, t_y=time.process_time() - t1, ch={}); log(seed, 'setup', round(t1 - t0), 'y', round(out['t_y']))
    for ch in channels:
        tg = time.process_time(); G = [F.Geo(cb, (M := metric(ch, e, Lz)).remap(Y), M) for e in (DL, -DL)]; ts = time.process_time(); vals = []
        for j, (m, r) in enumerate(combos):
            Kp, Km = (g.operator(m, r) for g in G); K1 = (Kp - Km) / (2 * DL); K2 = (Kp + Km - 2 * K0[j]) / DL ** 2; x = sol[j].solve(np.asarray(K1 @ Z))
            vals.append(float(np.real(np.sum(y[j].conj() * np.asarray(K2 @ Z)) - np.sum(y[j].conj() * np.asarray(K1 @ x)))))
        out['ch'][ch] = dict(d2_lndetK=vals, d2_4lnV=float(4 * np.sum(np.log(G[0].V) + np.log(G[1].V) - 2 * lV0) / DL ** 2), nrisky=[g.nrisky for g in G], t_geo=ts - tg, t_solve=time.process_time() - ts)
        log(seed, ch, np.round(vals, 1), round(out['ch'][ch]['d2_4lnV'], 1), 'geo %.0f solve %.0f s' % (ts - tg, out['ch'][ch]['t_solve']))
    out['cpu_s'] = time.process_time() - t0; return out
