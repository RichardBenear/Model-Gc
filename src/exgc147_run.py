"""EX-GC147 Stage 0 driver (G2 + N1): phase pair P = Pi(cos) + Pi(sin) - Pi(uniform) for the TT channel (n = 1) on the
4D exact-geodesic random spinor substrate, by the stochastic estimator (BiCGStab, distance-1 colouring with spin
dilution, the same probes for all channels and flavours) and, at boxes 4-5, exactly (LU finite differences on the
same builds).  Plan: spec/EX-GC147_plan.md.  CVM, our construction.
    MODELG_WORKERS=4 python src/exgc147_run.py run 3.6        (resumable per record; 3.6 = Stage 0 stop, core-h)
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, scipy.sparse.linalg as sl
import exgc137 as A, exgc137b as B, exgc147 as F, exgc147_dev2 as D2, exgc147_dev4 as D4, exgc147_ledger as LG
REC = Path(os.environ.get('GC147_REC', ROOT / 'results/EX-GC147/stage0/records'))
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; d = 4; DL = 0.001; REPS = 3; TOL = 1e-8
PTS = {4: 16, 5: 10, 6: 6}                                  # samples per box (N1); the first 10 at boxes 4, 5 = G2
EXACT = (4, 5)
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def seed(L, s): return int(np.random.SeedSequence([20261213, 147, L, s]).generate_state(1)[0])


def jobs():
    J = []
    for s in range(max(PTS.values())):
        for L in sorted(PTS):
            if s < PTS[L]: J.append((L, s))
    return J


def name(j): return f"P_L{j[0]}_{j[1]:03d}.json"


def mets(L, n=1):
    return {'cos': lambda e: B.Metric('tt1', eps=e, n=n, L=L, d=d), 'sin': lambda e: D4.Shifted(e, n, L), 'uni': lambda e: D4.uniform(e)}


class Solver:
    def __init__(self, K):
        self.K = K.tocsr(); self.KH = K.conj().T.tocsr(); self.it = 0; self.n = 0

    def _s(self, A_, b):
        c = [0]
        def cb(x): c[0] += 1
        x, info = sl.bicgstab(A_, b, rtol=TOL, atol=0.0, callback=cb, maxiter=5000)
        if info != 0: raise RuntimeError(f'bicgstab info {info}')
        self.it += c[0]; self.n += 1; return x

    def solve(self, Bm, H=False):
        A_ = self.KH if H else self.K; return np.stack([self._s(A_, Bm[:, k]) for k in range(Bm.shape[1])], axis=1)


def job(j):
    L, s = j; t0 = time.process_time(); rng = np.random.default_rng(seed(L, s)); Y = rng.random((rng.poisson(L ** d), d)) * L
    M = mets(L); m0 = M['cos'](0.0); tc = time.process_time(); cb = F.Combi(Y, m0, L); out = dict(L=L, s=s, N=int(len(Y)), t_combi=time.process_time() - tc)
    tg = time.process_time(); G = {ch: {e: F.Geo(cb, Y, M[ch](e)) for e in (DL, -DL)} for ch in M}
    out['t_geo'] = time.process_time() - tg; out['nrisky'] = {ch: [G[ch][e].nrisky for e in (DL, -DL)] for ch in G}
    g0 = F.Geo(cb, Y, m0, risky=np.zeros(cb.N, bool)); out['incomplete'] = int(cb.incomplete)
    ex = {ch: 0.0 for ch in M}; K1 = {ch: [] for ch in M}; K2 = {ch: [] for ch in M}; K0s = []
    te = time.process_time()
    for m, c in PV:
        K0 = g0.operator(m); K0s.append(K0); F0 = A.logdet(K0) if L in EXACT else None
        for ch in M:
            Kp, Km = G[ch][DL].operator(m), G[ch][-DL].operator(m)
            K1[ch].append((Kp - Km) / (2 * DL)); K2[ch].append((Kp + Km - 2 * K0) / DL ** 2)
            if L in EXACT: ex[ch] += c * (A.logdet(Kp) + A.logdet(Km) - 2 * F0) / DL ** 2
    out['t_exact'] = time.process_time() - te
    if L in EXACT: out['exact'] = ex; out['exact_P'] = ex['cos'] + ex['sin'] - ex['uni']
    # stochastic estimate
    ts = time.process_time(); col = D2.colours(g0, 1); nc = int(col.max() + 1); M4 = 4 * cb.N; prng = np.random.default_rng(seed(L, s) + 1)
    sol = [Solver(K) for K in K0s]; reps = []
    for r in range(REPS):
        Z = np.zeros((M4, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
        for sp_ in range(4): Z[4 * np.arange(cb.N) + sp_, 4 * col + sp_] = ph
        est = {ch: 0.0 for ch in M}
        for k, (m, c) in enumerate(PV):
            y = sol[k].solve(Z, H=True)
            for ch in M:
                x = sol[k].solve(np.asarray(K1[ch][k] @ Z))
                est[ch] += c * float(np.real(np.sum(y.conj() * np.asarray(K2[ch][k] @ Z)) - np.sum(y.conj() * np.asarray(K1[ch][k] @ x))))
        est['P'] = est['cos'] + est['sin'] - est['uni']; reps.append(est)
    out['reps'] = reps; out['ncol'] = nc; out['solves'] = int(sum(q.n for q in sol)); out['bicg_iters'] = int(sum(q.it for q in sol))
    out['t_stoch'] = time.process_time() - ts
    return dict(job=list(j), out=out, cpu_s=time.process_time() - t0, meta=META())


def safe_job(j):
    t0 = time.process_time()
    try: return job(j)
    except Exception as ex: return dict(job=list(j), out={}, error=repr(ex), cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', len(todo), 'used %.3f' % LG.used_h(), flush=True)
    with Pool(W) as pool:
        for r in pool.imap_unordered(safe_job, todo):
            (REC / name(r['job'])).write_text(json.dumps(r) + '\n'); LG.add('N1', r['cpu_s'], job=r['job'])
            u = LG.used_h(); print(r['job'], '%.0f s' % r['cpu_s'], r.get('error', ''), 'used %.3f' % u, flush=True)
            if u + (W - 1) * float(os.environ.get('GC147_RESERVE_S', 400)) / 3600 >= stop_h:
                print('STOP at %.3f core-h' % u, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 3.6)
    elif sys.argv[1] == 'one':
        r = safe_job((int(sys.argv[2]), int(sys.argv[3]))); print(json.dumps(r)[:3000])
