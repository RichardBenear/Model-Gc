"""EX-GC137 Stage A driver (exploratory).  Plan: spec/EX-GC137_plan.md.
  python src/exgc137_run.py run [stop_h]      (resumable per record; stop_h = production core-h stop)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc137 as G
REC = Path(os.environ.get('GC137_REC', ROOT / 'results/EX-GC137/records'))
PV = [(0.0, 1.0), (0.6, -1.8), (0.9, 0.8)]; EPS = (0.0, 0.3, -0.3); NS = {4: 80, 5: 40, 6: 6}
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def seed(L, s): return 137000000 + 1000 * L + s


def points(L, s):
    rng = np.random.default_rng(seed(L, s)); n = rng.poisson(L ** 4); return rng.random((n, 4))


def jobs():
    J = [('gate', 5, 0), ('spec', 5, 0), ('spec', 5, 1)]
    for s in range(max(NS.values())):
        for L in (4, 5, 6):
            if s < NS[L]: J.append(('tor', L, s))
    return J


def name(j): return f"{j[0]}_{j[1]}_{j[2]:04d}.json"


def lowsv(C, r, k=96):
    K = C.operator(0.0, r=r).toarray(); a = np.repeat(C.V, 4) ** -0.5
    return np.sort(np.linalg.svd(a[:, None] * K * a[None, :], compute_uv=False))[:k]


def job(j):
    kind, L, s = j; t0 = time.process_time(); out = {}
    if kind == 'tor':
        u = points(L, s); F = {}; diag = {}
        for e in EPS:
            C = G.Complex4(u, G.strainB(L, e)); F[str(e)] = {str(m): G.logdet(C.operator(m)) for m, _ in PV}
            diag[str(e)] = dict(volerr=abs(C.vol_total / L ** 4 - 1), Verr=abs(C.V.sum() / L ** 4 - 1), zero_star=C.neg, nedge=int(len(C.i)), nsimp=int(C.nsimp))
        out = dict(n=int(len(u)), F=F, diag=diag)
    elif kind == 'spec':
        C = G.Complex4(points(L, 900 + s), G.strainB(L, 0.0))         # spectrum seeds (not used in strain scoring)
        out = dict(wilson=lowsv(C, 1.0).tolist(), naive=lowsv(C, 0.0).tolist(), p0=2 * np.pi / L)
    else:                                                              # gates
        u = points(L, 999); C = G.Complex4(u, G.strainB(L, 0.3)); rng = np.random.default_rng(7)
        fr = [G.rand_spin(rng) for _ in range(C.N)]; S = np.array([f[0] for f in fr]); R = np.array([f[1] for f in fr])
        H = C.operator(0.0, r=0.0); g = {}
        g['antiherm'] = float(abs(H + H.conj().T).max())
        g['gauge'] = max(abs(G.logdet(C.operator(m)) - G.logdet(C.operator(m, frames=(S, R)))) for m, _ in PV)
        g['dense'] = max(abs(G.logdet(C.operator(m)) - G.logdet_dense(C.operator(m))) for m, _ in PV)
        g['volerr'] = abs(C.vol_total / L ** 4 - 1); g['Verr'] = abs(C.V.sum() / L ** 4 - 1); g['zero_star'] = C.neg
        gf = 0.0
        for Lg in (4, 5):
            for e in (0.0, 0.3):
                Cg = G.Complex4(G.grid_u(Lg), G.strainB(Lg, e), grid=Lg)
                gf = max(gf, max(abs(G.logdet(Cg.operator(m)) - G.grid_fourier(Lg, e, m)) for m, _ in PV))
        g['grid_fourier'] = gf
        g['image_conv'] = max(abs(G.cont_F(G.strainB(Lg, e), m, R=10) - G.cont_F(G.strainB(Lg, e), m, R=14)) for Lg in (4, 5, 6) for e in EPS for m, _ in PV)
        out = g
    return dict(kind=kind, L=L, s=s, **out, cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used %.3f' % used, flush=True)
    W = int(os.environ.get('MODELG_WORKERS', 4)); busy = {}
    with Pool(W) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name((r['kind'], r['L'], r['s']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(r['kind'], r['L'], r['s'], '%.1f s' % r['cpu_s'], 'used %.3f' % used, flush=True)
            # in-run stop: completed records + (workers-1) jobs possibly in flight at <= 160 s each
            if used + (W - 1) * 160 / 3600 >= stop_h:
                print('STOP at %.3f core-h' % used, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.4)
