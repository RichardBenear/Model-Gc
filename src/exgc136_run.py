"""EX-GC136 driver (exploratory): sphere spectra and torus strain responses. Plan spec/EX-GC136_plan.md.
  python src/exgc136_run.py run [stop_h]      (resumable per record)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc136 as G
REC = Path(os.environ.get('GC136_REC', ROOT / 'results/EX-GC136/records'))
PV = [(0.0, 1.0), (0.6, -1.8), (0.9, 0.8)]; EPS = (0.0, 0.15, -0.15, 0.3, -0.3); NS = 400
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def jobs():
    J = [('gate', 0, 0)]
    J += [('sph', N, s) for N in (16000, 4000, 1000) for s in range(4)]
    J += [('reg', L, 0) for L in (32, 24)]
    J += [('tor', L, s) for L in (32, 24) for s in range(NS)]
    return J


def name(j): return f"{j[0]}_{j[1]}_{j[2]:04d}.json"


def torusF(u, L, tris=None):
    out = {}
    for e in EPS:
        T = G.Torus(u, L * np.diag([np.exp(e), np.exp(-e)]), tris=tris); out[str(e)] = {str(m): T.logdet(m) for m, _ in PV}
    return out


def job(j):
    kind, a, s = j; t0 = time.process_time(); out = {}
    if kind == 'sph':
        S = G.Sphere(a, np.random.default_rng(136000 + 10 * a + s)); S.fix_spin(S.omega)
        out = dict(wilson=G.lowsv(S, 1.0, 40).tolist(), naive=G.lowsv(S, 0.0, 40).tolist(), defects=S.parity_defects)
    elif kind == 'reg':
        u, tr = G.grid_tris(a); out = dict(F=torusF(u, a, tr))
    elif kind == 'tor':
        rng = np.random.default_rng(136100000 + 1000 * a + s); n = rng.poisson(a * a); u = rng.random((n, 2))
        out = dict(n=int(n), F=torusF(u, a))
    else:                                                     # gates
        S = G.Sphere(1000, np.random.default_rng(136999)); S.fix_spin(S.omega); M, W = S.build(0.0)
        S2 = G.Sphere(1000, np.random.default_rng(136999), frames='random'); S2.fix_spin(S2.omega)
        g_sph = float(np.abs(G.lowsv(S, 1.0, 40) - G.lowsv(S2, 1.0, 40)).max())
        rng = np.random.default_rng(136100000 + 24000); n = rng.poisson(576); u = rng.random((n, 2)); B = 24 * np.eye(2)
        T = G.Torus(u, B); T2 = G.Torus(u, B, frames='random', rng=np.random.default_rng(5))
        g_tor = max(abs(T.logdet(m) - T2.logdet(m)) for m, _ in PV); Mt, _ = T.build(0.0)
        fs = G.lowsv(T, 1.0, 16)[:8] * 24 / (2 * np.pi) / np.sqrt(0.5)
        out = dict(antiherm=float(max(np.abs(M + M.conj().T).max(), np.abs(Mt + Mt.conj().T).max())), gauge_sphere=g_sph, gauge_torus=float(g_tor), free_ratio=fs.tolist())
    return dict(kind=kind, a=a, s=s, **out, cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used %.3f' % used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name((r['kind'], r['a'], r['s']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            if r['kind'] != 'tor' or r['s'] % 50 == 0: print(name((r['kind'], r['a'], r['s'])), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('IN-RUN STOP', flush=True); pool.terminate(); return


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.85)
