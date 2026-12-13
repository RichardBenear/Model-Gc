"""EX-GC144 driver (exploratory, cloud): does the counted vacuum's realised cosmological-type term fluctuate like
1/sqrt(N) on the fixed-count ("number = volume") random substrate?  Plan spec/EX-GC144_plan.md.  CVM, our construction.
  MODELG_WORKERS=4 python src/exgc144_run.py gates
  MODELG_WORKERS=4 python src/exgc144_run.py run 2.7          (resumable per record; 2.7 = ledger core-h stop)
Each job: N = L^d uniform points on the periodic unit box scaled to side L (unit density, exactly N events),
Delaunay complex (exgc133e), and W(m) = -sum_k logdet(Delta_k + m^2) of the Hodge Dirac-Kahler field for the masses
s*(1.0, 1.3, 1.6, 1.9).  Gamma = W/2 (one DK fermion's -ln Z) is formed by the scorer with the PV weights."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc133e as G
REC = Path(os.environ.get('GC144_REC', ROOT / 'results/EX-GC144/records')); OUT = ROOT / 'results/EX-GC144'
MS = np.array([1.0, 1.3, 1.6, 1.9]); ENT = 20261213
# (tag, d, L, samples, mass scales)
POINTS = [('A3L6', 3, 6, 40, (0.5, 1.0, 2.0)), ('A3L8', 3, 8, 40, (0.5, 1.0, 2.0)), ('A3L10', 3, 10, 40, (0.5, 1.0, 2.0)),
          ('A3L12', 3, 12, 40, (0.5, 1.0, 2.0)), ('A3L16', 3, 16, 40, (0.5, 1.0, 2.0)),
          ('B4L3', 4, 3, 48, (1.0, 2.0)), ('B4L4', 4, 4, 48, (1.0, 2.0))]
PTS = {p[0]: p for p in POINTS}
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def masses(sc): return sorted({round(float(s * m), 6) for s in sc for m in MS})


def points(d, L, k):
    rng = np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(144, d, L, k)))
    return rng.random((L ** d, d))                       # exactly N = L^d events: number = volume


def build(d, L, k):
    U = points(d, L, k); B = L * np.eye(d); cx = G.complex_for("P", U, L, B); Ms, vol = G.whitney(cx, B)
    return U, cx, Ms, vol


def job(j):
    tag, k = j; t0 = time.process_time(); _, d, L, _, sc = PTS[tag]
    U, cx, Ms, vol = build(d, L, k); ms = masses(sc); W = G.W_fast(cx, Ms, ms)
    return dict(tag=tag, d=d, L=L, k=k, N=len(U), n=cx.n, W={f"{m:.6f}": float(W[m]) for m in ms},
                vol_sum=float(vol.sum()), vol_min=float(vol.min()), cpu_s=time.process_time() - t0, meta=META())


def jobs():
    # round-robin over sample index so that an in-run stop leaves every point with a similar sample count
    J = []
    for k in range(max(p[3] for p in POINTS)):
        for p in POINTS:
            if k < p[3]: J.append((p[0], k))
    return J


def name(j): return f"{j[0]}_{j[1]:03d}.json"


def gates():
    """G1 independent factorisations agree (relative <= 1e-9): 3D L6, W_fast (coexact, CHOLMOD) = W_block (full block
    matrix, SuperLU); 4D L3, W_fast with CHOLMOD = W_fast with SuperLU (the 4D block route is too slow, as in GC133E).
    G2 PV weights cancel STr 1, m^2, m^4.  G3 simplex volumes sum to L^d (complete periodic complex)."""
    out = {}; A = np.vstack([np.ones(4), MS ** 2, MS ** 4]); C = np.r_[1.0, np.linalg.solve(A[:, 1:], -A[:, 0])]
    out['PV_weights'] = C.tolist(); out['G2'] = float(np.max(np.abs(A @ C))); g1, g3 = {}, {}
    ms = masses((1.0,))
    U, cx, Ms, vol = build(3, 6, 999); Wf = G.W_fast(cx, Ms, ms); Wb = G.W_block(cx, Ms, ms)
    g1['d3L6_block'] = max(abs(Wf[m] - Wb[m]) / abs(Wb[m]) for m in ms); g3['d3L6'] = abs(vol.sum() / 6 ** 3 - 1)
    U, cx, Ms, vol = build(4, 3, 999); Wf = G.W_fast(cx, Ms, ms); ch = G._chol; G._chol = None
    try: Ws = G.W_fast(cx, Ms, ms)
    finally: G._chol = ch
    g1['d4L3_superlu'] = max(abs(Wf[m] - Ws[m]) / abs(Ws[m]) for m in ms); g3['d4L3'] = abs(vol.sum() / 3 ** 4 - 1)
    out['G1'] = g1; out['G3'] = g3
    out['pass'] = dict(G1=all(v <= 1e-9 for v in g1.values()), G2=out['G2'] <= 1e-12, G3=all(v <= 1e-9 for v in g3.values()))
    OUT.mkdir(parents=True, exist_ok=True); json.dump(out, open(OUT / 'gates.json', 'w'), indent=1); print(out)


def run(stop_h, reserve_s=float(os.environ.get('GC144_RESERVE_S', 150))):
    REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.load(open(f))['cpu_s'] for f in REC.glob('*.json')) / 3600
    nw = int(os.environ.get('MODELG_WORKERS', 4)); print(f"todo {len(todo)} used {used:.3f} core-h, stop {stop_h}", flush=True)
    with Pool(nw) as pool:
        for r in pool.imap_unordered(job, todo):
            json.dump(r, open(REC / name((r['tag'], r['k'])), 'w')); used += r['cpu_s'] / 3600
            print(r['tag'], r['k'], "%.1f s used %.3f" % (r['cpu_s'], used), flush=True)
            if used + nw * reserve_s / 3600 > stop_h:
                print("IN-RUN STOP", flush=True); pool.terminate(); break
    print("done used %.3f" % used, flush=True)


if __name__ == "__main__":
    {'gates': gates, 'run': lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 2.7)}[sys.argv[1]]()
