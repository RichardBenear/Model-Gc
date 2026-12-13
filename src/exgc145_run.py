"""EX-GC145 driver (exploratory, cloud): 3D check of how the per-event vacuum noise, the bare vacuum density and the
induced G scale as the vacuum's fields get lighter than the cells.  Plan spec/EX-GC145_plan.md.  CVM, our construction.
Reuses EX-GC144's fixed-count samples (same seeds, so the same complexes) and adds mass scales.
  MODELG_WORKERS=4 python src/exgc145_run.py run 1.8"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc133e as G, exgc144_run as R144
REC = Path(os.environ.get('GC145_REC', ROOT / 'results/EX-GC145/records'))
# (tag, d, L, samples, new mass scales); EX-GC144 A3L16 already holds s 0.5, 1, 2 for k 0-39 on the same points
POINTS = [('C3L16', 3, 16, 40, (0.25, 0.354, 0.707, 1.414)), ('C3L12', 3, 12, 40, (0.25,)), ('C3L20', 3, 20, 12, (0.25,))]
PTS = {p[0]: p for p in POINTS}


def job(j):
    tag, k = j; t0 = time.process_time(); _, d, L, _, sc = PTS[tag]
    U, cx, Ms, vol = R144.build(d, L, k); ms = R144.masses(sc); W = G.W_fast(cx, Ms, ms)
    return dict(tag=tag, d=d, L=L, k=k, N=len(U), n=cx.n, W={f"{m:.6f}": float(W[m]) for m in ms},
                vol_min=float(vol.min()), cpu_s=time.process_time() - t0, meta=R144.META())


def jobs():
    J = []
    for k in range(max(p[3] for p in POINTS)):
        for p in POINTS:
            if k < p[3]: J.append((p[0], k))
    return J


def run(stop_h, reserve_s=float(os.environ.get('GC145_RESERVE_S', 200))):
    REC.mkdir(parents=True, exist_ok=True); nm = lambda j: REC / f"{j[0]}_{j[1]:03d}.json"
    todo = [j for j in jobs() if not nm(j).exists()]
    used = sum(json.load(open(f))['cpu_s'] for f in REC.glob('*.json')) / 3600
    nw = int(os.environ.get('MODELG_WORKERS', 4)); print(f"todo {len(todo)} used {used:.3f}, stop {stop_h}", flush=True)
    with Pool(nw) as pool:
        for r in pool.imap_unordered(job, todo):
            json.dump(r, open(nm((r['tag'], r['k'])), 'w')); used += r['cpu_s'] / 3600
            print(r['tag'], r['k'], "%.1f s used %.3f" % (r['cpu_s'], used), flush=True)
            if used + nw * reserve_s / 3600 > stop_h: print("IN-RUN STOP", flush=True); pool.terminate(); break
    print("done used %.3f" % used, flush=True)


if __name__ == "__main__":
    {'run': lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.8)}[sys.argv[1]]()
