"""EX-GC146 driver (exploratory): the everpresent-Lambda amplitude in 4D at lighter vacuum fields.
Plan spec/EX-GC146_plan.md.  CVM, our construction.  Same construction as EX-GC144 (fixed-count random substrate,
PV-balanced Hodge Dirac-Kahler vacuum, exgc133e engine); new mass scales and box 5.
  MODELG_WORKERS=4 python src/exgc146_run.py run 18        (resumable per record; 18 = ledger core-h stop)
Needs scikit-sparse (CHOLMOD); without it the SuperLU fallback is far slower in 4D: check with  python src/exgc146_run.py check"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc133e as G, exgc144_run as R144
REC = Path(os.environ.get('GC146_REC', ROOT / 'results/EX-GC146/records'))
SC = (0.5, 0.707, 1.0, 1.414)
# (tag, d, L, samples); seeds SeedSequence(20261213, (144, 4, L, k)): L4 = the EX-GC144 B4L4 samples, L5 new
POINTS = [('D4L4', 4, 4, 40), ('D4L5', 4, 5, 40)]
PTS = {p[0]: p for p in POINTS}


def job(j):
    tag, k = j; t0 = time.process_time(); _, d, L, _ = PTS[tag]
    U, cx, Ms, vol = R144.build(d, L, k); ms = R144.masses(SC); W = G.W_fast(cx, Ms, ms)
    return dict(tag=tag, d=d, L=L, k=k, N=len(U), n=cx.n, W={f"{m:.6f}": float(W[m]) for m in ms},
                vol_min=float(vol.min()), cholmod=G._chol is not None, cpu_s=time.process_time() - t0, meta=R144.META())


def jobs():
    J = []
    for k in range(max(p[3] for p in POINTS)):
        for p in POINTS:
            if k < p[3]: J.append((p[0], k))
    return J


def run(stop_h, reserve_s=float(os.environ.get('GC146_RESERVE_S', 1800))):
    REC.mkdir(parents=True, exist_ok=True); nm = lambda j: REC / f"{j[0]}_{j[1]:03d}.json"
    todo = [j for j in jobs() if not nm(j).exists()]
    used = sum(json.load(open(f))['cpu_s'] for f in REC.glob('*.json')) / 3600
    nw = int(os.environ.get('MODELG_WORKERS', 4)); print(f"todo {len(todo)} used {used:.3f}, stop {stop_h}, cholmod {G._chol is not None}", flush=True)
    with Pool(nw) as pool:
        for r in pool.imap_unordered(job, todo):
            json.dump(r, open(nm((r['tag'], r['k'])), 'w')); used += r['cpu_s'] / 3600
            print(r['tag'], r['k'], "%.0f s used %.3f" % (r['cpu_s'], used), flush=True)
            if used + nw * reserve_s / 3600 > stop_h: print("IN-RUN STOP", flush=True); pool.terminate(); break
    print("done used %.3f" % used, flush=True)


def check():
    print("CHOLMOD available:", G._chol is not None)
    t = time.process_time(); r = job(('D4L4', 0)); print("D4L4 sample 0: %.0f s (16 masses)" % (time.process_time() - t))


if __name__ == "__main__":
    {'run': lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 18), 'check': check}[sys.argv[1]]()
