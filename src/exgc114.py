"""EX-GC114 (exploratory): CVM tensor kernel F(Q^2) along Euclidean time for the balanced spectra, to continue it
below the pair threshold and look for a spin-2 ghost. Engine exgc108.respEw (Whitney, a = 0.9), tensor INV['xy'].
One record per (flavour mass, L, Q). Plan: spec/EX-GC114_plan.md. CVM, our construction.
  python src/exgc114.py run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z
from exgc113 import SPEC
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC114'
A_MAP = 0.9
QM_FULL = (0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2, 3, 5)
QM_GRID = (0, 0.5, 1.5)
QM_005 = (0, 0.1, 0.2, 0.5, 1, 1.5, 2, 3)
RUNS = (('C', 0.1, 20, QM_FULL), ('C', 0.1, 24, QM_GRID), ('A', 0.1, 20, QM_FULL), ('C', 0.05, 24, QM_005))


def jobs():
    J = []
    for spec, mu, L, qm in RUNS:
        J += [(round(f * mu, 12), L, round(x * mu, 12)) for x in qm for f, _ in SPEC[spec]]
    seen = set(); return [j for j in J if not (j in seen or seen.add(j))]


def job(a):
    m, L, Q = a; t0 = time.process_time()
    r = Z.respEw('W', m, L, np.array([0, 0, 0, Q]), X.INV['xy'], A_MAP)
    return dict(m=m, L=L, a=A_MAP, Q=Q, resp=r, cpu_s=time.process_time() - t0, meta=Z.meta())


def name(m, L, Q):
    return f"m{m:.6f}_L{L}_Q{Q:.6f}.json"


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(*j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap(job, todo):
            (REC / name(r['m'], r['L'], r['Q'])).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r['m'], r['L'], r['Q']), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
