"""EX-GC109 (exploratory): the balanced boson-fermion counted vacuum (GC108) at smaller mass scale and with a second
spectrum. Reuses exgc108.job unchanged (per-flavour responses, mapped grid a = 0.8).
  Spectrum A (GC108): fermions mu, 3 mu; complex boson sqrt(5) mu.     mu = 0.05 at L = 16, 20 (smooth too), 24.
  Spectrum B (new):   fermions mu, 2 mu; complex boson sqrt(5/2) mu.   mu = 0.2, 0.1 (L = 16), 0.05 (L = 20).
Both have STr 1 = STr M^2 = 0. Plan: spec/EX-GC109_plan.md. Our construction; not LaViolette's Model G, not Chain Theory.
  python src/exgc109.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc108 as Z
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC109'
SPEC = dict(A=((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2)), B=((1.0, +1), (2.0, +1), (np.sqrt(2.5), -2)))
A_L = (16, 20, 24); B_RUNS = ((0.2, 16), (0.1, 16), (0.05, 20))


def jobs():
    J = [(f * 0.05, L, Z.ALPHA, L == 20, 0.02) for L in A_L for f, _ in SPEC['A']]
    J += [(f * mu, L, Z.ALPHA, False, 0.02) for mu, L in B_RUNS for f, _ in SPEC['B']]
    J += [(f * 0.05, 20, Z.ALPHA, False, 0.01) for f, _ in SPEC['A']]          # q-sensitivity (reported)
    return J


def job(args):
    Z.Q = args[4]; return Z.job(args[:4])


def name(r):
    return Z.name(r)[:-5] + ('' if abs(r['q'] - 0.02) < 1e-12 else f"_q{r['q']:g}") + '.json'


def run(stop_h=1.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [a for a in jobs() if not (REC / name(dict(m=a[0], L=a[1], a=a[2], smooth=a[3], q=a[4]))).exists()]
    todo.sort(key=lambda a: -a[1] ** 4 * (1.7 if a[3] else 1))
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.8)
