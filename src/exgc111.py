"""EX-GC111 (exploratory): GC109's tensor channels for spectrum A at mu = 0.05 on GC110's converged mapping a = 0.9,
L = 24 and 28 (exgc108.job unchanged, centre placement, |q| = 0.02). Plan: spec/EX-GC111_plan.md.
Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc111.py run [stop_h]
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
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC111'
MU = 0.05; A_MAP = 0.9; LS = (24, 28)
SPEC_A = ((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2))


def jobs():
    return [(f * MU, L, A_MAP, False) for L in LS for f, _ in SPEC_A]


def run(stop_h=1.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / Z.name(dict(m=j[0], L=j[1], a=j[2], smooth=j[3]))).exists()]
    todo.sort(key=lambda j: -j[1])
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(Z.job, todo):
            (REC / Z.name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(Z.name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.8)
