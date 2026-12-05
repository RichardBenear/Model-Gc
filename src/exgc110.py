"""EX-GC110 (exploratory): quadrature pilot for the balanced lapse stiffness K_N at mu = 0.05 (spectra A and B).
Lapse family only, via exgc108.respEw (GC106 Whitney engine on the mapped grid p = u - a sin u). Grids:
a = 0.8 at L = 20, 24, 28; a = 0.9, 0.95 at L = 20, 24, 28, 32; |q| = 0.02; plus q = 0.01 at a = 0.9, L = 24, 28, 32.
Plan: spec/EX-GC110_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc110.py run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc108 as Z
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC110'
MU = 0.05
SPEC = dict(A=((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2)), B=((1.0, +1), (2.0, +1), (np.sqrt(2.5), -2)))
GRIDS = {0.8: (20, 24, 28), 0.9: (20, 24, 28, 32), 0.95: (20, 24, 28, 32)}
QSENS = (0.9, (24, 28, 32), 0.01)


def masses():
    out = {}
    for s in SPEC.values():
        for f, _ in s: out[round(f * MU, 12)] = f * MU
    return sorted(out.values())


def jobs():
    J = [(m, L, a, 0.02, True) for a, Ls in GRIDS.items() for L in Ls for m in masses()]
    a, Ls, q = QSENS
    J += [(m, L, a, q, False) for L in Ls for m in masses()]
    return J


def job(args):
    m, L, a, q, uni = args; t0 = time.process_time()
    r = dict(m=m, L=L, a=a, q=q, x=Z.respEw('W', m, L, [q, 0, 0, 0], Z.LAPSE, a))
    if uni: r['uni'] = Z.respEw('W', m, L, np.zeros(4), Z.LAPSE, a)
    return dict(**r, cpu_s=time.process_time() - t0, meta=Z.meta())


def name(m, L, a, q):
    return f"m{m:.6f}_L{L}_a{a:g}_q{q:g}.json"


def run(stop_h=2.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(*j[:4])).exists()]
    todo.sort(key=lambda j: -j[1] ** 4 * (2 if j[4] else 1))
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name(r['m'], r['L'], r['a'], r['q'])).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r['m'], r['L'], r['a'], r['q']), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 2.8)
    elif sys.argv[1] == 'list': print(len(jobs()), 'jobs', masses())
