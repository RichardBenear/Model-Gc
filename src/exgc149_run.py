"""EX-GC149 driver: does spreading the points out (minimum distance) change the sign of the TT response?  Box 8,
Poisson control 'P' and hard-core points 'H060' (rmin 0.60) and 'H085' (rmin 0.85), same lean estimator as EX-GC148
(src/exgc148_run.py job).  Plan: spec/EX-GC149_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=4; python src/exgc149_run.py run          (resumable)"""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('GC148_OUT', str(ROOT / 'results/EX-GC149'))
sys.path.insert(0, str(ROOT / 'src'))
import exgc148_run as E
from multiprocessing import Pool
import platform

TODO = [(8, s, 1, t) for s in range(6) for t in ('H085', 'H060')] + [(8, s, 1, 'P') for s in range(4)]


def run():
    todo = [j for j in TODO if not (E.OUT / 'records' / f'D_L{j[0]}_{j[3]}_s{j[1]:03d}_p{j[2]}.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', len(todo), 'workers', W, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(E.safe_job, todo): E.finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': E.finish(E.safe_job((int(sys.argv[2]), int(sys.argv[3]), 1, sys.argv[4])))
