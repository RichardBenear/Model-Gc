"""EX-GC150 driver: strength of the Einstein-sign TT term on spread (hard-core) points.  Part A: box 12, rmin 0.85,
4 samples (1 worker: ~10 GB each).  Part B: box 8, rmin 0.90, 6 samples (4 workers, ~2 GB each).  Same lean
estimator as EX-GC148/149 (src/exgc148_run.py job).  Plan: spec/EX-GC150_plan.md.  CVM, our construction.
    PowerShell:  python src/exgc150_run.py run        (part B first with 4 workers, then part A with 1; resumable)"""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('GC148_OUT', str(ROOT / 'results/EX-GC150'))
sys.path.insert(0, str(ROOT / 'src'))
import exgc148_run as E
from multiprocessing import Pool
import platform

PART_B = [(8, s, 1, 'H090') for s in range(6)]
PART_A = [(12, s, 1, 'H085') for s in range(4)]


def done(j): return (E.OUT / 'records' / f'D_L{j[0]}_{j[3]}_s{j[1]:03d}_p{j[2]}.json').exists()


def run():
    print(platform.platform(), flush=True)
    for todo, W in ((PART_B, int(os.environ.get('MODELG_WORKERS', 4))), (PART_A, 1)):
        todo = [j for j in todo if not done(j)]; print('todo', todo, 'workers', W, flush=True)
        if not todo: continue
        with Pool(W, maxtasksperchild=1) as pool:
            for r in pool.imap_unordered(E.safe_job, todo): E.finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': E.finish(E.safe_job((int(sys.argv[2]), int(sys.argv[3]), 1, sys.argv[4])))
