"""EX-GC153 driver: paired +m / -m regulators.  A continuum Dirac determinant is even in m; the lattice (Wilson) term
adds odd-in-m pieces that depend on the cell shapes (EX-GC152 post hoc).  Averaging each flavour over +m and -m
cancels every odd power exactly and keeps the usual spectrum.  The +m values come from the EX-GC152 records (same
points, probes and PC); this run adds the -m values on the same box-8 samples, plus +0.3 as a reproduction check.
Plan: spec/EX-GC153_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=4; python src/exgc153_run.py run          (resumable; in-run stop GC153_STOP_H)"""
import os, sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('GC148_OUT', str(ROOT / 'results/EX-GC153'))
sys.path.insert(0, str(ROOT / 'src'))
import exgc148_run as E, exgc147_run as R
from multiprocessing import Pool
import platform

BASE = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]
POS152 = [0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]          # EX-GC152 mass list
MASSES = [0.3] + [-m for m in POS152[:8]]                                    # check mass + negatives up to 1.2
SCALES = (0.25, 0.5, 1.0)
STOP_H = float(os.environ.get('GC153_STOP_H', 40.0))
TODO = [(8, s, 1, t) for s in range(6) for t in ('H085', 'P')]


def patch():
    w = {-m: c for m, c in BASE}; R.PV = [(m, w.get(m, 0.0)) for m in MASSES]    # record D = the -m, s = 1 combination


def used_h():
    f = E.OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def safe_job(a):
    patch()
    if used_h() >= STOP_H: return dict(job=list(a), error='in-run stop reached', cpu_s=0.0, peak_mb=0.0)
    return E.safe_job(a)


def run():
    todo = [j for j in TODO if not (E.OUT / 'records' / f'D_L{j[0]}_{j[3]}_s{j[1]:03d}_p{j[2]}.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', len(todo), 'workers', W, 'stop', STOP_H, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap(safe_job, todo): E.finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': E.finish(safe_job((int(sys.argv[2]), int(sys.argv[3]), 1, sys.argv[4])))
