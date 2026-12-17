"""EX-GC152 driver: mass ladder.  Does the gap between random (Poisson) and spread (hard-core rmin 0.85) points shrink
when all regulator masses are scaled down, so that every field averages over many points?  Box 8, the EX-GC149 points
and probes ('P' and 'H085', s0-5), the same lean estimator (src/exgc148_run.py job), but ten masses per sample:
MASSES = 0.3 x {1/4, 1/2, 3/4, 1, 3/2, 2, 3, 4, 6, 8}.  A ladder rung at scale s uses masses s x (0.3, 0.6, 0.9, 1.2)
with the usual weights (1, -2, 9/7, -2/7); s = 1/4, 1/2, 1, 2.  The record's Pi and D are the s = 1 combination, so
they reproduce EX-GC149 exactly.  Plan: spec/EX-GC152_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=4; python src/exgc152_run.py run          (resumable; in-run stop GC152_STOP_H)"""
import os, sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('GC148_OUT', str(ROOT / 'results/EX-GC152'))
sys.path.insert(0, str(ROOT / 'src'))
import exgc148_run as E, exgc147_run as R
from multiprocessing import Pool
import platform

BASE = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]
MASSES = [round(0.3 * f, 6) for f in (0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8)]
SCALES = (0.25, 0.5, 1.0, 2.0)
STOP_H = float(os.environ.get('GC152_STOP_H', 40.0))                    # in-run stop (summed CPU h in the ledger)
TODO = [(8, s, 1, t) for s in range(6) for t in ('H085', 'P')]


def patch():
    w = {m: c for m, c in BASE}; R.PV = [(m, w.get(m, 0.0)) for m in MASSES]   # Pi, D = s = 1 combination


def used_h():
    f = E.OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def safe_job(a):
    patch()
    if used_h() >= STOP_H: return dict(job=list(a), error='in-run stop reached', cpu_s=0.0, peak_mb=0.0)
    return E.safe_job(a)


def rung(flav, s):
    """PV combination at scale s from a record's ten per-mass values."""
    return sum(c * flav[MASSES.index(round(m * s, 6))] for m, c in BASE)


def run():
    todo = [j for j in TODO if not (E.OUT / 'records' / f'D_L{j[0]}_{j[3]}_s{j[1]:03d}_p{j[2]}.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', len(todo), 'workers', W, 'stop', STOP_H, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap(safe_job, todo): E.finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': E.finish(safe_job((int(sys.argv[2]), int(sys.argv[3]), 1, sys.argv[4])))
