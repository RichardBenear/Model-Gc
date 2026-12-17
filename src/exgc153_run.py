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
import numpy as np

BASE = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]
POS152 = [0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]          # EX-GC152 mass list
MASSES = [0.3] + [-m for m in POS152[:8]]                                    # check mass + negatives up to 1.2
SCALES = (0.25, 0.5, 1.0)
STOP_H = float(os.environ.get('GC153_STOP_H', 40.0))
TODO = [(8, s, 1, t) for s in range(6) for t in ('H085', 'P')]


class Solver(R.Solver):
    """BiCGStab breaks down at box 8 for m = -0.9 and -1.2 (scipy info -10 / no convergence), although K stays well
    conditioned (smallest singular value ~0.9).  Negative masses therefore use conjugate gradients on the normal
    equations (K^H K x = K^H b; ~50-70 iterations at box 8, true residual ~1e-11).  Positive masses keep BiCGStab, so
    the +0.3 check reproduces EX-GC152 bit for bit.  Solvers are built in the order of R.PV, one job per process."""
    count = 0

    def __init__(self, K):
        super().__init__(K); self.m = R.PV[Solver.count % len(R.PV)][0]; Solver.count += 1

    def _s(self, A_, b):
        if self.m >= 0: return super()._s(A_, b)
        if A_ is self.K:                                                   # adjoint of the system matrix
            if getattr(self, '_KHc', None) is None: self._KHc = self.K.conj().T.tocsr()   # (driver drops self.KH)
            B_ = self._KHc
        else: B_ = self.K
        c = [0]
        def cb(x): c[0] += 1
        op = R.sl.LinearOperator(A_.shape, matvec=lambda v: B_ @ (A_ @ v), dtype=complex)
        x, info = R.sl.cg(op, B_ @ b, rtol=1e-11, atol=0.0, callback=cb, maxiter=20000)
        res = np.linalg.norm(A_ @ x - b) / np.linalg.norm(b)
        if info != 0 or res > 1e-8: raise RuntimeError(f'cgnr info {info} residual {res:.1e}')
        self.it += c[0]; self.n += 1; return x


def patch():
    w = {-m: c for m, c in BASE}; R.PV = [(m, w.get(m, 0.0)) for m in MASSES]    # record D = the -m, s = 1 combination
    R.Solver = Solver; Solver.count = 0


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
