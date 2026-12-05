"""EX-GC119 (exploratory): a fourth Pauli-Villars field to shrink GC118's tachyonic uniform term. Same engine and
observables as EX-GC118 (exgc118.job); new PV masses 0.7 and 0.8 (0.4-0.6 reuse GC118 records). Responses are linear in
the flavour weights, so three designs are scored from one set of per-mass records:
  primary  M6   : PV 0.4, 0.5, 0.6, 0.7 with STr M^0,2,4,6 = 0 (the step Richard approved)
  variant  M4ln : PV 0.4-0.7 with STr M^0,2,4 = 0 and STr M^4 ln M^2 = 0 (continuum cosmological term)
  variant  both : PV 0.4-0.8 with all five conditions
Plan: spec/EX-GC119_plan.md. CVM, our construction.
  python src/exgc119.py run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc117 as H, exgc118 as P
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC119'
NEWM = (0.7, 0.8)
COND = dict(c0=lambda m: m ** 0, c2=lambda m: m ** 2, c4=lambda m: m ** 4, c4l=lambda m: m ** 4 * np.log(m ** 2), c6=lambda m: m ** 6)
DESIGNS = dict(M6=((0.4, 0.5, 0.6, 0.7), ('c0', 'c2', 'c4', 'c6')), M4ln=((0.4, 0.5, 0.6, 0.7), ('c0', 'c2', 'c4', 'c4l')),
               both=((0.4, 0.5, 0.6, 0.7, 0.8), ('c0', 'c2', 'c4', 'c4l', 'c6')))


def weights(design):
    M, cs = DESIGNS[design]; A = np.array([[COND[c](m) for m in M] for c in cs]); b = -np.array([sum(COND[c](f) for f in P.PHYS) for c in cs])
    return [(m, 1.0) for m in P.PHYS] + list(zip(M, np.linalg.solve(A, b)))


def jobs():
    J = []
    for m in NEWM:
        J += [('uni', m, 20, 0.0, k) for k in ('xx', 'xxyy', 'xy')] + [('tim', m, 20, P.QL, k) for k in ('xx', 'xxyy', 'xy')]
        J += [('spa', m, 20, P.QL, f'{d}_{t}') for d, t in P.SPATIAL] + [('lapse', m, 20, P.QL, 'x'), ('lapse', m, 20, 0.0, 'uni')]
        J += [('tim', m, 20, round(x * P.MU, 12), 'xy') for x in P.QM if abs(x * P.MU - P.QL) > 1e-12]
        J += [('bil', m, 16, H.QB, 'g'), ('bil', m, 16, 0.0, 'g')]
    return J


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / P.name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap(P.job, todo):
            j = (r['kind'], r['m'], r['L'], r['Q'], r['label']); (REC / P.name(j)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(P.name(j), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
