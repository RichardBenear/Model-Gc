"""EX-GC112 (exploratory): q -> 0 limit of the balanced vacuum's stiffnesses (spectrum A), to test whether GC111's
one-G plateau (0.245) is a finite-momentum secant effect. Engine exgc108.respEw unchanged (a = 0.9).
One record per (flavour mass, L, q, kind); kinds: uni (q = 0: invariants + lapse), tim (q along t: invariants),
lapse (q along x), spa (three GC109 spatial channels). Plan: spec/EX-GC112_plan.md.
Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc112.py run [stop_h]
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
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC112'
A_MAP = 0.9; SPEC_A = ((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2))


def ms(mu):
    return [f * mu for f, _ in SPEC_A]


def jobs():
    J = []
    J += [(m, 28, q, k) for q in (0.005, 0.0025) for m in ms(0.05) for k in ('tim', 'lapse')]
    J += [(m, 28, 0.005, 'spa') for m in ms(0.05)]
    J += [(m, 24, 0.0025, k) for m in ms(0.05) for k in ('tim', 'lapse')]
    J += [(m, 20, 0.0, 'uni') for m in ms(0.1)]
    J += [(m, 20, q, k) for q in (0.02, 0.01, 0.005) for m in ms(0.1) for k in ('tim', 'lapse')]
    return J


def job(args):
    m, L, q, kind = args; t0 = time.process_time(); R = lambda qq, e: Z.respEw('W', m, L, qq, e, A_MAP)
    if kind == 'uni': out = dict(inv={k: R(np.zeros(4), v) for k, v in X.INV.items()}, lapse=R(np.zeros(4), Z.LAPSE))
    elif kind == 'tim': out = dict(inv={k: R(np.array([0, 0, 0, q]), v) for k, v in X.INV.items()})
    elif kind == 'lapse': out = dict(lapse=R([q, 0, 0, 0], Z.LAPSE))
    else:
        out = {}
        for dn, tk in Z.SPATIAL:
            n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n); out[f'{dn}_{tk}'] = R([*(q * n), 0], X.tt_basis(X.DIRS[dn], 4)[tk])
    return dict(m=m, L=L, a=A_MAP, q=q, kind=kind, **out, cpu_s=time.process_time() - t0, meta=Z.meta())


def name(m, L, q, kind):
    return f"m{m:.6f}_L{L}_q{q:g}_{kind}.json"


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(*j)).exists()]          # priority order kept
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name(r['m'], r['L'], r['q'], r['kind'])).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r['m'], r['L'], r['q'], r['kind']), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
