"""EX-GC113 grid-check addendum (PI approved 0.6 core-h, 2026-12-05 17:07 UTC): spectrum C at mu = 0.1, L = 24,
uniform + temporal invariants and all three vector gauge modes at |q| = 0.01. Completes the registered S1(e) and
extends it to the mixed time-space modes. Same engine and records format as exgc113.py.
Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc113b.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc113 as E
REC = E.OUT / 'records'


def todo():
    J = []
    for m in E.ms('C', 0.1):
        p = REC / E.name(m, 24, 'grid', 0.01); have = json.loads(p.read_text()) if p.exists() else {}
        need = [g for g in E.VECTOR if g not in have.get('gauge', {})]
        if need or 'uni' not in have: J.append((m, tuple(need)))
    return J


def job(a):
    m, need = a; t0 = time.process_time(); q = 0.01; R = lambda qq, e: Z.respEw('W', m, 24, qq, e, E.A_MAP)
    p = REC / E.name(m, 24, 'grid', 0.01); r = json.loads(p.read_text()) if p.exists() else dict(m=m, L=24, a=E.A_MAP, kind='grid', q=q, cpu_s=0.0, meta=Z.meta())
    if 'uni' not in r: r['uni'] = {k: R(np.zeros(4), v) for k, v in X.INV.items()}
    if 'tim' not in r: r['tim'] = {k: R(np.array([0, 0, 0, q]), v) for k, v in X.INV.items()}
    r.setdefault('gauge', {})
    for g in need: r['gauge'][g] = R(q * np.asarray(E.GAUGE[g][0]), E.gauge_tensor(*E.GAUGE[g], q))
    dt = time.process_time() - t0; r['cpu_s'] += dt; r['cpu_addendum_s'] = r.get('cpu_addendum_s', 0) + dt; return p, r, dt


if __name__ == '__main__':
    J = todo(); print('todo', J, flush=True); used = 0.0
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for p, r, dt in pool.imap_unordered(job, J):
            p.write_text(json.dumps(r) + '\n'); used += dt / 3600; print(p.name, 'cpu %.0f used %.3f' % (dt, used), flush=True)
            if used > 0.6: print('STOP: addendum cap reached', flush=True); pool.terminate(); break
