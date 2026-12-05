"""EX-GC118 (exploratory): Pauli-Villars-regulated spinor-coupled counted fermions. Physical fermions mu, 2mu, 3mu
(weight +1, spinor coupling D_Hodge + V_R, GC116) plus three heavy spinor-coupled PV fields with weights fixed by
STr 1 = STr M^2 = STr M^4 = 0 over the whole (all spinor-coupled) set; no Hodge bosons. Set A: M = 0.4, 0.5, 0.6;
set B = 1.5 x A. Engines: exgc116.resp, exgc117.respB. Plan: spec/EX-GC118_plan.md. CVM, our construction.
  python src/exgc118.py run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc116 as G, exgc117 as H
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC118'
MU = 0.1; PHYS = (0.1, 0.2, 0.3); SETS = dict(A=(0.4, 0.5, 0.6), B=(0.6, 0.75, 0.9)); QL = 0.01
QM = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5); SPATIAL = (('111', 'x'), ('110', 'p'), ('110', 'x'))
GI = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15]          # 10 basis, gauge xi_t (10) and xi_y (12), TT pair


def weights(Ms):
    A = np.array([[m ** (2 * k) for m in Ms] for k in range(3)]); rhs = -np.array([sum(f ** (2 * k) for f in PHYS) for k in range(3)])
    return [(m, 1.0) for m in PHYS] + list(zip(Ms, np.linalg.solve(A, rhs)))


def jobs():
    J = []
    for m in SETS['A']:
        J += [('uni', m, 20, 0.0, k) for k in ('xx', 'xxyy', 'xy')] + [('tim', m, 20, QL, k) for k in ('xx', 'xxyy', 'xy')]
        J += [('spa', m, 20, QL, f'{d}_{t}') for d, t in SPATIAL] + [('lapse', m, 20, QL, 'x'), ('lapse', m, 20, 0.0, 'uni')]
        J += [('tim', m, 20, round(x * MU, 12), 'xy') for x in QM if abs(x * MU - QL) > 1e-12]
    for m in SETS['B']:
        J += [('uni', m, 20, 0.0, k) for k in ('xx', 'xxyy')] + [('tim', m, 20, QL, k) for k in ('xx', 'xxyy')]
        J += [('lapse', m, 20, QL, 'x'), ('lapse', m, 20, 0.0, 'uni')]
    for m in (*PHYS, *SETS['A']):
        J += [('bil', m, 16, H.QB, 'g'), ('bil', m, 16, 0.0, 'g')]
    return J


def name(j):
    kind, m, L, Q, lab = j; return f"{kind}_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}.json"


def job(j):
    kind, m, L, Q, lab = j; t0 = time.process_time(); out = {}
    if kind in ('uni', 'tim'): out['resp'] = G.resp(m, L, [0, 0, 0, Q], X.INV[lab])
    elif kind == 'spa':
        d, t = lab.split('_'); n = np.array(X.DIRS[d], float); n /= np.linalg.norm(n); out['resp'] = G.resp(m, L, [*(Q * n), 0], X.tt_basis(X.DIRS[d], 4)[t])
    elif kind == 'lapse': out['resp'] = G.resp(m, L, [Q, 0, 0, 0], H.LAPSE)
    else:
        T = [H.tensors()[i] for i in GI]; pairs = [(i, 10) for i in range(10)] + [(i, 11) for i in range(10)] + [(10, 10), (11, 11), (12, 12), (13, 13)]
        P = H.respB(m, L, Q * np.array(H.QHAT), T, pairs=pairs); out = dict(P_re=P.real.tolist(), P_im_max=float(np.abs(P.imag).max()), pairs=pairs, GI=GI)
    return dict(kind=kind, m=m, L=L, Q=Q, label=lab, spin=True, a=G.A_MAP, **out, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap(job, todo):
            j = (r['kind'], r['m'], r['L'], r['Q'], r['label']); (REC / name(j)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(j), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
