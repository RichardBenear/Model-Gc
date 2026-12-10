"""EX-GC135 Stage A driver (exploratory): real-frequency CVM kernel on complex-Q circles around the light cone.
Engine exgc135.respBc (GC132's 8 tensors / 15 pairs, GC126 vertex). Plan: spec/EX-GC135_plan.md (forecasts frozen
61f1340). CVM, our construction.
  python src/exgc135_run.py run gates|prod [stop_h]   (resumable per record)
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc116 as G, exgc126 as P, exgc132 as K, exgc135 as C
G.VR = P.VRp
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC135'; REC = Path(os.environ.get('GC135_REC', OUT / 'records'))
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6); MU = 0.1; RF = 0.35; M = 8; JS = (0, 1, 4, 5)
ES = K.ES; PAIRS = K.PAIRS


def theta(j): return 2 * np.pi * (j + 0.5) / M


def qpoint(k, j):
    """Circle point j around Q0 = -ik (real frequency omega = k), radius RF k; momentum (k, 0, 0, Q)."""
    Q = -1j * k + RF * k * np.exp(1j * theta(j)); return [k, 0, 0, Q]


def jobs():
    J = [('g1a', 0.1, 20, 0.01, 0), ('g1b', 0.1, 16, MU, 2), ('g1c', 0.3, 8, 0.0, 0)]
    J += [('uni', m, 16, 0.0, i) for m in BASE for i in range(3)]
    for k, L in ((MU, 20), (MU, 16), (0.5 * MU, 16)):
        J += [('c', m, L, k, j) for m in BASE for j in JS]
    return J


def name(j):
    kind, m, L, k, jj = j; return f"{kind}_m{m:.6f}_L{L}_k{k:.6f}_j{jj}.json"


INV = ('xx', 'xxyy', 'xy')


def job(j):
    kind, m, L, k, jj = j; t0 = time.process_time(); out = {}
    if kind == 'uni': out = dict(inv=INV[jj], Pi=G.resp(m, L, [0, 0, 0, 0], X.INV[INV[jj]])['Pi'])
    elif kind == 'g1a':
        Pm = C.respBc(m, L, [0, 0, 0, k], ES, pairs=PAIRS, shift=False); out = dict(P_re=Pm.real.tolist(), P_im=Pm.imag.tolist())
    elif kind == 'g1c':
        th = 2 * np.pi * (np.arange(8) + 0.5) / 8; c0 = 0.07; rad = 0.03
        vals = [C.respBc(m, L, [0.05, 0, 0, c0 + rad * np.exp(1j * x)], ES, pairs=PAIRS) for x in th]
        cen = C.respBc(m, L, [0.05, 0, 0, c0], ES, pairs=PAIRS)
        out = dict(cauchy_rel=float(np.abs(np.mean(vals, 0) - cen).max() / np.abs(cen).max()))
    else:
        q = qpoint(k, jj); Pm = C.respBc(m, L, q, ES, pairs=PAIRS)
        out = dict(q_re=np.real(q).tolist(), q_im=np.imag(q).tolist(), P_re=Pm.real.tolist(), P_im=Pm.imag.tolist())
    return dict(kind=kind, m=m, L=L, k=k, j=jj, **out, cpu_s=time.process_time() - t0, meta=Z.meta())


def cost(j):
    kind, m, L, k, jj = j
    return {'uni': 0.05, 'g1c': 9}.get(kind, 1) * L ** 4


def run(stop_h, phase):
    REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    gates = [j for j in todo if j[0] != 'c']; prod = sorted([j for j in todo if j[0] == 'c'], key=lambda j: -cost(j))
    print('todo', len(todo), 'used %.3f' % used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for batch in ((gates,) if phase == 'gates' else (prod,)):
            for res in pool.imap_unordered(job, batch):
                j = (res['kind'], res['m'], res['L'], res['k'], res['j']); (REC / name(j)).write_text(json.dumps(res) + '\n')
                used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
                if used > stop_h: print('IN-RUN STOP', flush=True); pool.terminate(); return


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[3]) if len(sys.argv) > 3 else 8.6, sys.argv[2])
