"""EX-GC132 Stage A (exploratory): the CVM's dynamic (O(p^2), all-component) kernel in the x-t plane.
Engine exgc117.respB (Whitney, mapped grid a 0.9) with GC126's consistent spinor vertex (exgc126.VRp), 8 tensors
(scalar tt, tx, xx, (yy+zz)/sqrt2; vector ty, xy; TT (yy-zz)/sqrt2, yz), 15 block pairs (other blocks vanish or copy by
the exact y, z reflections and y <-> z). Design GC118 A x s. Uniform term from three invariant jobs (s = 1, L 20/24)
or GC124's L 28 records (s = 1/2). Plan: spec/EX-GC132_plan.md (forecasts frozen f8adfed). CVM, our construction.
  python src/exgc132.py run 1|2 [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc116 as G, exgc117 as H, exgc126 as P
G.VR = P.VRp                                                     # GC126 consistent vertex everywhere in this study
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC132'; REC = Path(os.environ.get('GC132_REC', OUT / 'records'))
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6); MU1 = 0.1; S2 = np.sqrt(0.5)


def E(i, j):
    e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; return e / np.linalg.norm(e)


TX, TY, TZ, TT = 0, 1, 2, 3
ES = [E(TT, TT), E(TX, TT), E(TX, TX), (E(TY, TY) + E(TZ, TZ)) * S2, E(TY, TT), E(TX, TY), (E(TY, TY) - E(TZ, TZ)) * S2, E(TY, TZ)]
NAMES = ['tt', 'tx', 'xx', 's', 'ty', 'xy', 'p', 'c']
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)] + [(4, 4), (4, 5), (5, 5), (6, 6), (7, 7)]


def r12(x): return round(float(x), 12)


def mom(kind, q):
    return dict(ax=[0, 0, 0, q], ax2=[0, 0, 0, 2 * q], dg=[q * S2, 0, 0, q * S2], axx=[q, 0, 0, 0], unid=[0, 0, 0, 0])[kind]


def jobs(phase):
    J = []
    if phase == 1:
        s = 1.0
        for m0 in BASE:
            m = r12(m0 * s); q = r12(0.1 * MU1 * s)
            J += [('ax', m, 20, q, 'B'), ('dg', m, 20, q, 'B'), ('ax2', m, 20, q, 'B')]
            J += [('uni', m, 20, 0.0, k) for k in ('xx', 'xxyy', 'xy')]
            J += [('ax', m, 24, q, 'B')] + [('uni', m, 24, 0.0, k) for k in ('xx', 'xxyy', 'xy')]
        J += [('axx', 0.1, 20, 0.01, 'B'), ('unid', 0.1, 20, 0.0, 'B')]          # G1a, G1b
    else:
        s = 0.5
        for m0 in BASE:
            m = r12(m0 * s); q = r12(0.1 * MU1 * s); J += [('ax', m, 28, q, 'B'), ('dg', m, 28, q, 'B')]
    return J


def name(j):
    kind, m, L, q, lab = j; return f"{kind}_m{m:.6f}_L{L}_q{q:.6f}_{lab}.json"


def job(j):
    kind, m, L, q, lab = j; t0 = time.process_time()
    if kind == 'uni': res = dict(Pi=G.resp(m, L, [0, 0, 0, 0], X.INV[lab])['Pi'])
    else:
        Pm = H.respB(m, L, mom(kind, q), ES, pairs=PAIRS)
        res = dict(P=np.real(Pm).tolist(), imag=float(np.abs(np.imag(Pm)).max()))
    return dict(kind=kind, m=m, L=L, q=q, label=lab, resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(phase, stop_h):
    REC.mkdir(parents=True, exist_ok=True); J = jobs(phase); names = {name(j) for j in J}
    todo = [j for j in J if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600     # whole study
    todo.sort(key=lambda j: -(j[2] ** 4) * (1 if j[0] == 'uni' else 8))              # big jobs first
    print('phase', phase, 'todo', len(todo), 'used (study) %.3f' % used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(job, todo):
            j = (res['kind'], res['m'], res['L'], res['q'], res['label']); (REC / name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('IN-RUN STOP', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 7.6)
