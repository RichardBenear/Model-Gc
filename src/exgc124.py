"""EX-GC124 (exploratory): (A) does GC118's raw lattice graviton mass scale away as all masses shrink relative to the
lattice (same PV weights, masses x s)? (B) Lorentzian ghost check on the spinor + PV design at s = 1: Euclidean-time
spectral-weight sign per flavour (Hodge control) and both TT polarisations at nonzero spatial momentum.
Engine: exgc116.resp (Whitney, mapped grid a = 0.9, V_R spinor term; spin=False = Hodge control).
Plan: spec/EX-GC124_plan.md (committed before this driver). CVM, our construction.
  python src/exgc124.py run A|B [stop_h]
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
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC124'
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)          # GC118 A (6) + 0.7 for the GC119 4-PV variants
S_HALF = 0.5; S_RT = round(np.sqrt(0.5), 12)
NQ = 64; KB = 0.05; QB3 = (0.0, 0.35, 0.75, 1.0, 1.5); MU1 = 0.1
EP = np.diag([1.0, -1, 0, 0]) / np.sqrt(2)          # + polarisation for momentum along t


def r(x): return round(float(x), 12)


def jobsA():
    J = []
    for m0 in BASE:
        m = r(m0 * S_HALF); q = r(0.1 * MU1 * S_HALF)
        J += [('uni', m, 28, 0.0, k) for k in ('xx', 'xxyy', 'xy')] + [('lapse', m, 28, 0.0, 'uni')]
        J += [('tim', m, 28, q, k) for k in ('xx', 'xxyy', 'xy')] + [('lapse', m, 28, q, 'x'), ('spa', m, 28, q, '111_x')]
    for m0 in BASE:
        m = r(m0 * S_HALF); q = r(0.1 * MU1 * S_HALF); J += [('uni', m, 32, 0.0, 'xy'), ('tim', m, 32, q, 'xy')]
    for m0 in BASE:
        m = r(m0 * S_RT); q = r(0.1 * MU1 * S_RT); J += [('uni', m, 24, 0.0, 'xy'), ('tim', m, 24, q, 'xy')]
    return J


def jobsB():
    J = []
    series = [(0.1, 'xy', 1), (0.1, 'p', 1), (0.2, 'xy', 1), (0.3, 'xy', 1), (0.1, 'xy', 0)]
    for m, pol, sp in series:
        J += [('ct', m, 20, r(2 * np.pi * n / NQ), f'{pol}_s{sp}') for n in range(NQ // 2 + 1)]
    J += [('ct', 0.1, 24, r(2 * np.pi * n / NQ), 'xy_s1') for n in (2, 6, 12, 20, 32)]
    for m in BASE[:6]:
        for d in ('100', '111'):
            for pol in ('p', 'x'):
                J += [('b3', m, 20, r(x * MU1), f'{d}_{pol}') for x in QB3] + [('b3u', m, 20, 0.0, f'{d}_{pol}')]
    return J


def name(j):
    kind, m, L, Q, lab = j; return f"{kind}_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}.json"


def job(j):
    kind, m, L, Q, lab = j; t0 = time.process_time(); spin = True
    if kind in ('uni', 'tim'): res = G.resp(m, L, [0, 0, 0, Q], X.INV[lab])
    elif kind == 'lapse': res = G.resp(m, L, [Q, 0, 0, 0], H.LAPSE)
    elif kind == 'spa':
        d, t = lab.split('_'); n = np.array(X.DIRS[d], float); n /= np.linalg.norm(n); res = G.resp(m, L, [*(Q * n), 0], X.tt_basis(X.DIRS[d], 4)[t])
    elif kind == 'ct':
        pol, sp = lab.split('_'); spin = sp == 's1'; res = G.resp(m, L, [0, 0, 0, Q], X.INV['xy'] if pol == 'xy' else EP, spin=spin)
    else:                                                              # b3: momentum (KB n, Q); b3u: uniform same tensor
        d, t = lab.split('_'); n = np.array(X.DIRS[d], float); n /= np.linalg.norm(n); e = X.tt_basis(X.DIRS[d], 4)[t]
        res = G.resp(m, L, [0, 0, 0, 0] if kind == 'b3u' else [*(KB * n), Q], e)
    return dict(kind=kind, m=m, L=L, Q=Q, label=lab, spin=spin, a=G.A_MAP, resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(part, stop_h=3.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    J = jobsA() if part == 'A' else jobsB(); names = {name(j) for j in J}
    todo = [j for j in J if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json') if p.name in names) / 3600
    print(part, 'todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(job, todo):
            j = (res['kind'], res['m'], res['L'], res['Q'], res['label']); (REC / name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 3.8)
