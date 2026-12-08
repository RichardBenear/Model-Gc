"""EX-GC127 Stage 1 (exploratory): static scalar-sector response of the CVM spinor + PV vacuum (GC118 design A, all masses
x s = 1/2, L 28) at spatial momentum q = 0.1 mu along index 0 (time = index 3). Six responses per flavour: diagonals
tt, nn, perp (= (yy + zz)/sqrt2) and the three pair sums, for the 3x3 static scalar kernel. Uniform parts come from the
GC124 L 28 uniform-invariant records. Engine: exgc116.resp (Whitney, mapped grid a = 0.9, V_R spinor term).
Plan: spec/EX-GC127_plan.md (committed before this driver). CVM, our construction.
  python src/exgc127.py run [stop_h]      |  python src/exgc127.py dev   (one tt job at m 0.05, G1 precision check)
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc108 as Z, exgc116 as G
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC127'
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7); S = 0.5; MU = 0.1 * S; L = 28; Q = round(0.1 * MU, 12)   # same q as GC124 'tim'
E = dict(tt=np.diag([0, 0, 0, 1.0]), nn=np.diag([1.0, 0, 0, 0]), pp=np.diag([0, 1.0, 1.0, 0]) / np.sqrt(2))
LABELS = ('tt', 'nn', 'pp', 'tt+nn', 'tt+pp', 'nn+pp')


def emat(lab): return sum(E[k] for k in lab.split('+'))


def r(x): return round(float(x), 12)


def jobs(): return [(r(m0 * S), lab) for m0 in BASE for lab in LABELS]


def name(j): m, lab = j; return f"st_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}.json"


def job(j):
    m, lab = j; t0 = time.process_time(); res = G.resp(m, L, [Q, 0, 0, 0], emat(lab))
    return dict(kind='st', m=m, L=L, Q=Q, label=lab, spin=True, a=G.A_MAP, resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=2.3):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    J = jobs(); todo = [j for j in J if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    dev = OUT / 'dev'; used += sum(json.loads(p.read_text())['cpu_s'] for p in dev.glob('*.json')) / 3600 if dev.exists() else 0
    print('todo', len(todo), 'used (incl. dev)', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(job, todo):
            j = (res['m'], res['label']); (REC / name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 2.3)
    elif sys.argv[1] == 'dev':
        d = OUT / 'dev'; d.mkdir(parents=True, exist_ok=True); res = job((0.05, 'tt')); (d / 'dev_tt_m0.05.json').write_text(json.dumps(res) + '\n')
        ref = json.loads((ROOT / 'results/EX-GC124/records/tim_m0.050000_L28_Q0.005000_xx.json').read_text())['resp']['Pi']
        print('tt(q along x) =', repr(res['resp']['Pi']), ' GC124 tim xx =', repr(ref), ' diff', res['resp']['Pi'] - ref, 'cpu', res['cpu_s'])
