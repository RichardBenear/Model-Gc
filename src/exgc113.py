"""EX-GC113 (exploratory): vector gauge identity of the balanced counted vacuum, and spectrum C with
STr 1 = STr M^2 = STr M^4 = 0. Engine exgc108.respEw unchanged (Whitney, mapped grid a = 0.9, centre placement).
Records: one per (flavour mass, L, kind[, q]). Plan: spec/EX-GC113_plan.md.
Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc113.py run [stop_h]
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
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC113'
A_MAP = 0.9
SPEC = dict(A=((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2)),
            C=((1.0, +1), (2.0, +1), (3.0, +1), (np.sqrt(7 / 3), -2), (np.sqrt(28 / 3), -1)))
S2 = 1 / np.sqrt(2)
GAUGE = dict(ax_v=((1, 0, 0, 0), (0, 1, 0, 0)), ax_l=((1, 0, 0, 0), (1, 0, 0, 0)),
             mix_v1=((S2, 0, 0, S2), (0, 1, 0, 0)), mix_v2=((S2, 0, 0, S2), (S2, 0, 0, -S2)))
VECTOR = ('ax_v', 'mix_v1', 'mix_v2')


def gauge_tensor(qhat, xi, q):
    """Unit-norm cube-averaged symmetric gradient of a vertex displacement xi at momentum q * qhat."""
    k = q * np.asarray(qhat, float); xi = np.asarray(xi, float); s = 2 * np.sin(k / 2); c = np.cos(k / 2)
    C = np.array([np.prod(np.delete(c, mu)) for mu in range(4)]); a = s * C
    e = np.outer(a, xi) + np.outer(xi, a); return e / np.linalg.norm(e)


def ms(spec, mu):
    return [f * mu for f, _ in SPEC[spec]]


def jobs():
    J = []
    J += [(m, 20, 'all', 0.01) for m in ms('C', 0.1)]                                  # 1
    J += [(m, 20, 'gauge', 0.01) for m in ms('A', 0.1)]                                # 2
    J += [(m, 20, 'repro', 0.01) for m in (0.1, 0.3)]
    J += [(m, 16, 'all', 0.01) for m in ms('C', 0.2)]                                  # 3
    J += [(m, L, 'uni', 0.0) for L in (24, 28) for m in ms('C', 0.05)]                 # 4
    J += [(m, 24, 'grid', 0.01) for m in ms('C', 0.1)]                                 # 5
    J += [(m, 20, 'qs', 0.02) for m in ms('C', 0.1)]                                   # 6
    return J


def job(args):
    m, L, kind, q = args; t0 = time.process_time(); R = lambda qq, e: Z.respEw('W', m, L, qq, e, A_MAP); z = np.zeros(4); out = {}
    uni = lambda: {k: R(z, v) for k, v in X.INV.items()}
    tim = lambda: {k: R(np.array([0, 0, 0, q]), v) for k, v in X.INV.items()}
    gau = lambda names: {g: R(q * np.asarray(GAUGE[g][0]), gauge_tensor(*GAUGE[g], q)) for g in names}
    if kind in ('all', 'uni', 'grid', 'repro'): out['uni'] = uni()
    if kind == 'all':
        out['uni_direct'] = {g: R(z, gauge_tensor(*GAUGE[g], q)) for g in ('ax_v', 'mix_v2')}
        out['lapse'] = dict(uni=R(z, Z.LAPSE), x=R([q, 0, 0, 0], Z.LAPSE))
    if kind in ('all', 'grid', 'repro', 'qs'): out['tim'] = tim()
    if kind in ('all', 'gauge'): out['gauge'] = gau(GAUGE)
    if kind == 'grid': out['gauge'] = gau(('ax_v',))
    if kind == 'qs': out['gauge'] = gau(VECTOR)
    return dict(m=m, L=L, a=A_MAP, kind=kind, q=q, **out, cpu_s=time.process_time() - t0, meta=Z.meta())


def name(m, L, kind, q):
    return f"m{m:.6f}_L{L}_{kind}_q{q:g}.json"


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(*j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap(job, todo):                                                  # priority order kept
            (REC / name(r['m'], r['L'], r['kind'], r['q'])).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r['m'], r['L'], r['kind'], r['q']), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
