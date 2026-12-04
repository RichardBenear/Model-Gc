"""EX-GC107 (exploratory): does cancelling the counted vacuum's uniform tensor response (its vacuum energy) make the 4D
Whitney tensor sector independent of how the metric is placed inside a cell?
Euclidean 4D Dirac-Kahler sea, rule W (GC106 engine). Two metric placements: centre-sampled (GC106) and smoothly varying
inside each cell (Codex pilot, exact Gauss integration against Whitney basis products). Flavours with masses
m = 0.5 (physical) and regulators 1.0, 1.5, 2.0, 2.5; Pauli-Villars-type combinations W_c = sum_i c_i W(m_i), c_0 = 1,
with c fixed so the uniform (q = 0) TT response vanishes. Secants [Pi(q) - Pi(0)]/q^2 at matched |q| = 0.02 in time and
space (pilot protocol). Plan: spec/EX-GC107_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc107.py dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y
import exgc106_varying_metric_pilot as P
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC107'
MASSES = (0.5, 1.0, 1.5, 2.0, 2.5); Q = 0.02
CHANNELS = (('111', 'x'), ('110', 'p'), ('110', 'x'), ('100', 'p'), ('100', 'x'))
ORIG = Y.Bgen; SMOOTH = P.cell_builder(Y, True)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def ev(vertex, m, L, q, e):
    Y.Bgen = vertex
    try:
        r = Y.respE('W', 4, m, L, np.asarray(q, float), [X.tolist(e)])
    finally:
        Y.Bgen = ORIG
    return {k: r[k][0][0] for k in ('Pi', 'contact', 'pair')}


def job(args):
    kind, m, L, a, b = args; t0 = time.process_time()
    if kind == 'inv':
        out = dict(Pi=ev(ORIG, m, L, np.zeros(4), X.INV[a]))
    else:
        dn, tk = a, b; e = X.tt_basis(X.DIRS[dn], 4)[tk]; n = np.array(X.DIRS[dn], float); n /= np.linalg.norm(n)
        out = dict(uniform=ev(ORIG, m, L, np.zeros(4), e))
        for sch, v in (('centre', ORIG), ('smooth', SMOOTH)):
            out[sch] = dict(temporal=ev(v, m, L, [0, 0, 0, Q], e), spatial=ev(v, m, L, [*(Q * n), 0], e))
    return dict(kind=kind, m=m, L=L, a=a, b=b, q=Q, **out, cpu_s=time.process_time() - t0, meta=meta())


def name(r):
    return f"{r['kind']}_m{r['m']:g}_L{r['L']}_{r['a']}_{r['b']}.json"


def jobs():
    J = [('inv', m, 12, k, '-') for m in MASSES for k in X.INV]
    J += [('ch', m, 12, dn, tk) for m in MASSES for dn, tk in CHANNELS]
    J += [('inv', m, 16, k, '-') for m in (0.5, 1.0, 2.0) for k in X.INV] + [('ch', m, 16, '111', 'x') for m in (0.5, 1.0, 2.0)]
    return J


def run(stop_h=0.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [a for a in jobs() if not (REC / name(dict(kind=a[0], m=a[1], L=a[2], a=a[3], b=a[4]))).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap(job, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


def dev():
    """Development check: reproduce the pilot's [111] x rows (m = 0.5, 12^4, q = 0.02) for both placements."""
    r = job(('ch', 0.5, 12, '111', 'x')); U = r['uniform']['Pi']
    for sch in ('centre', 'smooth'):
        T = (r[sch]['temporal']['Pi'] - U) / Q ** 2; S = (r[sch]['spatial']['Pi'] - U) / Q ** 2; print(sch, T, S, np.sqrt(S / T))
    print('cpu', r['cpu_s'])


if __name__ == '__main__':
    {'dev': dev, 'run': run}[sys.argv[1]]()
