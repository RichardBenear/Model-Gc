"""EX-GC230 (EXPLORATORY; CVM is our construction): EX-GC229 engine (holonomy and metric curvature in the Lichnerowicz doubler term) on a box twice as
long, 4 x 4 x 32 x 4, so the shear ripple reaches k^2 = (2 pi/32)^2 and Lz32 n=2 repeats Lz16 n=1.  python src/exgc230.py run <stop core-h> <reserve>"""
import os
os.environ.setdefault('GC202_DL', '3e-4')
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, platform, sys, time
from multiprocessing import Pool
import numpy as np
import exgc229 as E
OUT = E.Path(__file__).resolve().parents[1] / 'results/EX-GC230'; BOX = np.array([4., 4., 32., 4.])


def seed_of(s): return int(np.random.SeedSequence([20261228, 230, s]).generate_state(1)[0])


def job(s):
    r = E.network(seed_of(s), box=BOX); r.update(s=s, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


def run(stop, res, nmax=50):
    W = int(os.environ.get('MODELG_WORKERS', 2)); (OUT / 'records').mkdir(parents=True, exist_ok=True); f = lambda s: OUT / 'records' / f's{s:03d}.json'
    todo = [s for s in range(nmax) if not f(s).exists()]; used = sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('s*.json')) / 3600; go = []
    with Pool(W, maxtasksperchild=1) as p:
        while todo or go:
            while todo and len(go) < W and used + (len(go) + 1) * res <= stop: go.append(p.apply_async(job, (todo.pop(0),)))
            if not go: break
            time.sleep(5)
            for q in [q for q in go if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; go.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)


if __name__ == '__main__':
    run(float(sys.argv[2]), float(sys.argv[3]))
