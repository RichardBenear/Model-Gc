"""EX-GC202 production driver (cloud).  Box 6 x 6 x 16 x 6, one field of mass 0.6 at Wilson strength 1 and 0.5, shear and size ripples at n = 1, 2, 3 (cos and sin)
plus uniform shear.  One JSON per network.  MODELG_WORKERS=4 python src/exgc202_run.py <stop in core-h> <reserve per running job, core-h>"""
import json, os, platform, sys, time
from multiprocessing import Pool
from exgc202 import Path, np, sample
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC202'; BOX = [6, 6, 16, 6]; COMBOS = [(.6, 1.), (.6, .5)]; NS = 12


def job(s):
    t0 = time.process_time(); r = sample(BOX, int(np.random.SeedSequence([20261226, 202, s]).generate_state(1)[0]), COMBOS, log=lambda *a: print(s, *a, flush=True))
    r.update(s=s, cpu_s=time.process_time() - t0, meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)); return r


if __name__ == '__main__':
    stop, res = float(sys.argv[1]), float(sys.argv[2]); W = int(os.environ.get('MODELG_WORKERS', 4)); (OUT / 'records').mkdir(parents=True, exist_ok=True)
    f = lambda s: OUT / 'records' / f's{s:02d}.json'; todo = [s for s in range(NS) if not f(s).exists()]; used = sum(json.loads(f(s).read_text())['cpu_s'] for s in range(NS) if f(s).exists()) / 3600
    with Pool(W, maxtasksperchild=1) as p:
        run = []                                                     # start a job only if every running job plus this one still fits under the stop
        while todo or run:
            while todo and len(run) < W and used + (len(run) + 1) * res <= stop: s = todo.pop(0); run.append(p.apply_async(job, (s,)))
            if not run: break
            time.sleep(1)
            for q in [q for q in run if q.ready()]: r = q.get(); f(r['s']).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600; run.remove(q); print('done', r['s'], 'used %.3f core-h' % used, flush=True)
