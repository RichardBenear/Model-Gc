"""EX-GC155 driver: the CVM construction on a regular lattice (src/exgc155.py), exact ln det by Bloch blocks.
Part A: cubic box 8 (spacing 1), regular vs the EX-GC153 Poisson points, mass ladder s = 1/4, 1/2, 1 and the uniform
        squeeze.
Part S: spacing sweep.  Physical box 8 (ripple direction) x 4^3 (transverse), physical masses 0.3-1.2, spacing a = 1,
        1/2, 1/4 (lattice box 8x4^3, 16x8^3, 32x16^3; lattice masses x a).
Part W: wavelength sweep.  Spacing 1, masses 0.3-1.2, transverse 8, ripple-direction length 8, 16, 32, 64.
Every config: channels cos1, sin1, cos2, sin2 (n = 1, 2) at eps = +-0.01 plus flat; masses +m and -m (paired).
Plan: spec/EX-GC155_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=3; python src/exgc155_run.py run          (resumable per task)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy
OUT = Path(os.environ.get('GC155_OUT', ROOT / 'results/EX-GC155')); DL = 0.01; d = 4
BASE = [0.3, 0.6, 0.9, 1.2]
LADDER = [0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2]
# config: name -> (L along x2, transverse Lt, |masses| in lattice units, extra channels)
CONF = {'A8': (8, 8, LADDER, ('uni',))}
for a, (L, Lt) in {1: (8, 4), 2: (16, 8), 4: (32, 16)}.items(): CONF[f'S{a}'] = (L, Lt, [m / a for m in BASE], ())
for L in (16, 32, 64): CONF[f'W{L}'] = (L, 8, BASE, ())
STOP_H = float(os.environ.get('GC155_STOP_H', 80.0))
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def mets(L):
    import exgc137b as B, exgc147_dev4 as D4
    M = {'flat': lambda e: B.Metric('flat', L=float(L), d=d), 'cos1': lambda e: B.Metric('tt1', eps=e, n=1, L=float(L), d=d),
         'sin1': lambda e: D4.Shifted(e, 1, L), 'cos2': lambda e: B.Metric('tt1', eps=e, n=2, L=float(L), d=d),
         'sin2': lambda e: D4.Shifted(e, 2, L), 'uni': lambda e: D4.uniform(e)}
    return M


def builds(name):
    L, Lt, ms, extra = CONF[name]; out = [('flat', 0.0)]
    for ch in ('cos1', 'sin1', 'cos2', 'sin2') + extra: out += [(ch, DL), (ch, -DL)]
    return out


def combi_path(name): return OUT / 'partial' / f'combi_{name}.pkl'


def combi(name):
    import exgc155 as R
    L, Lt, ms, extra = CONF[name]; p = combi_path(name)
    if p.exists(): return name, 0.0
    t0 = time.process_time(); X = R.supercell(L); cb = R.F.Combi(X, mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    p.parent.mkdir(parents=True, exist_ok=True); tmp = p.with_suffix('.tmp'); tmp.write_bytes(pickle.dumps((X, cb))); tmp.replace(p)
    return name, time.process_time() - t0


def rec_path(name, ch, e): return OUT / 'records' / f'{name}_{ch}_{"p" if e > 0 else "m" if e < 0 else "0"}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def task(a):
    name, ch, e = a; t0 = time.process_time()
    try:
        if used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc155 as R
        L, Lt, ms, extra = CONF[name]; X, cb = pickle.loads(combi_path(name).read_bytes())
        g = R.F.Geo(cb, X, mets(L)[ch](e)); vals = {}
        for m in ms:
            for sgn in (1, -1): vals[str(sgn * m)] = R.logdet_box(g, sgn * m, Lt)
        r = dict(task=list(a), L=L, Lt=Lt, logdet=vals, nrisky=int(g.nrisky), onesided=int(g.onesided), incomplete=int(g.incomplete),
                 cpu_s=time.process_time() - t0, meta=META())
        p = rec_path(name, ch, e); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n'); return r
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(task=list(a), error=repr(ex), cpu_s=time.process_time() - t0)


def log(r):
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(task=r['task'], cpu_s=r['cpu_s'], error=r.get('error', ''), time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['task'], r.get('error', 'ok'), 'cpu %.2f h' % (r['cpu_s'] / 3600), flush=True)


def run(names=None):
    names = names or list(CONF); W = int(os.environ.get('MODELG_WORKERS', 3)); OUT.mkdir(parents=True, exist_ok=True)
    print('configs', names, 'workers', W, 'stop', STOP_H, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for name, c in pool.imap_unordered(combi, names):
            if c: log(dict(task=[name, 'combi', 0.0], cpu_s=c))
        todo = [(n, ch, e) for n in names for ch, e in builds(n) if not rec_path(n, ch, e).exists()]
        todo.sort(key=lambda t: -CONF[t[0]][0] * (CONF[t[0]][1] // 4) ** 3)          # biggest first
        for r in pool.imap_unordered(task, todo): log(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(sys.argv[2].split(',') if len(sys.argv) > 2 else None)
