"""EX-GC157 driver: spacing sweep a = 1/2, 1/4, 1/8, 1/16 on the HALF physical box 4 (x2) x 2^3 (transverse),
physical masses 0.3-1.2 (+m and -m).  Lattice boxes (L x Lt^3) 8x4^3, 16x8^3, 32x16^3, 64x32^3; lattice masses
0.3a-1.2a.  Same construction and engine as EX-GC155/156 (src/exgc155.py).  The supercells (4, 4, L, 4) and their
builds are those of EX-GC155/156 (L = 8, 16, 32, 64); saved combinatorics are reused if present.  Bloch phases are
halved by the exact theta -> -theta symmetry (EX-GC156) except at Lt = 4 (one phase, its own partner).  Records
keep every block's ln det, so the scorer takes the second difference block by block (removes the ~1e-4 summation
round-off seen in EX-GC156, where totals of ~1.5e6 were differenced).
Plan: spec/EX-GC157_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=7; python src/exgc157_run.py run          (resumable per task)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, platform, math
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155_run as X, exgc156_run as S6
OUT = Path(os.environ.get('GC157_OUT', ROOT / 'results/EX-GC157')); DL = X.DL
CONF = {f'B{n}': (4 * n, 2 * n, [m / n for m in X.BASE], c) for n, c in ((2, 1), (4, 1), (8, 2), (16, 7))}   # L, Lt, masses, chunks
REUSE = {8: ['EX-GC155/partial/combi_S1.pkl', 'EX-GC155/partial/combi_A8.pkl'], 16: ['EX-GC155/partial/combi_S2.pkl', 'EX-GC155/partial/combi_W16.pkl'],
         32: ['EX-GC155/partial/combi_S4.pkl', 'EX-GC155/partial/combi_W32.pkl'], 64: ['EX-GC156/partial/combi_S8.pkl', 'EX-GC155/partial/combi_W64.pkl']}
STOP_H = float(os.environ.get('GC157_STOP_H', 60.0))
BUILDS = S6.BUILDS


def blocks(Lt):
    import exgc155 as R
    return [(th, 1.0) for th in R.thetas(Lt)] if Lt // 4 == 1 else [(th, 2.0) for th in S6.half_thetas(Lt)]


def combi_path(name): return OUT / 'partial' / f'combi_{name}.pkl'


def combi(name):
    import exgc155 as R
    L = CONF[name][0]; p = combi_path(name)
    if p.exists(): return name, 0.0
    p.parent.mkdir(parents=True, exist_ok=True)
    for q in REUSE[L]:
        if (ROOT / 'results' / q).exists(): p.write_bytes((ROOT / 'results' / q).read_bytes()); return name, 0.0
    t0 = time.process_time(); Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    tmp = p.with_suffix('.tmp'); tmp.write_bytes(pickle.dumps((Xp, cb))); tmp.replace(p); return name, time.process_time() - t0


def rec_path(name, ch, e, k): return OUT / 'records' / f'{name}_{ch}_{"p" if e > 0 else "m" if e < 0 else "0"}_c{k}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def task(a):
    name, ch, e, k = a; t0 = time.process_time()
    try:
        if used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc155 as R
        L, Lt, ms, nch = CONF[name]; Xp, cb = pickle.loads(combi_path(name).read_bytes()); g = R.F.Geo(cb, Xp, X.mets(L)[ch](e))
        bl = blocks(Lt)[k::nch]; vals = {}; per = {}
        for m in ms:
            for sgn in (1, -1):
                v = []
                for th, w in bl: R.set_bloch(g, th); v.append(R.logdet(g.operator(sgn * m)))
                key = str(round(sgn * m, 6)); per[key] = v; vals[key] = math.fsum(w * x for (_, w), x in zip(bl, v))
        r = dict(task=list(a), L=L, Lt=Lt, nblocks=sum(w for _, w in bl), chunks=nch, logdet=vals, block_logdet=per, block_weight=[w for _, w in bl], nrisky=int(g.nrisky),
                 onesided=int(g.onesided), incomplete=int(g.incomplete), cpu_s=time.process_time() - t0, meta=X.META())
        p = rec_path(name, ch, e, k); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n'); return r
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(task=list(a), error=repr(ex), cpu_s=time.process_time() - t0)


def log(r):
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(task=r['task'], cpu_s=r['cpu_s'], error=r.get('error', ''), time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['task'], r.get('error', 'ok'), 'cpu %.2f h' % (r['cpu_s'] / 3600), flush=True)


def run(names=None):
    names = names or list(CONF); W = int(os.environ.get('MODELG_WORKERS', 7)); OUT.mkdir(parents=True, exist_ok=True)
    print('EX-GC157 configs', names, 'workers', W, 'stop', STOP_H, platform.platform(), flush=True)
    for n in names:
        _, c = combi(n)
        if c: log(dict(task=[n, 'combi', 0.0, 0], cpu_s=c))
    todo = [(n, ch, e, k) for n in names for k in range(CONF[n][3]) for ch, e in BUILDS if not rec_path(n, ch, e, k).exists()]
    todo.sort(key=lambda t: -CONF[t[0]][0])                                      # biggest first
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(task, todo): log(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(sys.argv[2].split(',') if len(sys.argv) > 2 else None)
