"""EX-GC158 driver: long-wave (k^2, Einstein-type) coefficient on a fine regular lattice.
Fine spacing (F): lattice masses 0.0375-0.15 (physical 0.3-1.2 at a = 1/8), transverse Lt = 16, ripple-direction
length L = 64, 128, 256.  Coarse spacing (C, refinement check): lattice masses 0.075-0.3 (a = 1/4), Lt = 8,
L = 32, 64, 128, 256 -- the same physical boxes 8, 16, 32 (and 64) x 2^3.  Masses +m and -m (paired).
Builds: flat and cos(n) at eps = +0.01, n = 1, 2.  On this lattice (period 4) with L a multiple of 32, the cos/sin
and +eps/-eps builds are exact lattice translates of each other (checked on EX-GC157 records to 5e-11), so
Pi(n) = 2 [ln det(cos n, +eps) - ln det(flat)] / eps^2 is exact second differencing.
Bloch phases halved by theta -> -theta (EX-GC156).  Records keep every block's ln det.  Combinatorics are built in the
main process (peak ~8 GB at L = 256), saved and reused (C and F share the supercell for each L).
Plan: spec/EX-GC158_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=3; python src/exgc158_run.py run          (resumable per task)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, platform, math
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155_run as X, exgc156_run as S6
OUT = Path(os.environ.get('GC158_OUT', ROOT / 'results/EX-GC158')); DL = X.DL
CONF = {}
for L, nch in ((64, 2), (128, 4), (256, 8)): CONF[f'F{L}'] = (L, 16, [m / 8 for m in X.BASE], nch)
for L in (32, 64, 128, 256): CONF[f'C{L}'] = (L, 8, [m / 4 for m in X.BASE], 1)
REUSE = {32: ['EX-GC155/partial/combi_S4.pkl', 'EX-GC155/partial/combi_W32.pkl', 'EX-GC157/partial/combi_B8.pkl'],
         64: ['EX-GC156/partial/combi_S8.pkl', 'EX-GC155/partial/combi_W64.pkl', 'EX-GC157/partial/combi_B16.pkl'], 128: [], 256: []}
STOP_H = float(os.environ.get('GC158_STOP_H', 45.0))
BUILDS = [('flat', 0.0), ('cos1', DL), ('cos2', DL)]


def blocks(Lt): return [(th, 2.0) for th in S6.half_thetas(Lt)]


def combi_path(L): return OUT / 'partial' / f'combi_L{L}.pkl'


def combi(L):
    import exgc155 as R
    p = combi_path(L)
    if p.exists(): return 0.0
    p.parent.mkdir(parents=True, exist_ok=True)
    for q in REUSE[L]:
        if (ROOT / 'results' / q).exists(): p.write_bytes((ROOT / 'results' / q).read_bytes()); return 0.0
    t0 = time.process_time(); Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    tmp = p.with_suffix('.tmp'); tmp.write_bytes(pickle.dumps((Xp, cb))); tmp.replace(p); return time.process_time() - t0


def rec_path(name, ch, k): return OUT / 'records' / f'{name}_{ch}_c{k}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def task(a):
    name, ch, e, k = a; t0 = time.process_time()
    try:
        if used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc155 as R
        L, Lt, ms, nch = CONF[name]; Xp, cb = pickle.loads(combi_path(L).read_bytes()); g = R.F.Geo(cb, Xp, X.mets(L)[ch](e))
        bl = blocks(Lt)[k::nch]; vals = {}; per = {}
        for m in ms:
            for sgn in (1, -1):
                v = []
                for th, w in bl: R.set_bloch(g, th); v.append(R.logdet(g.operator(sgn * m)))
                key = str(round(sgn * m, 6)); per[key] = v; vals[key] = math.fsum(w * x for (_, w), x in zip(bl, v))
        r = dict(task=list(a), L=L, Lt=Lt, nblocks=sum(w for _, w in bl), chunks=nch, logdet=vals, block_logdet=per,
                 block_weight=[w for _, w in bl], nrisky=int(g.nrisky), onesided=int(g.onesided), incomplete=int(g.incomplete),
                 cpu_s=time.process_time() - t0, meta=X.META())
        p = rec_path(name, ch, k); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n'); return r
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(task=list(a), error=repr(ex), cpu_s=time.process_time() - t0)


def log(r):
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(task=r['task'], cpu_s=r['cpu_s'], error=r.get('error', ''), time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['task'], r.get('error', 'ok'), 'cpu %.2f h' % (r['cpu_s'] / 3600), flush=True)


def run(names=None):
    names = names or list(CONF); W = int(os.environ.get('MODELG_WORKERS', 3)); OUT.mkdir(parents=True, exist_ok=True)
    print('EX-GC158 configs', names, 'workers', W, 'stop', STOP_H, platform.platform(), flush=True)
    for L in sorted({CONF[n][0] for n in names}):
        c = combi(L)
        if c: log(dict(task=[f'L{L}', 'combi', 0.0, 0], cpu_s=c))
    todo = [(n, ch, e, k) for n in names for k in range(CONF[n][3]) for ch, e in BUILDS if not rec_path(n, ch, k).exists()]
    todo.sort(key=lambda t: -CONF[t[0]][0] * CONF[t[0]][1])
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(task, todo): log(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(sys.argv[2].split(',') if len(sys.argv) > 2 else None)
