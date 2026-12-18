"""EX-GC156 driver: spacing a = 1/8 of the EX-GC155 spacing sweep (physical box 8 x 4^3, physical masses 0.3-1.2).
Lattice box 64 x 32^3, lattice masses 0.0375-0.15 (+m and -m), channels cos1, sin1, cos2, sin2 at eps = +-0.01 and
flat.  Same construction and engine as EX-GC155 (src/exgc155.py); the supercell (4, 4, 64, 4) and its builds are
the EX-GC155 W64 ones.  Bloch blocks: 8^3 = 512 phases; ln|det| is exactly even under theta -> -theta (lattice
inversion; checked to 2e-13), so one of each pair is solved (256) and counted twice.  Blocks are split into
GC156_CHUNKS chunks (default 7) so that all workers stay busy.
Plan: spec/EX-GC156_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=7; python src/exgc156_run.py run          (resumable per task)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155_run as X
OUT = Path(os.environ.get('GC156_OUT', ROOT / 'results/EX-GC156')); DL = X.DL
L, Lt = 64, 32; MS = [m / 8 for m in X.BASE]; NCH = int(os.environ.get('GC156_CHUNKS', 7))
STOP_H = float(os.environ.get('GC156_STOP_H', 95.0))
BUILDS = [('flat', 0.0)] + [(ch, e) for ch in ('cos1', 'sin1', 'cos2', 'sin2') for e in (DL, -DL)]


def half_thetas(Lt):
    """one representative of each (theta, -theta) pair (no theta is its own partner: all components are odd
    multiples of pi/n), weight 2."""
    import exgc155 as R
    keep = []
    for th in R.thetas(Lt):
        neg = tuple(round((2 * np.pi - t) % (2 * np.pi), 12) for t in th); key = tuple(round(t, 12) for t in th)
        if key < neg: keep.append(th)
    assert 2 * len(keep) == len(R.thetas(Lt)); return keep


def combi_path(): return OUT / 'partial' / 'combi_S8.pkl'


def combi():
    import exgc155 as R
    p = combi_path()
    if p.exists(): return 0.0
    w = ROOT / 'results/EX-GC155/partial/combi_W64.pkl'          # same supercell, same flat build: reuse if present
    if w.exists(): p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(w.read_bytes()); return 0.0
    t0 = time.process_time(); Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    p.parent.mkdir(parents=True, exist_ok=True); tmp = p.with_suffix('.tmp'); tmp.write_bytes(pickle.dumps((Xp, cb))); tmp.replace(p)
    return time.process_time() - t0


def rec_path(ch, e, k): return OUT / 'records' / f'S8_{ch}_{"p" if e > 0 else "m" if e < 0 else "0"}_c{k}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def peak_mb():
    try:
        import resource; return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    except ImportError:
        try:
            import ctypes, ctypes.wintypes as wt
            class PMC(ctypes.Structure):
                _fields_ = [('cb', wt.DWORD), ('PageFaultCount', wt.DWORD), ('PeakWorkingSetSize', ctypes.c_size_t),
                            ('WorkingSetSize', ctypes.c_size_t), ('a', ctypes.c_size_t), ('b', ctypes.c_size_t),
                            ('c', ctypes.c_size_t), ('d', ctypes.c_size_t), ('e', ctypes.c_size_t), ('f', ctypes.c_size_t)]
            pm = PMC(); pm.cb = ctypes.sizeof(PMC); h = ctypes.windll.kernel32.GetCurrentProcess()
            ctypes.windll.psapi.GetProcessMemoryInfo(h, ctypes.byref(pm), pm.cb); return pm.PeakWorkingSetSize / 2 ** 20
        except Exception: return -1.0


def task(a):
    ch, e, k = a; t0 = time.process_time()
    try:
        if used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc155 as R
        Xp, cb = pickle.loads(combi_path().read_bytes()); g = R.F.Geo(cb, Xp, X.mets(L)[ch](e))
        ths = half_thetas(Lt)[k::NCH]; vals = {}
        for m in MS:
            for sgn in (1, -1):
                tot = 0.0
                for th in ths: R.set_bloch(g, th); tot += 2 * R.logdet(g.operator(sgn * m))
                vals[str(round(sgn * m, 6))] = tot
        r = dict(task=list(a), L=L, Lt=Lt, nblocks=2 * len(ths), chunks=NCH, logdet=vals, nrisky=int(g.nrisky),
                 onesided=int(g.onesided), incomplete=int(g.incomplete), cpu_s=time.process_time() - t0, peak_mb=peak_mb(), meta=X.META())
        p = rec_path(ch, e, k); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n'); return r
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(task=list(a), error=repr(ex), cpu_s=time.process_time() - t0)


def log(r):
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(task=r['task'], cpu_s=r['cpu_s'], peak_mb=r.get('peak_mb'), error=r.get('error', ''),
                                time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['task'], r.get('error', 'ok'), 'cpu %.2f h' % (r['cpu_s'] / 3600), 'peak %.0f MB' % (r.get('peak_mb') or 0), flush=True)


def run():
    W = int(os.environ.get('MODELG_WORKERS', 7)); OUT.mkdir(parents=True, exist_ok=True)
    print('EX-GC156 S8 workers', W, 'chunks', NCH, 'stop', STOP_H, platform.platform(), flush=True)
    c = combi()
    if c: log(dict(task=['S8', 'combi', 0.0], cpu_s=c))
    todo = [(ch, e, k) for k in range(NCH) for ch, e in BUILDS if not rec_path(ch, e, k).exists()]
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(task, todo): log(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
