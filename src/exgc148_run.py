"""EX-GC148 driver: does the 4D random-substrate TT response turn over at long waves?  Box 12 (k a = 0.52, 1.05).
D = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1), same points and probes (EX-GC147 Stage 1 observable, uniform strain
dropped since it cancels).  Lean version: one probe repetition; the geometry for one channel at a time (low memory);
checkpoint after each channel, so an interrupted sample resumes.  Plan: spec/EX-GC148_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=4; python src/exgc148_run.py run          (resumable)
    check:       python src/exgc148_run.py one 8 0 777001                         (reproduces EX-GC147 recompute)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
os.environ.setdefault('GC147_LOGMAP_CHUNK', '50000'); os.environ.setdefault('GC147_TRI_CHUNK', '100000')   # lower peak memory, same numbers
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
OUT = Path(os.environ.get('GC148_OUT', ROOT / 'results/EX-GC148')); d = 4; NS = 4; L_RUN = 12
JOB_MAX_H = float(os.environ.get('GC148_JOB_MAX_H', 22.5))          # per-sample CPU limit (4 x 22.5 = 90 = in-run stop)
CH = ('cos1', 'sin1', 'cos2', 'sin2')


def peak_mb():
    try:
        import resource; return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    except ImportError:                                                 # Windows: PeakWorkingSetSize
        import ctypes, ctypes.wintypes as w
        class PMC(ctypes.Structure):
            _fields_ = [('cb', w.DWORD), ('PageFaultCount', w.DWORD)] + [(n, ctypes.c_size_t) for n in (
                'PeakWorkingSetSize', 'WorkingSetSize', 'QuotaPeakPagedPoolUsage', 'QuotaPagedPoolUsage',
                'QuotaPeakNonPagedPoolUsage', 'QuotaNonPagedPoolUsage', 'PagefileUsage', 'PeakPagefileUsage')]
        c = PMC(); c.cb = ctypes.sizeof(PMC)
        k32 = ctypes.WinDLL('kernel32'); ps = ctypes.WinDLL('psapi'); k32.GetCurrentProcess.restype = w.HANDLE
        ps.GetProcessMemoryInfo.argtypes = [w.HANDLE, ctypes.POINTER(PMC), w.DWORD]; ps.GetProcessMemoryInfo.restype = w.BOOL
        ps.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb)   # (64-bit handle types: EX-GC148 PC run read 0)
        return c.PeakWorkingSetSize / 2 ** 20


def seed(L, s):
    if L == 8: return int(np.random.SeedSequence([20261213, 147, 1, 8, s]).generate_state(1)[0])   # EX-GC147 Stage 1 points
    return int(np.random.SeedSequence([20261214, 148, L, s]).generate_state(1)[0])


def mets(L):
    import exgc137b as B, exgc147_dev4 as D4
    return {'cos1': lambda e: B.Metric('tt1', eps=e, n=1, L=L, d=d), 'sin1': lambda e: D4.Shifted(e, 1, L),
            'cos2': lambda e: B.Metric('tt1', eps=e, n=2, L=L, d=d), 'sin2': lambda e: D4.Shifted(e, 2, L)}


def job(args):
    L, s, poff = args
    import exgc147 as F, exgc147_dev2 as D2, exgc147_run as R
    t0 = time.process_time(); part = OUT / 'partial' / f'L{L}_s{s:03d}_p{poff}.json'; part.parent.mkdir(parents=True, exist_ok=True)
    done = json.loads(part.read_text()) if part.exists() else dict(ch={}, cpu_prev=0.0, t={})
    lim = JOB_MAX_H * 3600 - done['cpu_prev']
    rng = np.random.default_rng(seed(L, s)); Y = rng.random((rng.poisson(L ** d), d)) * L; M = mets(L); DL = R.DL
    tc = time.process_time(); cb = F.Combi(Y, M['cos1'](0.0), L); g0 = F.Geo(cb, Y, M['cos1'](0.0), risky=np.zeros(cb.N, bool))
    col = D2.colours(g0, 1); nc = int(col.max() + 1); prng = np.random.default_rng(seed(L, s) + poff)
    Z = np.zeros((4 * cb.N, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
    for sp_ in range(4): Z[4 * np.arange(cb.N) + sp_, 4 * col + sp_] = ph
    t_setup = time.process_time() - tc; ty = time.process_time()
    K0 = [g0.operator(m) for m, c in R.PV]; sol = [R.Solver(K) for K in K0]; y = [sv.solve(Z, H=True) for sv in sol]
    for sv in sol: sv.KH = None                                         # adjoint only needed for y (memory)
    del g0
    info = dict(L=L, s=s, poff=poff, N=int(len(Y)), incomplete=int(cb.incomplete), ncol=nc, t_setup=t_setup, t_y=time.process_time() - ty)
    print(f'[L{L} s{s}] N {len(Y)} setup {t_setup:.0f} s, y-solves {info["t_y"]:.0f} s, peak {peak_mb():.0f} MB', flush=True)
    for ch in CH:
        if ch in done['ch']: continue
        if time.process_time() - t0 > lim: raise RuntimeError('per-sample CPU limit reached')
        tg = time.process_time(); Gp, Gm = F.Geo(cb, Y, M[ch](DL)), F.Geo(cb, Y, M[ch](-DL)); tgeo = time.process_time() - tg
        ts = time.process_time(); vals = []
        for k, (m, c) in enumerate(R.PV):
            Kp, Km = Gp.operator(m), Gm.operator(m); K1 = (Kp - Km) / (2 * DL); K2 = (Kp + Km - 2 * K0[k]) / DL ** 2
            x = sol[k].solve(np.asarray(K1 @ Z))
            vals.append(float(np.real(np.sum(y[k].conj() * np.asarray(K2 @ Z)) - np.sum(y[k].conj() * np.asarray(K1 @ x)))))
        done['ch'][ch] = dict(flav=vals, Pi=float(sum(c * v for v, (m, c) in zip(vals, R.PV))), nrisky=[Gp.nrisky, Gm.nrisky],
                              t_geo=tgeo, t_solve=time.process_time() - ts)
        del Gp, Gm
        done['t'][ch] = time.process_time() - t0; cpu_now = done['cpu_prev'] + time.process_time() - t0
        part.write_text(json.dumps(done | dict(cpu_now=cpu_now)) + '\n')
        print(f'[L{L} s{s}] {ch} Pi {done["ch"][ch]["Pi"]:+.5f}  geo {tgeo:.0f} s  cpu {cpu_now / 3600:.2f} h  peak {peak_mb():.0f} MB', flush=True)
    Pi = {ch: done['ch'][ch]['Pi'] for ch in CH}; D = Pi['cos2'] + Pi['sin2'] - Pi['cos1'] - Pi['sin1']
    cpu = done['cpu_prev'] + time.process_time() - t0
    return dict(job=[L, s, poff], out=info | dict(ch=done['ch'], Pi=Pi, D=D, solves=int(sum(q.n for q in sol)), bicg_iters=int(sum(q.it for q in sol))),
                cpu_s=cpu, cpu_s_this_launch=time.process_time() - t0, peak_mb=peak_mb(), meta=R.META())


def safe_job(a):
    t0 = time.process_time()
    try: return job(a)
    except Exception as ex:
        import traceback; traceback.print_exc()
        return dict(job=list(a), error=repr(ex), cpu_s=time.process_time() - t0, peak_mb=peak_mb())


def finish(r):
    L, s, poff = r['job']; part = OUT / 'partial' / f'L{L}_s{s:03d}_p{poff}.json'
    if r.get('error'):                                                  # keep the partial, carry the CPU used
        if part.exists():
            p = json.loads(part.read_text()); p['cpu_prev'] = p.get('cpu_now', p['cpu_prev']); part.write_text(json.dumps(p) + '\n')
    else:
        (OUT / 'records').mkdir(parents=True, exist_ok=True); (OUT / 'records' / f'D_L{L}_{s:03d}_p{poff}.json').write_text(json.dumps(r) + '\n')
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(job=r['job'], cpu_s=r.get('cpu_s_this_launch', r['cpu_s']), error=r.get('error', ''),
                                peak_mb=r.get('peak_mb'), time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['job'], 'D %+.4f' % r['out']['D'] if 'out' in r else r.get('error'), 'cpu %.2f h' % (r['cpu_s'] / 3600), flush=True)


def run():
    todo = [(L_RUN, s, 1) for s in range(NS) if not (OUT / 'records' / f'D_L{L_RUN}_{s:03d}_p1.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', todo, 'workers', W, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(safe_job, todo): finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': finish(safe_job((int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))))
