"""EX-GC151 driver.  Part U: uniform-squeeze response ('uni', constant volume-preserving TT strain) on the EX-GC149
points (Poisson P s0-3, hard core H085 s0-5; same points and probes as EX-GC149).  Part R: relaxed points (src/exgc151.py)
whose spacing follows each probed metric; channels cos1, sin1, cos2, sin2, uni at box 8, 6 samples.  Lean estimator
as EX-GC148.  Plan: spec/EX-GC151_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=4; python src/exgc151_run.py run          (resumable)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
os.environ.setdefault('GC147_LOGMAP_CHUNK', '50000'); os.environ.setdefault('GC147_TRI_CHUNK', '100000')
import sys, json, time, platform
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
OUT = Path(os.environ.get('GC151_OUT', ROOT / 'results/EX-GC151')); L8 = 8
TODO = [(8, s, 'R', ('cos1', 'sin1', 'cos2', 'sin2', 'uni')) for s in range(6)] + \
       [(8, s, 'H085', ('uni',)) for s in range(6)] + [(8, s, 'P', ('uni',)) for s in range(4)]


def mets(L):
    import exgc148_run as E, exgc147_dev4 as D4
    M = E.mets(L); M['uni'] = lambda e: D4.uniform(e); return M


def job(args):
    L, s, tag, chans = args
    import exgc147 as F, exgc147_dev2 as D2, exgc147_run as R, exgc148_run as E, exgc151 as RX
    t0 = time.process_time(); nm = f'L{L}_{tag}_s{s:03d}'; part = OUT / 'partial' / f'{nm}.json'; part.parent.mkdir(parents=True, exist_ok=True)
    done = json.loads(part.read_text()) if part.exists() else dict(ch={}, cpu_prev=0.0)
    M = mets(L); DL = R.DL; flat = M['cos1'](0.0)
    if tag == 'R':
        X0 = np.random.default_rng(int(np.random.SeedSequence([20261216, 151, L, s]).generate_state(1)[0]))
        X0 = X0.random((X0.poisson(L ** 4), 4)) * L; Xf = RX.relax(X0, L, flat)
        pts = lambda met: RX.aligned(RX.relax(X0, L, met), Xf, L)
    else:
        Xf, _ = E.points(L, s, tag); pts = lambda met: Xf
    cb = F.Combi(Xf, flat, L); g0 = F.Geo(cb, Xf, flat, risky=np.zeros(cb.N, bool))
    col = D2.colours(g0, 1); nc = int(col.max() + 1); prng = np.random.default_rng(E.seed(L, s) + 1)     # EX-GC149 probes
    Z = np.zeros((4 * cb.N, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
    for sp_ in range(4): Z[4 * np.arange(cb.N) + sp_, 4 * col + sp_] = ph
    K0 = [g0.operator(m) for m, c in R.PV]; sol = [R.Solver(K) for K in K0]; y = [sv.solve(Z, H=True) for sv in sol]
    for sv in sol: sv.KH = None
    del g0
    info = dict(L=L, s=s, tag=tag, N=int(len(Xf)), incomplete=int(cb.incomplete), quality=E.quality(cb))
    for ch in chans:
        if ch in done['ch']: continue
        tg = time.process_time(); mp, mm = M[ch](DL), M[ch](-DL); Gp, Gm = F.Geo(cb, pts(mp), mp), F.Geo(cb, pts(mm), mm); tgeo = time.process_time() - tg
        vals = []
        for k, (m, c) in enumerate(R.PV):
            Kp, Km = Gp.operator(m), Gm.operator(m); K1 = (Kp - Km) / (2 * DL); K2 = (Kp + Km - 2 * K0[k]) / DL ** 2
            x = sol[k].solve(np.asarray(K1 @ Z))
            vals.append(float(np.real(np.sum(y[k].conj() * np.asarray(K2 @ Z)) - np.sum(y[k].conj() * np.asarray(K1 @ x)))))
        done['ch'][ch] = dict(flav=vals, Pi=float(sum(c * v for v, (m, c) in zip(vals, R.PV))), nrisky=[Gp.nrisky, Gm.nrisky], t_geo=tgeo)
        del Gp, Gm; cpu_now = done['cpu_prev'] + time.process_time() - t0; part.write_text(json.dumps(done | dict(cpu_now=cpu_now)) + '\n')
        print(f'[{nm}] {ch} Pi {done["ch"][ch]["Pi"]:+.5f}  geo {tgeo:.0f} s  cpu {cpu_now / 3600:.2f} h  peak {E.peak_mb():.0f} MB', flush=True)
    Pi = {ch: done['ch'][ch]['Pi'] for ch in chans}
    out = info | dict(ch=done['ch'], Pi=Pi)
    if 'cos2' in Pi: out['D'] = Pi['cos2'] + Pi['sin2'] - Pi['cos1'] - Pi['sin1']
    return dict(job=[L, s, tag], out=out, cpu_s=done['cpu_prev'] + time.process_time() - t0, cpu_s_this_launch=time.process_time() - t0,
                peak_mb=E.peak_mb(), meta=R.META())


def safe_job(a):
    t0 = time.process_time()
    try: return job(a)
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(job=list(a[:3]), error=repr(ex), cpu_s=time.process_time() - t0)


def finish(r):
    L, s, tag = r['job']; nm = f'L{L}_{tag}_s{s:03d}'; part = OUT / 'partial' / f'{nm}.json'
    if r.get('error'):
        if part.exists(): p = json.loads(part.read_text()); p['cpu_prev'] = p.get('cpu_now', p['cpu_prev']); part.write_text(json.dumps(p) + '\n')
    else: (OUT / 'records').mkdir(parents=True, exist_ok=True); (OUT / 'records' / f'{nm}.json').write_text(json.dumps(r) + '\n')
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(job=r['job'], cpu_s=r.get('cpu_s_this_launch', r['cpu_s']), error=r.get('error', ''), peak_mb=r.get('peak_mb'),
                                time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['job'], r.get('error') or {k: round(v, 4) for k, v in r['out']['Pi'].items()}, 'cpu %.2f h' % (r['cpu_s'] / 3600), flush=True)


def run():
    OUT.mkdir(parents=True, exist_ok=True); todo = [j for j in TODO if not (OUT / 'records' / f'L{j[0]}_{j[2]}_s{j[1]:03d}.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 4)); print('todo', len(todo), 'workers', W, platform.platform(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(safe_job, todo): finish(r)


if __name__ == '__main__':
    if sys.argv[1] == 'run': run()
    elif sys.argv[1] == 'one': finish(safe_job((int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], tuple(sys.argv[5].split(',')))))
