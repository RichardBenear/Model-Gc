"""EX-GC147 Stage 1 driver: box-8 signal check.  TT channel (tt1), phases cos/sin at n = 1 and n = 2, plus the uniform
strain, on the same points; D = P(n=2) - P(n=1) = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1), in which the uniform
term cancels.  Stochastic estimator as Stage 0 (distance-1 colouring with spin dilution, 3 repetitions, BiCGStab 1e-8,
the same probes for all channels and flavours).  Plan: spec/EX-GC147_stage1_plan.md.  CVM, our construction.
    MODELG_WORKERS=3 python src/exgc147_s1_run.py run 11        (resumable per record)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc147 as F, exgc147_dev2 as D2, exgc147_dev4 as D4, exgc147_run as R
REC = Path(os.environ.get('GC147S1_REC', ROOT / 'results/EX-GC147/stage1/records')); LED = ROOT / 'results/EX-GC147/stage1/ledger.jsonl'
L = 8; NS = 12; d = 4


def seed(s): return int(np.random.SeedSequence([20261213, 147, 1, L, s]).generate_state(1)[0])


def mets():
    return {'cos1': lambda e: B.Metric('tt1', eps=e, n=1, L=L, d=d), 'sin1': lambda e: D4.Shifted(e, 1, L),
            'cos2': lambda e: B.Metric('tt1', eps=e, n=2, L=L, d=d), 'sin2': lambda e: D4.Shifted(e, 2, L), 'uni': lambda e: D4.uniform(e)}


def job(s):
    t0 = time.process_time(); rng = np.random.default_rng(seed(s)); Y = rng.random((rng.poisson(L ** d), d)) * L; M = mets(); DL = R.DL
    tc = time.process_time(); cb = F.Combi(Y, M['cos1'](0.0), L); out = dict(L=L, s=s, N=int(len(Y)), t_combi=time.process_time() - tc, incomplete=int(cb.incomplete))
    tg = time.process_time(); G = {ch: {e: F.Geo(cb, Y, M[ch](e)) for e in (DL, -DL)} for ch in M}
    out['t_geo'] = time.process_time() - tg; out['nrisky'] = {ch: [G[ch][e].nrisky for e in (DL, -DL)] for ch in G}
    g0 = F.Geo(cb, Y, M['cos1'](0.0), risky=np.zeros(cb.N, bool)); K1 = {ch: [] for ch in M}; K2 = {ch: [] for ch in M}; K0s = []
    for m, c in R.PV:
        K0 = g0.operator(m); K0s.append(K0)
        for ch in M:
            Kp, Km = G[ch][DL].operator(m), G[ch][-DL].operator(m); K1[ch].append((Kp - Km) / (2 * DL)); K2[ch].append((Kp + Km - 2 * K0) / DL ** 2)
    del G
    ts = time.process_time(); col = D2.colours(g0, 1); nc = int(col.max() + 1); M4 = 4 * cb.N; prng = np.random.default_rng(seed(s) + 1)
    sol = [R.Solver(K) for K in K0s]; reps = []
    for r in range(R.REPS):
        Z = np.zeros((M4, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
        for sp_ in range(4): Z[4 * np.arange(cb.N) + sp_, 4 * col + sp_] = ph
        est = {ch: 0.0 for ch in M}
        for k, (m, c) in enumerate(R.PV):
            y = sol[k].solve(Z, H=True)
            for ch in M:
                x = sol[k].solve(np.asarray(K1[ch][k] @ Z))
                est[ch] += c * float(np.real(np.sum(y.conj() * np.asarray(K2[ch][k] @ Z)) - np.sum(y.conj() * np.asarray(K1[ch][k] @ x))))
        est['P1'] = est['cos1'] + est['sin1'] - est['uni']; est['P2'] = est['cos2'] + est['sin2'] - est['uni']; est['D'] = est['P2'] - est['P1']; reps.append(est)
    out.update(reps=reps, ncol=nc, solves=int(sum(q.n for q in sol)), bicg_iters=int(sum(q.it for q in sol)), t_stoch=time.process_time() - ts)
    return dict(job=[L, s], out=out, cpu_s=time.process_time() - t0, meta=R.META())


def safe_job(s):
    t0 = time.process_time()
    try: return job(s)
    except Exception as ex: return dict(job=[L, s], out={}, error=repr(ex), cpu_s=time.process_time() - t0, meta=R.META())


def used_h(): return sum(json.loads(l)['cpu_s'] for l in LED.read_text().splitlines()) / 3600 if LED.exists() else 0.0


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [s for s in range(int(os.environ.get('GC147_MAXS', NS))) if not (REC / f'D_L8_{s:03d}.json').exists()]
    W = int(os.environ.get('MODELG_WORKERS', 3)); print('todo', len(todo), 'used %.3f' % used_h(), flush=True)
    with Pool(W, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(safe_job, todo):
            (REC / f"D_L8_{r['job'][1]:03d}.json").write_text(json.dumps(r) + '\n')
            with open(LED, 'a') as f: f.write(json.dumps(dict(tag='S1', job=r['job'], cpu_s=r['cpu_s'])) + '\n')
            u = used_h(); print(r['job'], '%.0f s' % r['cpu_s'], r.get('error', ''), 'used %.3f' % u, flush=True)
            if u + (W - 1) * float(os.environ.get('GC147_RESERVE_S', 3200)) / 3600 >= stop_h:
                print('STOP at %.3f core-h' % u, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 11.0)
