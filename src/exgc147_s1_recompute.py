"""EX-GC147 Stage 1 recompute: (a) re-derive D, its mean and SE straight from the raw repetition values (separate analysis
path from exgc147_s1_score.py); (b) fresh-probe re-estimate of D on one sample (seed 0): same points, new probe seed,
one repetition, only the four channels D needs (the uniform strain cancels in D).  Budget-trimmed version of the
plan's two-sample check (samples cost 1.25 core-h, so two full re-estimates would pass the cap).  CVM, our construction.
    python src/exgc147_s1_recompute.py fresh 0     (one core, ~0.55 core-h)
    python src/exgc147_s1_recompute.py analyse"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, glob, statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
S1 = ROOT / 'results/EX-GC147/stage1'


def fresh(s):
    import exgc147 as F, exgc147_dev2 as D2, exgc147_run as R, exgc147_s1_run as S
    t0 = time.process_time(); L = S.L; rng = np.random.default_rng(S.seed(s)); Y = rng.random((rng.poisson(L ** S.d), S.d)) * L
    M = {k: v for k, v in S.mets().items() if k != 'uni'}; DL = R.DL
    cb = F.Combi(Y, M['cos1'](0.0), L); g0 = F.Geo(cb, Y, M['cos1'](0.0), risky=np.zeros(cb.N, bool))
    col = D2.colours(g0, 1); nc = int(col.max() + 1); prng = np.random.default_rng(S.seed(s) + 777001)
    Z = np.zeros((4 * cb.N, 4 * nc), complex); ph = np.exp(0.5j * np.pi * prng.integers(0, 4, cb.N))
    for sp_ in range(4): Z[4 * np.arange(cb.N) + sp_, 4 * col + sp_] = ph
    G = {ch: (F.Geo(cb, Y, M[ch](DL)), F.Geo(cb, Y, M[ch](-DL))) for ch in M}; print('geo %.0f s' % (time.process_time() - t0), flush=True)
    est = {ch: 0.0 for ch in M}
    for m, c in R.PV:
        K0 = g0.operator(m); sol = R.Solver(K0); y = sol.solve(Z, H=True)
        for ch in M:
            Kp, Km = G[ch][0].operator(m), G[ch][1].operator(m); K1 = (Kp - Km) / (2 * DL); K2 = (Kp + Km - 2 * K0) / DL ** 2
            x = sol.solve(np.asarray(K1 @ Z))
            est[ch] += c * float(np.real(np.sum(y.conj() * np.asarray(K2 @ Z)) - np.sum(y.conj() * np.asarray(K1 @ x))))
        print(m, {k: round(v, 5) for k, v in est.items()}, '%.0f s' % (time.process_time() - t0), flush=True)
    est['D'] = est['cos2'] + est['sin2'] - est['cos1'] - est['sin1']; cpu = time.process_time() - t0
    with open(S1 / 'ledger.jsonl', 'a') as f: f.write(json.dumps(dict(tag='S1recompute', job=[L, s], cpu_s=cpu)) + '\n')
    (S1 / f'recompute_fresh_s{s:03d}.json').write_text(json.dumps(dict(s=s, est=est, cpu_s=cpu, probe_seed_offset=777001, meta=R.META())) + '\n')
    print(json.dumps(est), 'cpu %.0f s' % cpu)


def analyse():
    vals = []
    for p in sorted(glob.glob(str(S1 / 'records/D_L8_*.json'))):
        r = json.loads(Path(p).read_text())
        if r.get('error'): continue
        reps = r['out']['reps']
        d = [(q['cos2'] + q['sin2']) - (q['cos1'] + q['sin1']) for q in reps]       # rebuilt from channel values, not from q['D']
        vals.append((r['out']['s'], sum(d) / len(d), d))
    D = [v[1] for v in vals]; n = len(D); m = statistics.fmean(D); se = statistics.stdev(D) / n ** 0.5
    out = dict(n=n, D_mean=m, D_se=se, per_sample={v[0]: v[1] for v in vals})
    sc = json.loads((S1 / 'stage1_scores.json').read_text()); out['scorer_D_mean'] = sc['D_mean']; out['scorer_D_se'] = sc['D_se']
    out['max_abs_diff'] = max(abs(m - sc['D_mean']), abs(se - sc['D_se']))
    for p in glob.glob(str(S1 / 'recompute_fresh_s*.json')):
        fr = json.loads(Path(p).read_text()); s = fr['s']; rec = next(v for v in vals if v[0] == s)
        sd_rep = statistics.stdev(rec[2]); out[f'fresh_s{s}'] = dict(D_fresh=fr['est']['D'], D_run=rec[1], probe_sd_per_rep=sd_rep,
                                                                    z=(fr['est']['D'] - rec[1]) / (sd_rep * (1 + 1 / len(rec[2])) ** 0.5))
    (S1 / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    fresh(int(sys.argv[2])) if sys.argv[1] == 'fresh' else analyse()
