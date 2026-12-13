"""EX-GC147 Stage 0, gate G1: fast linear-response geometry (exgc147.Geo on recorded combinatorics) vs the full exgc139
build at eps = 0, +delta, -delta.  Pass: on edges present in both, operator entries agree to 1e-8 relative; edges
present in only one build are counted.  Usage: python src/exgc147_g1.py L kind seed"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137 as A, exgc137b as B, exgc139 as N, exgc147 as F, exgc147_ledger as LG, exgc147_dev4 as D4
MS = (0.3, 0.6, 0.9, 1.2); d = 4; DL = float(os.environ.get("GC147_DL", 0.001))


def metric(kind, e, L, n=1):
    if kind == 'sin': return D4.Shifted(e, n, L)
    if kind == 'uni': return D4.uniform(e)
    return B.Metric(kind, eps=e, L=L, d=d, n=n)


def main(L, kind, seed):
    t0 = time.process_time(); rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(L ** d), d)) * L; out = dict(L=L, kind=kind, seed=seed, N=len(Y))
    m0 = metric(kind, 0.0, L); X0 = m0.remap(Y); tc = time.process_time(); cb = F.Combi(X0, m0, L); out['t_combi'] = time.process_time() - tc
    for e in (0.0, DL, -DL):
        met = metric(kind, e, L); X = met.remap(Y)
        tf = time.process_time(); g = F.Geo(cb, X, met); t_fast = time.process_time() - tf
        tfu = time.process_time(); C = N.Curved(X, met, L); t_full = time.process_time() - tfu
        kf = {k: n for n, k in enumerate(g.keys)}; ku = {k: n for n, k in enumerate(C.keys)}; both = [k for k in kf if k in ku]
        a = np.array([kf[k] for k in both]); b = np.array([ku[k] for k in both])
        only_fast = [k for k in kf if k not in ku]; only_full = [k for k in ku if k not in kf]
        dev = dict(star=float(np.max(np.abs(g.star[a] - C.star[b])) / C.star.max()), l=float(np.max(np.abs(g.l[a] - C.l[b]))),
                   U=float(np.max(np.abs(g.U[a] - C.U[b]))), ni=float(np.max(np.abs(g.ni[a] - C.ni[b]))), V=float(np.max(np.abs(g.V - C.V))))
        sm = dict(only_fast=len(only_fast), only_full=len(only_full), star_only_fast=float(sum(g.star[kf[k]] for k in only_fast)),
                  star_only_full=float(sum(C.star[ku[k]] for k in only_full)))
        ld = {str(m): A.logdet(g.operator(m)) - A.logdet(C.operator(m)) for m in MS}
        out[str(e)] = dict(dev=dev, mismatch=sm, logdet_diff=ld, t_fast=t_fast, t_full=t_full, shoot=float(g.shoot_res), nrisky=g.nrisky, nnear=getattr(g, 'nnear', 0))
        print(e, out[str(e)], flush=True)
    out['cpu_s'] = time.process_time() - t0; LG.add('G1', out['cpu_s'], L=L, kind=kind, seed=seed)
    (ROOT / 'results/EX-GC147/stage0' / f'G1_L{L}_{kind}_s{seed}_d{DL}.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), a[1], int(a[2]))
