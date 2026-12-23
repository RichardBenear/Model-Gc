"""EX-GC173 lattice side: per-Bloch-phase integrand of the regular-point construction (exgc155 engine, GC158 fine
lattice: spacing a = 1/8, lattice masses (0.3-1.2)/8, paired +m/-m, ripple length L = 64 lattice = 8 physical).
For one transverse Bloch phase theta (x0, x1, x3) the block's contribution to D = 2 [Pi(2) - Pi(1)] is
  g(theta) = sum_f w_f * even_part{ 2 * 2 [ld(cos2,+eps) - ld(cos1,+eps)] / eps^2 }   (exact translate trick, GC158)
and corresponds one-to-one to the continuum integrand at physical transverse momentum p = theta / (P a) = 2 theta.
Writes results/EX-GC173/lat_points.jsonl (one line per theta) and ledger lines.  CVM, our construction.
    python src/exgc173_lat.py t0,t1,t3 [t0,t1,t3 ...]"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, platform, math
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy
import exgc155 as R, exgc155_run as X
OUT = ROOT / 'results/EX-GC173'; L = 64; A = 1 / 8; DL = X.DL; W = [1, -2, 9 / 7, -2 / 7]
MS = [m * A for m in X.BASE]; STOP_H = 0.9


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def log(task, cpu):
    with open(OUT / 'ledger.jsonl', 'a') as f: f.write(json.dumps(dict(task=task, cpu_s=cpu, time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')


def geos():
    p = OUT / 'partial' / f'combi_L{L}.pkl'; p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        t0 = time.process_time(); Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
        p.write_bytes(pickle.dumps((Xp, cb))); log('combi', time.process_time() - t0)
    Xp, cb = pickle.loads(p.read_bytes()); t0 = time.process_time()
    G = {ch: R.F.Geo(cb, Xp, X.mets(L)[ch](e)) for ch, e in (('flat', 0.0), ('cos1', DL), ('cos2', DL))}
    for g in G.values(): assert g.nrisky == 0 and g.incomplete == 0
    log('geo', time.process_time() - t0); return G


def point(G, th):
    t0 = time.process_time(); ld = {}
    for ch, g in G.items():
        R.set_bloch(g, th); ld[ch] = {str(round(s * m, 6)): R.logdet(g.operator(s * m)) for m in MS for s in (1, -1)}
    pi = lambda ch, k: 2 * (ld[ch][k] - ld['flat'][k]) / DL ** 2
    Dm = {k: 2 * (pi('cos2', k) - pi('cos1', k)) for k in ld['flat']}
    ev = math.fsum(w * (Dm[str(round(m, 6))] + Dm[str(round(-m, 6))]) / 2 for w, m in zip(W, MS))
    od = math.fsum(w * (Dm[str(round(m, 6))] - Dm[str(round(-m, 6))]) / 2 for w, m in zip(W, MS))
    cpu = time.process_time() - t0; log(['point', list(th)], cpu)
    return dict(theta=list(th), p=[t / (4 * A) for t in th], even=ev, odd=od, logdet=ld, cpu_s=cpu,
                meta=dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__))


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True); G = geos()
    for a in sys.argv[1:]:
        if used_h() >= STOP_H: print('in-run stop'); break
        th = tuple(float(x) for x in a.split(',')); r = point(G, th)
        with open(OUT / 'lat_points.jsonl', 'a') as f: f.write(json.dumps(r) + '\n')
        print(th, r['even'], r['odd'], round(r['cpu_s'], 1), flush=True)
