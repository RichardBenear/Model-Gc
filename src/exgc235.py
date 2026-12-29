"""EX-GC235 (EXPLORATORY; CVM, our construction): boson-fermion mode balance on 2+1 equal-sided CDT.
Balanced sector B = F_DK - ln det(m^2+L0) = ln det(m^2+L2) (1 Kahler-Dirac fermion + 2 real Hodge scalars).
Small ensembles with the GC122 engine; per sample ln det(m^2+L_k), k=0..3, m = 0.2, 0.5, 1.
"""
import os, sys, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
T, NBAR, EPS = 32, 2000, 0.002
PRE, TUNE, FROZEN, NS, EVERY = 1000, 2000, 3000, 150, 100
MASSES = (0.2, 0.5, 1.0)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'EX-GC235')

def kterm(prof):
    p = np.asarray(prof, float); pp = np.roll(p, -1); pk = p.max()
    msk = (p >= .05*pk) & (pp >= .05*pk)
    return float(((pp - p)**2/(p + pp))[msk].sum())

def tune(g, nsw):
    for _ in range(nsw // 10):
        s = 0.0
        for _ in range(10):
            g.run(NBAR); s += g.N3
        g.k3 += 2*EPS*(s/10 - NBAR)

def job(arg):
    k0, rep = arg
    from exgc122b_nb import build, seed as nbseed
    from exgc122s2_dk import complex_from, laplacians, logdet
    sd = 235000 + int(10*k0)*100 + rep
    nbseed(sd)
    g = build(T, 4*NBAR, NBAR, 3.0, 1.46, EPS, NBAR, sd)
    g.grow_window(NBAR, T//2 - 6, T//2 + 5)
    tune(g, PRE); g.k0 = k0; tune(g, TUNE)
    for _ in range(FROZEN): g.run(NBAR)
    rec = dict(k0=k0, rep=rep, seed=sd, N3=[], N0=[], K=[], L=[], t0=time.time())
    for i in range(NS):
        for _ in range(EVERY): g.run(NBAR)
        tv = np.asarray(g.tv)[np.asarray(g.tlist)[:g.N3]]
        c = complex_from(tv); L = laplacians(c)
        rec['L'].append([[logdet(L[k], m*m) for k in range(4)] for m in MASSES])
        rec['N3'].append(int(g.N3)); rec['N0'].append(int(c['n'][0])); rec['K'].append(kterm(np.asarray(g.n31)))
    rec['wall_s'] = time.time() - rec.pop('t0')
    json.dump(rec, open(f'{OUT}/rec_k{k0:g}_r{rep}.json', 'w'))
    return rec['wall_s']

if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    jobs = [(k0, r) for k0 in (0.0, 4.0) for r in range(3)]
    if len(sys.argv) > 1 and sys.argv[1] == 'smoke':
        global_ns = 2
        NS = 2; FROZEN = 50; print(job((0.0, 9))); sys.exit()
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as p:
        w = p.map(job, jobs)
    print('core-s', sum(w))
