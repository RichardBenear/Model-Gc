"""EX-GC120 (exploratory): weighted vacuum entanglement entropy across a plane vs induced 1/4G. Kogut-Susskind staggered
Hamiltonian in 3D (2 Dirac tastes, exact mass m), transverse 2x2 Bloch cell, open chain of L sites in x; S(k) from the
restricted correlation matrix for two cut parities (cut after site L//2 - 1 and after L//2), both from one eigendecomposition.
S/A = average over the reduced transverse BZ (mapped grid p = u - 0.9 sin u, symmetric i<=j) / 4.
Plan: spec/EX-GC120_plan.md. CVM, our construction.
  MODELG_WORKERS=4 python src/exgc120.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC120'; REC = OUT / 'records'
MASSES = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8); A = 0.9; STOP_H = 1.4


def Lfor(m): return 160 if m <= 0.15 else (120 if m <= 0.3 else 100)


def Hk(m, ky, kz, L):
    n = 4 * L; H = np.zeros((n, n), complex)
    idx = lambda x, sy, sz: 4 * x + 2 * sy + sz
    for x in range(L):
        for sy in (0, 1):
            for sz in (0, 1):
                i = idx(x, sy, sz); H[i, i] += m * (-1) ** (x + sy + sz)
                hops = []
                if x + 1 < L: hops.append((idx(x + 1, sy, sz), 0.5j))
                hops.append((idx(x, 1 - sy, sz), 0.5j * (-1) ** x * (np.exp(2j * ky) if sy == 1 else 1.0)))
                hops.append((idx(x, sy, 1 - sz), 0.5j * (-1) ** (x + sy) * (np.exp(2j * kz) if sz == 1 else 1.0)))
                for j, t in hops: H[i, j] += t; H[j, i] += np.conj(t)
    return H


def ent(C):
    nu = np.linalg.eigvalsh(C).clip(1e-15, 1 - 1e-15); return float(-(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)).sum())


def job(a):
    m, N, L = a; f = REC / f'm{m:.3f}_N{N}_L{L}.json'
    if f.exists(): return json.loads(f.read_text())
    t0 = time.process_time()
    u = (np.arange(N) + 0.5) / N * 2 * np.pi - np.pi; ks = (u - A * np.sin(u)) / 2; w = 1 - A * np.cos(u)
    tot = np.zeros(2); gap = np.inf
    for i in range(N):
        for j in range(i, N):
            E, V = np.linalg.eigh(Hk(m, ks[i], ks[j], L)); gap = min(gap, abs(E).min())
            occ = V[:, E < 0]; C = occ @ occ.conj().T; fac = (1 if i == j else 2) * w[i] * w[j]
            for p, c in enumerate((L // 2, L // 2 + 1)): tot[p] += fac * ent(C[4 * c:, 4 * c:])
    SA = tot / N ** 2 / 4
    r = dict(m=m, N=N, L=L, SA_even=float(SA[0]), SA_odd=float(SA[1]), gap=float(gap), cpu_s=time.process_time() - t0,
             platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    f.write_text(json.dumps(r, indent=1) + '\n'); return r


def jobs():
    J = [(m, 28, Lfor(m)) for m in MASSES] + [(m, 40, Lfor(m)) for m in MASSES] + [(0.05, 28, 200)]
    return sorted(J, key=lambda j: j[1] * j[2] ** 3, reverse=True)


if __name__ == '__main__' and sys.argv[1:] == ['run']:
    REC.mkdir(parents=True, exist_ok=True); used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    todo = [j for j in jobs() if not (REC / f'm{j[0]:.3f}_N{j[1]}_L{j[2]}.json').exists()]
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as P:
        for r in P.imap_unordered(job, todo):
            used += r['cpu_s'] / 3600; print(f"m {r['m']} N {r['N']} L {r['L']} SA {r['SA_even']:.9f}/{r['SA_odd']:.9f} cpu {r['cpu_s']:.0f}s total {used:.3f} h", flush=True)
            if used > STOP_H: print('IN-RUN STOP', flush=True); P.terminate(); break
