"""EX-GC187 (exploratory screen): does a matter vacuum defined on a causal set alone tell manifold-like orders from
the non-geometric layered orders that dominate the count of all orders (Kleitman-Rothschild), strongly enough to
compete with their entropy (log count ~ N^2)?  The CVM question from EX-GC186: can matter *induce* what causal-set
theory puts in by hand (the Benincasa-Dowker action, which suppresses layered orders; Loomis-Carlip 2017,
Carlip-Carlip-Surya 2022)?
Orders (C[i, j] = 1 iff i precedes j, transitively closed):
  sprinkle: N points uniform in a 2D causal diamond (light-cone coordinates u, v in [0, 1]), i < j iff u_i < u_j, v_i < v_j;
  layer2:   N/2 bottom, N/2 top, each bottom-top pair related with p = 1/2;
  KR:       layers N/4, N/2, N/4; adjacent-layer pairs related with p = 1/2; every bottom-top pair related.
Matter: massless scalar, 2D causal-set retarded Green function G_R = C/2 (Johnston), Pauli-Jordan i Delta =
i (G_R - G_R^T); Sorkin-Johnston vacuum W = positive part. Measures (order alone, no embedding):
  trW = sum of positive eigenvalues of i Delta;  Gamma = -sum ln(lambda+) over lambda+ > 1e-9 lambda_max
  (one-loop 'induced action' analogue, ln det of the d'Alembertian = -ln det Delta on its range); rank.
Gravity reference: 2D Benincasa-Dowker action S_BD = 2 (N - 2 N0 + 4 N1 - 2 N2), N_k = pairs with k elements between.
CVM project, our construction.   python src/exgc187.py run -> results/EX-GC187/EX-GC187_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import sys, json, time
from pathlib import Path
import numpy as np

def order(kind, N, rng):
    C = np.zeros((N, N))
    if kind == 'sprinkle':
        u, v = rng.random(N), rng.random(N); C = ((u[:, None] < u[None]) & (v[:, None] < v[None])).astype(float)
    elif kind == 'layer2':
        a = N // 2; C[:a, a:] = rng.random((a, N - a)) < 0.5
    elif kind == 'KR':
        a, b = N // 4, N // 4 + N // 2
        C[:a, a:b] = rng.random((a, b - a)) < 0.5; C[a:b, b:] = rng.random((b - a, N - b)) < 0.5; C[:a, b:] = 1
    return C

def measures(C):
    N = len(C); H = 0.5j * (C - C.T); lam = np.linalg.eigvalsh(H); lp = lam[lam > 1e-9 * lam.max()]
    I = (C @ C) * C                                                     # elements strictly between related pairs
    n = [int(np.sum((C > 0) & (I == k))) for k in range(3)]
    return dict(N=N, relations=int(C.sum()), links=n[0], N1=n[1], N2=n[2], S_BD=2 * (N - 2 * n[0] + 4 * n[1] - 2 * n[2]),
                trW=float(lp.sum()), Gamma=float(-np.log(lp).sum()), rank_pos=int(len(lp)), top10=[float(x) for x in np.sort(lp)[::-1][:10]])

PLAN = dict(Ns=(64, 128, 256, 512, 1024), samples=8, seed=20261225, kinds=('sprinkle', 'layer2', 'KR'))
if __name__ == '__main__' and sys.argv[1:] == ['run']:
    t0 = time.process_time(); out = dict(plan=PLAN, runs={})
    for N in PLAN['Ns']:
        for kind in PLAN['kinds']:
            for s in range(PLAN['samples']):
                rng = np.random.default_rng([PLAN['seed'], N, PLAN['kinds'].index(kind), s])
                out['runs'][f'{kind}_N{N}_s{s}'] = dict(kind=kind, seed=s, **measures(order(kind, N, rng)))
        print(N, round(time.process_time() - t0, 1), flush=True)
    out['cpu_s'] = time.process_time() - t0
    Path('results/EX-GC187').mkdir(parents=True, exist_ok=True)
    json.dump(out, open('results/EX-GC187/EX-GC187_results.json', 'w'), indent=1)
