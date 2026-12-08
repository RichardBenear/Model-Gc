"""EX-GC125 separate recompute: direct cosine sums (scorer: inverse FFT), Hankel positivity by Cholesky-with-shift and
by determinants of leading minors (scorer: eigenvalues). Raw records only. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC125'; T = 64
R = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(r['m'], r['pol'], r['spin'], r['Ls'], r['n'])] = r['resp']['Pi']
res = {}
for key, (m, pol, sp, Ls) in {'spin_0.1_xy': (0.1, 'xy', 1, 12), 'spin_0.1_p': (0.1, 'p', 1, 12), 'spin_0.2_xy': (0.2, 'xy', 1, 12),
                               'hodge_0.1_xy': (0.1, 'xy', 0, 12), 'spin_0.1_xy_Ls14': (0.1, 'xy', 1, 14)}.items():
    v = [R.get((m, pol, sp, Ls, n)) for n in range(33)]
    if None in v: res[key] = None; continue
    C = {t: (v[0] + v[32] * (-1) ** t + 2 * sum(v[n] * math.cos(2 * math.pi * n * t / T) for n in range(1, 32))) / T for t in range(0, 33)}
    sg = 1 if C[4] > 0 else -1; minors = []; chol = []
    for t0 in range(4, 19, 2):
        H = sg * np.array([[C[t0 + 2 * i + 2 * j] for j in range(4)] for i in range(4)]); sc = np.abs(H).max()
        minors.append(min(np.linalg.det(H[:k, :k]) / sc ** k for k in range(1, 5)))
        try: np.linalg.cholesky(H + 1e-8 * sc * np.eye(4)); chol.append(True)
        except np.linalg.LinAlgError: chol.append(False)
    res[key] = dict(signs=[1 if C[t] > 0 else -1 for t in range(4, 31, 2)], C={t: C[t] for t in (0, 4, 8, 16, 24, 32)}, min_minor_rel=min(minors), cholesky_ok=all(chol))
(OUT / 'EX-GC125_recompute.json').write_text(json.dumps(res, indent=1) + '\n')
for k, v in res.items(): print(k, v and (v['signs'], {t: '%.3e' % c for t, c in v['C'].items()}, '%.1e' % v['min_minor_rel'], v['cholesky_ok']))
