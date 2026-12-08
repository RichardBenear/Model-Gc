"""EX-GC126 separate recompute: direct cosine sums, leading-minor and shifted-Cholesky positivity (raw records only)."""
import json, math
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC126'; T = 64
R = {(r['m'], r['pol'], r['n']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
res = {}
for m, pol in ((0.1, 'xy'), (0.1, 'p'), (0.2, 'xy')):
    v = [R.get((m, pol, n)) for n in range(33)]
    if None in v: continue
    C = {t: (v[0] + v[32] * (-1) ** t + 2 * sum(v[n] * math.cos(2 * math.pi * n * t / T) for n in range(1, 32))) / T for t in range(33)}
    sg = 1 if C[4] > 0 else -1; mins = []; chol = True
    for t0 in range(4, 19, 2):
        H = sg * np.array([[C[t0 + 2 * i + 2 * j] for j in range(4)] for i in range(4)]); sc = np.abs(H).max()
        mins.append(min(np.linalg.det(H[:k, :k]) / sc ** k for k in range(1, 5)))
        try: np.linalg.cholesky(H + 1e-8 * sc * np.eye(4))
        except np.linalg.LinAlgError: chol = False
    res[f'{m}_{pol}'] = dict(signs=sorted(set(1 if C[t] > 0 else -1 for t in range(4, 31, 2))), Eeff16=0.5 * math.log(C[16] / C[18]),
                             C={t: C[t] for t in (4, 16, 32)}, min_minor_rel=min(mins), cholesky_ok=chol)
(OUT / 'EX-GC126_recompute.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
