"""EX-GC127 Stage 2 separate recompute from raw records: per-flavour sums written out (not np.dot), cube shapes regrouped
by multiplicity (not per cube), LNO energies per flavour first and then weighted; R and its amplitude dependence refitted
as R(A) = R0 + R2 A^2 (least squares) as a cross-check. Shared dependencies: the records, the engine. CVM, our construction."""
import json
from collections import Counter
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; D = ROOT / 'results/EX-GC127/stage2'; LT = 12
recs = [json.loads(p.read_text()) for p in (D / 'records').glob('*.json')]
idx = {(r['kind'], r['Lz'], r['label'], round(r['A'], 12)): r for r in recs}
out = {}
for Lz in (16, 24):
    N = Lz * LT ** 3; Rs = {}
    for A in (0.05, 0.1, 0.2, 0.3, 0.5):
        e = {}
        for lab in ('gauge', 'tt'):
            r = idx.get(('cfg', Lz, lab, A))
            if r is None: break
            f = A * np.sin(2 * np.pi * (np.arange(Lz) + 0.5) / Lz); cnt = Counter(round(abs(x), 12) for x in f); tot = 0.0
            for j, w in enumerate(r['weights']):
                u = sum(c * idx[('uni', Lz, lab, s)]['W'][j] for s, c in cnt.items()) / Lz
                tot += w * (r['W'][j] - u)
            e[lab] = tot / N
        if len(e) == 2: Rs[A] = e['gauge'] / e['tt']
    if Rs:
        a = np.array(sorted(Rs)); y = np.array([Rs[x] for x in a]); c = np.polyfit(a ** 2, y, 1)
        out[Lz] = dict(R=Rs, fit_R0=c[1], fit_R2=c[0])
(D / 'recompute.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
