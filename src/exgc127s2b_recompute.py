"""EX-GC127 Stage 2b separate recompute from raw records (cube shapes regrouped by multiplicity, weights applied after LNO,
explicit loops; no import of the driver). Shared dependencies: the records and the engine. CVM, our construction."""
import json
from collections import Counter
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parents[1] / 'results/EX-GC127/stage2b'; LZ = 64; LT = 12; N = LZ * LT ** 3
idx = {(r['kind'], r['label'], round(r['A'], 12)): r for r in (json.loads(p.read_text()) for p in (D / 'records').glob('*.json'))}
out = {}
for A in (0.05, 0.2, 0.5):
    e = {}
    for lab in ('gauge', 'tt'):
        r = idx.get(('cfg', lab, A))
        if r is None: break
        cnt = Counter(round(abs(x), 12) for x in A * np.sin(2 * np.pi * (np.arange(LZ) + 0.5) / LZ)); s = 0.0
        for j, w in enumerate(r['weights']):
            s += w * (r['W'][j] - sum(c * idx[('uni', lab, f)]['W'][j] for f, c in cnt.items()) / LZ)
        e[lab] = s / N
    if len(e) == 2: out[A] = dict(R=e['gauge'] / e['tt'], gauge=e['gauge'], tt=e['tt'])
(D / 'recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
