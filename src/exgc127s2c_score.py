"""EX-GC127 Stage 2c scorer (frozen in spec/EX-GC127_stage2c_plan.md) -> results/EX-GC127/stage2c/results.json. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc127s2c as B
rec = B.load(); N = B.LZ * B.LT ** 3; tot = lambda r: float(np.dot(r['weights'], r['W'])); rows = {}
for A in B.AMPS:
    try:
        g, t = B.lno(rec, 'gauge', A), B.lno(rec, 'tt', A)
    except KeyError:
        continue
    rows[A] = dict(A=A, gauge_LNO=g, tt_LNO=t, R=g / t, tt_LNO_over_A2=t / A ** 2, gauge_LNO_over_A2=g / A ** 2,
                   gauge_raw=(tot(rec[('cfg', 'gauge', A)]) - tot(rec[('cfg', 'flat', 0.0)])) / N,
                   tt_raw=(tot(rec[('cfg', 'tt', A)]) - tot(rec[('cfg', 'flat', 0.0)])) / N)
res = dict(rows=list(rows.values()), G0=json.loads((B.OUT / 'G0c.json').read_text()))
r0 = rows.get(0.05, {}).get('R')
res['N1'] = dict(R005=r0, passed=bool(r0 is not None and abs(r0) <= 0.03))
dev = {A: rows[A]['R'] - r0 for A in (0.2, 0.5) if A in rows and r0 is not None}
res['N2'] = dict(dev=dev, passed=bool(len(dev) == 2 and all(abs(v) <= 0.02 for v in dev.values())))
res['N3'] = dict(passed=bool(len(rows) == 3 and all(r['tt_LNO'] > 0 for r in rows.values())))
(B.OUT / 'results.json').write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
