"""EX-GC127 Stage 2 scorer (frozen predictions in spec/EX-GC127_stage2_plan.md) -> results/EX-GC127/stage2/results.json.
Per site, PV-weighted: dW_raw(A) = [W(A) - W(flat)]/N; dW_LNO(A) = [W(A) - sum_c W_uni(g_c)/Lz]/N (each cube's uniform
vacuum on the same box). R(A) = dW_LNO(gauge)/dW_LNO(tt). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc127s2 import LT, LZS, AMPS, profile, OUT
REC = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); REC[(r['kind'], r['Lz'], r['label'], round(r['A'], 12))] = float(np.dot(r['weights'], r['W']))


def get(kind, Lz, lab, A): return REC.get((kind, Lz, lab, round(float(A), 12)))


def lno(Lz, lab, A):
    N = Lz * LT ** 3; W = get('cfg', Lz, lab, A); us = [get('uni', Lz, lab, round(abs(float(f)), 12)) for f in profile(A, Lz)]
    if W is None or None in us: return None
    return (W - sum(us) / Lz) / N, (W - get('cfg', Lz, 'flat', 0.0)) / N


res = dict(rows=[])
for Lz in LZS:
    for A in AMPS:
        g, t = lno(Lz, 'gauge', A), lno(Lz, 'tt', A)
        if g is None or t is None: continue
        res['rows'].append(dict(Lz=Lz, A=A, gauge_LNO=g[0], gauge_raw=g[1], tt_LNO=t[0], tt_raw=t[1], R=g[0] / t[0],
                                tt_LNO_over_A2=t[0] / A ** 2, gauge_raw_over_tt_raw=g[1] / t[1]))
rows = {(r['Lz'], r['A']): r for r in res['rows']}
N1 = {Lz: rows[(Lz, 0.05)]['R'] for Lz in LZS if (Lz, 0.05) in rows}
res['N1'] = dict(R005=N1, passed=bool(len(N1) == 2 and all(abs(v) <= 0.03 for v in N1.values())))
dev = {f'{Lz}_{A}': rows[(Lz, A)]['R'] - rows[(Lz, 0.05)]['R'] for Lz in LZS for A in AMPS[1:] if (Lz, A) in rows and (Lz, 0.05) in rows}
res['N2'] = dict(dev=dev, passed=bool(len(dev) == 2 * (len(AMPS) - 1) and all(abs(v) <= 0.02 for v in dev.values())))
tt = [r['tt_LNO'] for r in res['rows']]
res['N3'] = dict(tt_LNO=tt, passed=bool(len(tt) == 2 * len(AMPS) and all(v > 0 for v in tt)))
(OUT / 'results.json').write_text(json.dumps(res, indent=1))
for r in res['rows']: print({k: (f'{v:.4e}' if isinstance(v, float) else v) for k, v in r.items()})
print('N1', res['N1']); print('N2', res['N2']['passed'], {k: round(v, 5) for k, v in dev.items()}); print('N3', res['N3']['passed'])
