"""EX-GC110 scorer (frozen predictions in spec/EX-GC110_plan.md). Reads results/EX-GC110/records -> EX-GC110_results.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC110'
MU = 0.05
SPEC = dict(A=((1.0, +1), (3.0, +1), (math.sqrt(5.0), -2)), B=((1.0, +1), (2.0, +1), (math.sqrt(2.5), -2)))
R = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(round(r['m'], 9), r['L'], r['a'], r['q'])] = r


def D(m, L, a, q):
    x = R[(round(m, 9), L, a, q)]['x']['Pi']; u = R[(round(m, 9), L, a, 0.02)]['uni']['Pi']
    return (x - u) / q ** 2


def KN(s, L, a, q=0.02):
    return sum(w * D(f * MU, L, a, q) for f, w in SPEC[s])


res = dict(K_N={}, single_m005={})
for s in SPEC:
    for a, Ls in ((0.8, (20, 24, 28)), (0.9, (20, 24, 28, 32)), (0.95, (20, 24, 28, 32))):
        for L in Ls:
            try: res['K_N'][f'{s}_a{a:g}_L{L}'] = KN(s, L, a)
            except KeyError: pass
    for L in (24, 28, 32):
        try: res['K_N'][f'{s}_a0.9_L{L}_q0.01'] = KN(s, L, 0.9, 0.01)
        except KeyError: pass
K = res['K_N']
# S1
g = json.loads((ROOT / 'results/EX-GC109/records/m0.050000_L20_a0.8.json').read_text())['lapse']
mine = R[(0.05, 20, 0.8, 0.02)]
s1a = max(abs(mine['x']['Pi'] / g['x']['Pi'] - 1), abs(mine['uni']['Pi'] / g['uni']['Pi'] - 1))
s1b = max(max(r['x']['imag'], r.get('uni', {'imag': 0})['imag']) for r in R.values())
sing = [D(0.05, 32, 0.9, 0.02), D(0.05, 32, 0.95, 0.02), D(0.05, 28, 0.8, 0.02)]
s1c = (max(sing) - min(sing)) / abs(np.mean(sing))
res['S1'] = dict(a=s1a, b=s1b, c=s1c, single=sing, pass_=bool(s1a <= 1e-12 and s1b <= 1e-12 and s1c <= 1e-4))
# P1: a = 0.8 change ratio
P1 = {}
for s in SPEC:
    P1[s] = (K[f'{s}_a0.8_L28'] - K[f'{s}_a0.8_L24']) / (K[f'{s}_a0.8_L24'] - K[f'{s}_a0.8_L20'])
res['P1'] = dict(ratio=P1, pass_=all(0.30 <= v <= 0.40 for v in P1.values()))
# P2
bound = dict(A=0.003, B=0.01); P2 = {}
for s in SPEC:
    P2[s] = dict(L28_32=abs(K[f'{s}_a0.9_L32'] / K[f'{s}_a0.9_L28'] - 1), a90_a95=abs(K[f'{s}_a0.95_L32'] / K[f'{s}_a0.9_L32'] - 1))
res['P2'] = dict(rel=P2, pass_=all(max(v.values()) <= bound[s] for s, v in P2.items()))
# P3
ratio = K['A_a0.9_L32'] / K['B_a0.9_L32']
res['P3'] = dict(KN_A=K['A_a0.9_L32'], KN_B=K['B_a0.9_L32'], ratio=ratio, continuum=3.819,
                 pass_=bool(res['P2']['pass_'] and K['A_a0.9_L32'] > 0 and K['B_a0.9_L32'] > 0 and 3.67 <= ratio <= 3.97))
# P4
P4 = {}
for s in SPEC:
    Rq = {L: K[f'{s}_a0.9_L{L}_q0.01'] / K[f'{s}_a0.9_L{L}'] for L in (24, 28, 32)}
    P4[s] = dict(ratio=Rq, change_28_32=abs(Rq[32] / Rq[28] - 1))
res['P4'] = dict(by_spec=P4, pass_=all(v['change_28_32'] <= 0.003 for v in P4.values()))
# reported: fitted d from successive-change ratios, K_N / mu^2
fit = {}
for s in SPEC:
    for a in (0.8, 0.9, 0.95):
        Ls = [L for L in (20, 24, 28, 32) if f'{s}_a{a:g}_L{L}' in K]; d = [K[f'{s}_a{a:g}_L{L2}'] - K[f'{s}_a{a:g}_L{L1}'] for L1, L2 in zip(Ls, Ls[1:])]
        fit[f'{s}_a{a:g}'] = dict(changes=d, ratios=[d2 / d1 for d1, d2 in zip(d, d[1:])],
                                  d_fit=[-math.log(abs(d2 / d1)) / 4 for d1, d2 in zip(d, d[1:])])
res['reported'] = dict(convergence=fit, KN_over_mu2={s: K[f'{s}_a0.9_L32'] / MU ** 2 for s in SPEC},
                       cpu_h=sum(r['cpu_s'] for r in R.values()) / 3600, n_records=len(R))
(OUT / 'EX-GC110_results.json').write_text(json.dumps(res, indent=1) + '\n')
for k in ('S1', 'P1', 'P2', 'P3', 'P4'): print(k, res[k]['pass_'], {kk: v for kk, v in res[k].items() if kk != 'pass_'})
print(json.dumps(res['reported'], indent=1))
