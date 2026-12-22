"""EX-GC168 scores against the frozen forecasts (spec/EX-GC168_plan.md). -> results/EX-GC168/exgc168_score.json"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc168 as E

D, R = E.D, E.RHO_EFF16
S = {n: json.loads((D / f'exgc168_search_n{n}.json').read_text()) for n in (12, 14, 16, 18, 20)}
Xs = {n: json.loads((D / f'exgc168_slab_n{n}.json').read_text()) for n in (12, 14)}
g167 = json.loads((E.ROOT / 'results/EX-GC167/exgc167_s3_n16.json').read_text())
g24 = json.loads((E.ROOT / 'results/EX-GC167/exgc167_s1_n24.json').read_text())
rc = json.loads((D / 'exgc168_recompute.json').read_text())
row = lambda n, N, rho: next(r for r in S[n]['rows'] if r['N'] == N and abs(r['rho'] - rho) < 1e-12)
B = {12: Xs[12]['B'], 14: Xs[14]['B'], 16: g167['main']['B']}
unb = {n: row(n, 8, R)['ratio'] for n in (18, 20)}
unb[24] = min(r['ratio'] for r in g24['rows'] if r['N'] == 8)
sc = dict(
    F0=dict(vac={n: S[n]['vacuum'] for n in (12, 14, 18, 20)}, pass_=all(S[n]['vacuum']['ok'] for n in (12, 14, 18, 20))),
    F1=dict(B=B, unbound_ratios=unb, pass_=bool(B[12] > 1e-3 and B[14] > 1e-3 and unb[18] >= 1 - 1e-3 and unb[20] >= 1 - 1e-3)),
    F2=dict(pass_=bool(B[12] > B[14] > B[16])),
    F3=dict(rho_pl={n: Xs[n]['slab']['rho_pl'] for n in (12, 14)},
            pass_=all(0.85 <= Xs[n]['slab']['rho_pl'] <= 0.95 for n in (12, 14))),
    F4=dict(status='NOT TESTED: the plan put N = 12, 16 in the 8-fold lowest level (Pauli violation); runs kept as invalid'),
    F5={str(n): dict(E8=row(n, 8, R)['ratio'] * 8, twoE4=2 * row(n, 4, R)['ratio'] * 4, pass_=bool(row(n, 8, R)['ratio'] * 8 < 2 * row(n, 4, R)['ratio'] * 4))
        for n in (12, 14)},
    G1=dict(diff=[abs(row(16, 8, 1.0)['ratio'] - (1 - g167['B_of_rho']['1.0'])), abs(row(16, 8, R)['ratio'] - g167['main']['ratio'])]),
    G2={str(n): Xs[n]['G2'] for n in (12, 14)},
    recompute=rc)
sc['G1']['pass_'] = bool(max(sc['G1']['diff']) < 1e-5)
for k, v in sc.items(): print(k, v)
(D / 'exgc168_score.json').write_text(json.dumps(sc, indent=1, default=float))
