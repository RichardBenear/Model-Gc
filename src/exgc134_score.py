"""EX-GC134 scorer (registered forecasts C1-C6 of spec/EX-GC134_plan.md, frozen before production). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc129_score as S, exgc134 as M
OUT = M.OUT


def quantities(rec, lt):
    d = lambda lab, A: K.dW(rec, lab, A, lt); T5 = d('tt', 0.05); q = dict(Lt=lt, K=M.K_planar(rec, lt), kCN=d('CN', 0.05) / T5)
    if ('cfg', 'CI', 0.05, lt) in rec:
        q.update(kCI=d('CI', 0.05) / T5, kNI=d('NI', 0.05) / T5); st = S.static(q['kCN'], q['kCI'], q['kNI'])
        q.update(r_G=st['r_G'], gamma=st['gamma'], nn_over_tt=st['nn_over_tt'])
    if ('cfg', 'tt', 0.6, lt) in rec: q['g_TT'] = d('tt', 0.6) / (144 * T5)
    return q


def aitken(a, b, c):
    den = c - 2 * b + a; return float(c - (c - b) ** 2 / den) if den != 0 else float('nan')


def main():
    rec = M.load(); Q = {lt: quantities(rec, lt) for lt in (10, 12, 14, 16, 18, 20)}
    lin = json.loads((OUT / 'linear_reference.json').read_text()); g0 = json.loads((OUT / 'G0.json').read_text())
    X = lambda k, lt: Q[lt][k]; ch = lambda k, a, b: abs(X(k, a) - X(k, b))
    c1 = {k: dict(d20_18=ch(k, 20, 18), d16_14=ch(k, 16, 14)) for k in ('K', 'r_G', 'kCN', 'g_TT')}
    for k in c1: c1[k]['shrinks'] = bool(c1[k]['d20_18'] < c1[k]['d16_14'])
    sc = dict(
        G0=g0,
        C1=dict(**c1, passed=all(v['shrinks'] for v in c1.values())),
        C2=dict(K_ratio_minus_1=X('K', 20) / X('K', 18) - 1, dkCN=X('kCN', 20) - X('kCN', 18),
                passed=bool(abs(X('K', 20) / X('K', 18) - 1) <= 0.005 and abs(X('kCN', 20) - X('kCN', 18)) <= 0.005)),
        C3=dict(r_G=X('r_G', 20), u=ch('r_G', 20, 18), passed=bool(abs(X('r_G', 20) - 1) <= 0.03)),
        C4=dict(g_TT=X('g_TT', 20), u=ch('g_TT', 20, 18), passed=bool(abs(X('g_TT', 20) - 1) <= 0.02)),
        C5=dict(gamma=X('gamma', 20), kCN=X('kCN', 20), passed=bool(abs(X('gamma', 20) - 1) <= 0.03 and abs(X('kCN', 20)) <= 0.03)),
        C6=dict(K_rel=X('K', 20) / lin['K_ref'] - 1, dkappa={x: X('k' + x, 20) - lin['kappa'][x] for x in ('CN', 'CI', 'NI')},
                dr_G=X('r_G', 20) - lin['static']['r_G']))
    c6 = sc['C6']; c6['passed'] = bool(abs(c6['K_rel']) <= 0.005 and max(abs(v) for v in c6['dkappa'].values()) <= 0.01 and abs(c6['dr_G']) <= 0.015)
    rep = dict(sequence=Q, estimate={k: dict(value=X(k, 20), u=ch(k, 20, 18), aitken=aitken(X(k, 16), X(k, 18), X(k, 20)))
                                     for k in ('K', 'kCN', 'kCI', 'kNI', 'r_G', 'gamma', 'g_TT')},
               linear=dict(kappa=lin['kappa'], static=lin['static'], K_ref=lin['K_ref']),
               cpu_h_new=sum(r['cpu_s'] for k, r in rec.items() if k[3] in M.NEW_LT) / 3600)
    sc['reported'] = rep
    (OUT / 'EX-GC134_results.json').write_text(json.dumps(sc, indent=1, default=float) + '\n')
    print(json.dumps({k: v for k, v in sc.items() if k != 'reported'}, indent=1, default=float))


if __name__ == '__main__':
    main()
