"""EX-GC129 scorer (registered forecasts of spec/EX-GC129_plan.md, frozen before production). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K
OUT = K.OUT; R3 = 1 / 3


def static(kCN, kCI, kNI):
    k12 = (kCI + 16 / 9 * kCN - kNI) * 3 / 8; M = np.array([[kCN, k12], [k12, kCI]]); a, b = np.linalg.solve(M, -np.ones(2))
    v = a * np.array([1, -1, 0]) + b * np.array([1, -R3, -R3]); return dict(k12=k12, h=v.tolist(), r_G=-v[0], gamma=-v[2] / v[0], nn_over_tt=v[1] / v[0])


def main():
    rec = K.load(); d = lambda lab, A, lt=K.LT, raw=False: K.dW(rec, lab, A, lt, raw)
    T5, T6 = d('tt', 0.05), d('tt', 0.6); kap = {x: d(x, 0.05) / T5 for x in ('CN', 'CI', 'NI', 'gauge')}
    st = static(kap['CN'], kap['CI'], kap['NI'])
    raw = {x: d(x, 0.05, raw=True) / d('tt', 0.05, raw=True) for x in ('CN', 'CI', 'NI')}; st_raw = static(raw['CN'], raw['CI'], raw['NI'])
    R5, R6 = kap['gauge'], d('gauge', 0.6) / T6
    n2 = T6 / (144 * T5) - 1; n3 = d('CN', 0.6) / T6; n4 = d('NI', 0.6) / (144 * d('NI', 0.05))
    T10 = d('tt', 0.05, 10); kCN10 = d('CN', 0.05, 10) / T10
    g0 = json.loads((OUT / 'G0.json').read_text())
    sc = dict(
        G0=dict(rel=g0['rel'], K_planar=g0['K_planar'], K_ref=g0['K_ref'], passed=g0['passed']),
        S1=dict(tt_ratio=T10 / T5, dkCN=kCN10 - kap['CN'], passed=bool(abs(T10 / T5 - 1) <= 0.02 and abs(kCN10 - kap['CN']) <= 0.01)),
        P1=dict(r_G=st['r_G'], passed=bool(st['r_G'] > 0)),
        P2=dict(gamma=st['gamma'], passed=bool(abs(st['gamma'] - 1) <= 0.03)),
        P3=dict(r_G=st['r_G'], passed=bool(abs(st['r_G'] - 1) <= 0.03)),
        P4=dict(kCN=kap['CN'], passed=bool(abs(kap['CN']) <= 0.03)),
        N1=dict(R005=R5, R06=R6, passed=bool(abs(R5) <= 0.05 and abs(R6 - R5) <= 0.02)),
        N2=dict(tt_ratio_minus_1=n2, passed=bool(abs(n2) <= 0.02)),
        N3=dict(CN_over_TT_06=n3, passed=bool(abs(n3) <= 0.03)),
        N4=dict(NI_growth=n4, EH=1.0453533783887803, passed=bool(abs(n4 - 1.0453533783887803) <= 0.02)),
        reported=dict(kappa=kap, kappa_EH=dict(CN=0, CI=5 / 9, NI=-1 / 3), static=st, raw_kappa=raw, raw_static=st_raw,
                      dW=dict(tt005=T5, tt06=T6, **{f'{x}{A}': d(x, A) for x, A in (('gauge', 0.05), ('gauge', 0.6), ('CN', 0.05), ('CN', 0.6),
                                                                                       ('CI', 0.05), ('NI', 0.05), ('NI', 0.6))}),
                      raw_dW={f'{x}{A}': d(x, A, raw=True) for x, A in (('tt', 0.05), ('tt', 0.6), ('gauge', 0.05), ('gauge', 0.6), ('CN', 0.05), ('CN', 0.6), ('CI', 0.05), ('NI', 0.05), ('NI', 0.6))},
                      cpu_h=sum(r['cpu_s'] for r in rec.values()) / 3600))
    (OUT / 'EX-GC129_results.json').write_text(json.dumps(sc, indent=1, default=float)); print(json.dumps(sc, indent=1, default=float))


if __name__ == '__main__':
    main()
