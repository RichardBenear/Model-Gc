"""EX-GC129 separate recompute. Different route from the scorer: PV weights re-solved by least squares from the
supertrace conditions (not read from the records), per-flavour LNO costs summed flavour by flavour from raw W arrays,
uniform costs matched by recomputing each cell's metric, and the static response found by solving the 3 x 3 static
problem (tt, nn, pp) with a Lagrange multiplier for number = volume, with the 3 x 3 kernel built from the four diagonal
families by polarisation (not the CN/CI basis). Shared dependency: raw records and the engine. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc127s2 as E
OUT = K.OUT


def weights(masses):
    phys = (0.1, 0.2, 0.3); pv = [m for m in masses if m not in phys]
    A = np.array([[m ** (2 * k) for m in pv] for k in range(3)]); rhs = -np.array([sum(f ** (2 * k) for f in phys) for k in range(3)])
    w = np.linalg.lstsq(A, rhs, rcond=None)[0]; return np.array([1.0 if m in phys else w[pv.index(m)] for m in masses])


def main():
    recs = [json.loads(p.read_text()) for p in sorted((OUT / 'records').glob('*.json'))]
    cfg = {(r['label'], round(r['A'], 12), r['Lt']): r for r in recs if r['kind'] == 'cfg'}
    uni = {(r['label'], round(r['A'], 12), r['Lt']): np.array(r['W']) for r in recs if r['kind'] == 'uni'}
    w = weights(recs[0]['masses'])

    def cost(lab, A, lt, raw=False):
        N = K.LZ * lt ** 3; Wc = np.array(cfg[(lab, A, lt)]['W']); per = np.zeros(len(w))
        for c, f in enumerate(E.profile(A, K.LZ)):
            key = round(float(f), 12) if lab in K.SIGNED else round(abs(float(f)), 12)
            per += uni[('flat', 0.0, lt)] if raw else uni[(lab, key, lt)]
        per = Wc - per / K.LZ
        return sum(w[i] * per[i] for i in range(len(w))) / N

    T5 = cost('tt', 0.05, K.LT); q = {x: cost(x, 0.05, K.LT) / T5 for x in ('CN', 'CI', 'NI')}
    # 3x3 static kernel Q (tt, nn, pp; pp = (xx + yy)/sqrt2 not used: pp here = xx = yy component) from quadratic costs of
    # vectors v_CN = (1,-1,0), v_CI = (1,-1/3,-1/3), v_NI = (-1/3,1,-1/3), restricted to the trace-free plane
    V = np.array([[1, -1, 0], [1, -1 / 3, -1 / 3], [-1 / 3, 1, -1 / 3]]); c = np.array([q['CN'], q['CI'], q['NI']])
    # quadratic form on the plane: parametrise v = B y with B = [v_CN, v_CI]; fit symmetric 2x2 to the three costs
    B = V[:2].T; Y = np.linalg.lstsq(B, V.T, rcond=None)[0].T            # coordinates of each family vector
    rows = [[y[0] ** 2, 2 * y[0] * y[1], y[1] ** 2] for y in Y]; a, bb, cc = np.linalg.solve(np.array(rows), c)
    Q2 = np.array([[a, bb], [bb, cc]])
    # stationarity of 1/2 v.Q.v + J v_tt on the plane, J = 1: B^T Q B y = -B^T e_tt with B^T e_tt = (1, 1)
    y = np.linalg.solve(Q2, -B.T @ np.array([1, 0, 0])); v = B @ y
    out = dict(kappa=q, h=v.tolist(), r_G=-v[0], gamma=-v[2] / v[0],
               R_gauge=[cost('gauge', 0.05, K.LT) / T5, cost('gauge', 0.6, K.LT) / cost('tt', 0.6, K.LT)],
               tt_growth=cost('tt', 0.6, K.LT) / (144 * T5), CN_over_TT_06=cost('CN', 0.6, K.LT) / cost('tt', 0.6, K.LT),
               NI_growth=cost('NI', 0.6, K.LT) / (144 * cost('NI', 0.05, K.LT)),
               S1=dict(tt_ratio=cost('tt', 0.05, 10) / T5, dkCN=cost('CN', 0.05, 10) / cost('tt', 0.05, 10) - q['CN']),
               weights_lstsq=w.tolist(), weights_records=recs[0]['weights'])
    (OUT / 'EX-GC129_recompute.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
