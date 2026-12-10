"""EX-GC134 separate recompute. Different route from the scorer: PV weights re-solved by least squares from the supertrace
conditions (not read from the records), per-flavour LNO costs summed from raw W arrays with each cell's uniform record
matched by recomputing the profile, static response by GC129's 3 x 3 Lagrange-multiplier route (exgc129_recompute logic,
re-implemented per Lt), and Aitken estimates. Shared dependency: raw records and the engine. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc127s2 as E, exgc129_recompute as R0, exgc134 as M


def main():
    recs = []
    for d in M.OLD + [M.REC]: recs += [json.loads(p.read_text()) for p in sorted(d.glob('*.json'))]
    cfg = {(r['label'], round(r['A'], 12), r['Lt']): np.array(r['W']) for r in recs if r['kind'] == 'cfg'}
    uni = {(r['label'], round(r['A'], 12), r['Lt']): np.array(r['W']) for r in recs if r['kind'] == 'uni'}
    w = R0.weights(recs[0]['masses'])

    def cost(lab, A, lt):
        per = cfg[(lab, A, lt)].copy()
        for f in E.profile(A, K.LZ):
            key = round(float(f), 12) if lab in K.SIGNED else round(abs(float(f)), 12); per -= uni[(lab, key, lt)] / K.LZ
        return float(w @ per) / (K.LZ * lt ** 3)

    V = np.array([[1, -1, 0], [1, -1 / 3, -1 / 3], [-1 / 3, 1, -1 / 3]]); B = V[:2].T; Y = np.linalg.lstsq(B, V.T, rcond=None)[0].T
    rows = np.array([[y[0] ** 2, 2 * y[0] * y[1], y[1] ** 2] for y in Y]); out = {}
    for lt in (12, 14, 16, 18, 20):
        T5 = cost('tt', 0.05, lt); c = np.array([cost(x, 0.05, lt) / T5 for x in ('CN', 'CI', 'NI')])
        a, bb, cc = np.linalg.solve(rows, c); y = np.linalg.solve(np.array([[a, bb], [bb, cc]]), -B.T @ np.array([1, 0, 0])); v = B @ y
        out[lt] = dict(K=T5 / (4 * np.sin(np.pi / K.LZ) ** 2 * 0.05 ** 2 / 4), kCN=c[0], kCI=c[1], kNI=c[2], r_G=-v[0], gamma=-v[2] / v[0],
                       g_TT=cost('tt', 0.6, lt) / (144 * T5))
    ait = lambda k: (lambda a, b, c: c - (c - b) ** 2 / (c - 2 * b + a))(out[16][k], out[18][k], out[20][k])
    res = dict(sequence=out, aitken={k: ait(k) for k in out[20]}, weights_lstsq=w.tolist())
    (M.OUT / 'EX-GC134_recompute.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); print(json.dumps(res, indent=1, default=float))


if __name__ == '__main__':
    main()
