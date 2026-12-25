"""EX-GC193 post hoc (NOT forecast). (a) H4 at g small enough that g*T << 1; (b) H5 with controls further below threshold
(the registered control, hop 0.40 pi, has omega_max = 0.49 pi, only 2% below it) and at weaker coupling."""
import json, time
from multiprocessing import Pool
import numpy as np, exgc193 as e
def main():
    t0 = time.time(); tw = np.random.default_rng(193).uniform(0, np.pi, (4, 3)).tolist()
    A = [(h, .2, t, q, 1e-4, 60) for h in (.40, .70) for t in tw[:2] for q in 'DS']
    B = [(h, .2, t, q, g, 200) for g in (.3, .1) for h in (.10, .20, .30, .40, .60, .70, .80) for t in tw for q in 'DS' if not (g == .3 and h >= .4)]
    with Pool(4) as p: R = p.map(e.box, A + B, chunksize=1)
    a, b = R[:len(A)], R[len(A):] + [r for r in json.loads((e.OUT / 'EX-GC193_box.json').read_text())['rows'] if r['T'] == 200]
    for r in a: r['ratio'] = r['lost'] / r['pt']; print(r['hop'], r['q'], r['lost'], r['pt'], r['ratio'])
    tab = {}
    for r in b: tab.setdefault((r['g'], r['q'], r['hop']), []).append(r['excited_per_cell'])
    T = [dict(g=k[0], q=k[1], hop=k[2], mean=float(np.mean(v)), min=min(v), max=max(v)) for k, v in sorted(tab.items())]
    for x in T: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()})
    (e.OUT / 'EX-GC193_posthoc.json').write_text(json.dumps(dict(small_g=a, table=T, runs=b, wall_s=round(time.time() - t0, 1)), indent=1)); print(time.time() - t0)
if __name__ == '__main__': main()
