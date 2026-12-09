"""EX-GC129 post hoc grid diagnostic (logged before running, not scored): static set (TT, CN, CI, NI at A 0.05) and TT at
A 0.6 on the transverse grid Lt 14, same engine and LNO, to see whether the P3 (one G), N2 (TT growth) and S1 misses
move with the grid. CVM, our construction.      python src/exgc129_posthoc.py run [stop_h]"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc129_score as S
OUT = K.OUT / 'posthoc_Lt14'; LT = 14
CFG = [('tt', 0.05, LT), ('CN', 0.05, LT), ('CI', 0.05, LT), ('NI', 0.05, LT), ('tt', 0.6, LT)]


def jobs():
    J = [('cfg', lab, A, lt) for lab, A, lt in CFG]
    return J + [('uni', 'flat', 0.0, LT)] + sorted({('uni', lab, f, lt) for lab, A, lt in CFG for f in K.shapes(lab, A)})


def run(stop_h):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True); used = 0.0
    todo = [j for j in jobs() if not (REC / K.name(j)).exists()]
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(K.job, todo):
            j = (res['kind'], res['label'], res['A'], res['Lt']); (REC / K.name(j)).write_text(json.dumps(res) + '\n')
            used += res['cpu_s'] / 3600; print(K.name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP', flush=True); pool.terminate(); return


def summary():
    rec = {(r['kind'], r['label'], round(r['A'], 12), r['Lt']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
    d = lambda lab, A: K.dW(rec, lab, A, LT); T5 = d('tt', 0.05); kap = {x: d(x, 0.05) / T5 for x in ('CN', 'CI', 'NI')}
    st = S.static(kap['CN'], kap['CI'], kap['NI'])
    out = dict(Lt=LT, kappa=kap, static=st, tt_growth=d('tt', 0.6) / (144 * T5), K_planar=T5 / (4 * np.sin(np.pi / K.LZ) ** 2 * 0.05 ** 2 / 4),
               cpu_h=sum(r['cpu_s'] for r in rec.values()) / 3600)
    (OUT / 'summary.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]))
    else: summary()
