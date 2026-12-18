"""EX-GC157 continuum target: D = 2 [Pi(2) - Pi(1)] on the 4 x 2^3 torus per mass, at several cutoffs
(src/exgc155_cont.py), regulator sum.  Writes results/EX-GC157/targets.json.  CVM, our construction."""
import sys, json
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc155_cont as C
BASE = [0.3, 0.6, 0.9, 1.2]; W = [1, -2, 9 / 7, -2 / 7]; CUTS = [(6., 6.), (8., 6.), (8., 8.), (10., 8.)]


def one(a):
    m, Lam, zf = a; Pi = C.D_cont(4.0, 2.0, m, Lam, zf); return a, 2 * (Pi[2] - Pi[1])


if __name__ == '__main__':
    with Pool(4) as p: R = p.map(one, [(m, Lam, zf) for Lam, zf in CUTS for m in BASE])
    d = {}
    for (m, Lam, zf), v in R: d.setdefault(f'{Lam}_{zf}', {})[str(m)] = v
    out = dict(box='4 x 2^3 (x2 x transverse)', DL=0.04, per_mass=d, regulator_sum={k: sum(w * v[str(m)] for w, m in zip(W, BASE)) for k, v in d.items()})
    out['target'] = out['regulator_sum']['8.0_8.0']
    out['note'] = 'cutoff Lam_zf; target = Lam 8, zf 8 (Lam 10 identical; Lam 6/8 at zf 6 within 2e-6). src/exgc155_cont.D_cont(4, 2, m, Lam, zf).'
    (ROOT / 'results/EX-GC157/targets.json').write_text(json.dumps(out, indent=1) + '\n'); print(out['regulator_sum'])
