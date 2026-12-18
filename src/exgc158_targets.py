"""EX-GC158 continuum targets (src/exgc155_cont.py, physical units, masses s x (0.3-1.2)):
  main: transverse 2, ripple length 8, 16, 32, 64 at two cutoffs; readings: transverse 4 (L 8-32), transverse 8 (L 8,16),
  and mass scale s = 2 at transverse 4 (the large-box direction).  Writes results/EX-GC158/targets.json (merging); keys are
  the base masses 0.3-1.2 (the physical mass is s x key).
    python src/exgc158_targets.py main|t4|t8|s2        CVM, our construction."""
import os, sys, json
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc155_cont as C
BASE = [0.3, 0.6, 0.9, 1.2]
SETS = {'main': [(L, 2., 1., Lam, zf) for Lam, zf in ((6., 4.), (8., 6.)) for L in (8., 16., 32., 64.)],
        't4': [(L, 4., 1., 6., 4.) for L in (8., 16., 32.)], 't8': [(L, 8., 1., 6., 4.) for L in (8., 16.)],
        's2': [(L, 4., 2., 8., 4.) for L in (8., 16., 32.)]}


def one(a):
    L, Lt, s, m, Lam, zf = a; P = C.D_cont(L, Lt, s * m, Lam, zf); return a, 2 * (P[2] - P[1])


if __name__ == '__main__':
    jobs = [(L, Lt, s, m, Lam, zf) for (L, Lt, s, Lam, zf) in SETS[sys.argv[1]] for m in BASE]
    o = ROOT / 'results/EX-GC158/targets.json'; o.parent.mkdir(parents=True, exist_ok=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 3))) as p:
        for (L, Lt, s, m, Lam, zf), v in p.imap(one, jobs):
            T = json.loads(o.read_text()) if o.exists() else {}
            T.setdefault(f"L{L}_Lt{Lt}_s{s}_Lam{Lam}_z{zf}", {})[str(m)] = v; o.write_text(json.dumps(T, indent=1) + '\n'); print(L, Lt, s, m, Lam, zf, v, flush=True)
