"""EX-GC155 continuum targets for every lattice config (src/exgc155_cont.py), D = 2 [Pi(2) - Pi(1)] per |mass| in
physical units, regulator sums by the scorer.  Physical boxes: A8 (8, 8^3), S (8, 4^3), W{L} (L, 8^3).
    python src/exgc155_targets.py [Lam] [zf]      -> results/EX-GC155/targets_Lam{Lam}_z{zf}.json
CVM, our construction."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc155_cont as C
BASE = [0.3, 0.6, 0.9, 1.2]
BOX = {'S': (8.0, 4.0), 'W16': (16.0, 8.0), 'W32': (32.0, 8.0), 'W64': (64.0, 8.0)}   # A8 = W8 = EX-GC154 cubic box 8


def one(a):
    box, m, Lam, zf = a; L, Lt = BOX[box]; Pi = C.D_cont(L, Lt, m, Lam, zf); return a, 2 * (Pi[2] - Pi[1])


if __name__ == '__main__':
    Lam, zf = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0, float(sys.argv[2]) if len(sys.argv) > 2 else 4.0
    boxes = sys.argv[3].split(',') if len(sys.argv) > 3 else list(BOX); t0 = time.time()
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as p: R = p.map(one, [(b, m, Lam, zf) for b in boxes for m in BASE])
    out = {b: {str(m): v for (bb, m, _, _), v in R if bb == b} for b in boxes}
    o = ROOT / 'results/EX-GC155' / f'targets_Lam{Lam}_z{zf}.json'; o.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(o.read_text()) if o.exists() else {}; old.update(out); o.write_text(json.dumps(old, indent=1) + '\n')
    W = [1, -2, 9 / 7, -2 / 7]
    print({b: sum(w * out[b][str(m)] for w, m in zip(W, BASE)) for b in out}, round(time.time() - t0), 's')
