"""EX-GC196 production (plan frozen in explore/LOG.md, amendment 1).  python src/exgc196_run.py <R1|R2|R3|R4> [N]
Saves the paired differences (dW and six local quantities) per sample to results/EX-GC196/<arm>_N<N>.npz."""
import sys, time, json, platform
from pathlib import Path
from multiprocessing import Pool
import numpy as np, exgc196 as e
ARM = {'R1': (.5, 1, {500: 8000, 1000: 10000, 2000: 8000, 4000: 5000}), 'R2': (.8, 1, {1000: 3000, 2000: 3000, 4000: 3000}), 'R3': (.8, 2, {2000: 6000, 4000: 6000}), 'R4': (.5, 1, {1000: 1000, 2000: 1000, 4000: 1000})}
def one(a):
    arm, N, eps, n, s = a; t = time.process_time(); u = np.random.default_rng([196, int(arm[1]), N, s]).random((N, 2)); P0, B0 = e.points(u, 0, n); f = e.observables(P0, B0, 0, n)[0]
    if arm == 'R4': g, nf, A, c = e.observables(P0, B0, eps, n, flip=False)         # same flat points and links, only the lengths are stretched
    else: g, nf, A, c = e.observables(*e.points(u, eps, n), eps, n)
    return np.r_[g - f, nf, A / N, c, time.process_time() - t]
def main(arm, only=None):
    eps, n, NS = ARM[arm]; out = Path('results/EX-GC196'); out.mkdir(parents=True, exist_ok=True)
    with Pool(4) as p:
        for N, S in NS.items():
            if only and N != only: continue
            t = time.time(); r = np.array(p.map(one, [(arm, N, eps, n, s) for s in range(S)], chunksize=20))
            np.savez_compressed(out / f'{arm}_N{N}.npz', d=r[:, :7].astype(np.float32), meta=json.dumps(dict(arm=arm, N=N, eps=eps, n=n, S=S, flips=r[:, 7].mean(), area=r[:, 8].mean(), clipped=r[:, 9].mean(), cpu_s=r[:, 10].sum(), python=platform.python_version(), numpy=np.__version__))); print(arm, N, S, 'wall', round(time.time() - t, 1), 'cpu', round(r[:, 10].sum(), 1), flush=True)
if __name__ == '__main__': main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else None)
