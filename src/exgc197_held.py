"""EX-GC197 Amendment 1: held-out check of the box-corrected forecasts.  Box 40 (N 1600), masses .15 and .3, new seeds.  python src/exgc197_held.py S | score"""
import sys, time, json
import exgc197 as g                                                       # first: sets one thread per worker
import numpy as np
from multiprocessing import Pool
from exgc197_box import E_box, J_box
from exgc197_score import jack
g.NF, g.MS = 1600, (.15, .3); B = 40.
def one(s): return g.flat(200000 + s)
if __name__ == '__main__':
    if sys.argv[1] != 'score':
        S = int(sys.argv[1]); t = time.time()
        with Pool(4) as p: r = p.map(one, range(S), chunksize=2)
        bl = np.array_split(np.arange(S), min(S, 50))
        if S >= 50: np.savez_compressed(g.OUT / 'held.npz', C=np.array([np.mean([r[i][0] for i in b], 0) for b in bl]), Pi=np.array([np.mean([r[i][1] for i in b], 0) for b in bl]), S=S)
        print('held', S, 'core-h', round(4 * (time.time() - t) / 3600, 4))
    else:
        z = np.load(g.OUT / 'held.npz'); C, Pi = z['C'], z['Pi']; k = 2 * np.pi * np.arange(4) / B; ts = (np.arange(g.NB - 2) + 1) * .5; V = {}
        k0, ks = jack(lambda c: np.log(np.abs(c[..., :-2])) - 2 * np.log(np.abs(c[..., 1:-1])) + np.log(np.abs(c[..., 2:])), C); zs = k0 / ks; w = (ts >= 2.5) & (ts <= 10)
        V['A1a'] = dict(min_z=zs[:, :, w].min(-1).tolist(), n=int(zs[:, :, w].size), z_t1=zs[:, :, 1].tolist(), ok=bool(zs[:, :, w].min() >= -3.5 and zs[:, :, 1].max() < -5))
        E, Es = jack(lambda c: np.log(c[..., 8] / c[..., 16]) / 4, C); Eb = np.array([E_box(m, k, B) for m in g.MS]); V['A1b'] = dict(E=E.tolist(), se=Es.tolist(), ratio_box=(E / Eb).tolist(), ratio_open=(E / np.array([np.hypot(m, k) for m in g.MS])).tolist(), ok=bool((np.abs(E / Eb - 1) < .02).all()))
        J, Js = jack(lambda p: 24 * np.pi * np.array(g.MS)[:, None] ** 4 * (p[:, :1] - p[:, 1:]) / k[1:] ** 2, Pi); Jb = np.array([[J_box(m, j, B) for j in (1, 2, 3)] for m in g.MS]); V['A1c'] = dict(J=J.tolist(), se=Js.tolist(), J_box=Jb.tolist(), ratio=(J / Jb).tolist(), ok=bool((np.abs(J - Jb) < .08 * Jb + 3 * Js).all()))
        (g.OUT / 'EX-GC197_held_score.json').write_text(json.dumps(V, indent=1)); print(json.dumps(V))
