"""EX-GC126 (exploratory): periodic lattice form of the GC116 spinor term V_R, then the GC125 exact spectral-weight
test rerun unchanged. The Hodge vertex places the metric perturbation h at cell centres (phase exp(i t.(y + 1/2)),
which flips sign under t -> t + 2 pi). GC116's V_R differences h between integer sites, i 2 sin(t_b/2) exp(i sum t/2),
which does not flip; their cross term is therefore not 2 pi-periodic (GC125's zone-edge jump). Consistent form: the
centred difference of the centre-placed h, i sin(t_b) exp(i sum_c t_c/2). Equal to GC116's to O(t^2).
Everything else as exgc116.VR / exgc125.respT. Plan: spec/EX-GC126_plan.md. CVM, our construction.
  python src/exgc126.py dev | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc116 as G, exgc125 as E
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC126'
VR_OLD = G.VR


def VRp(p, t, e, f1, sign=G.SIGN):
    """Periodic V_R block mapping p -> p + t (same structure as exgc116.VR)."""
    S, Lm, Rm, LR, tau = G.clifford(); e = np.asarray(e, float); t = np.asarray(t, complex)
    D = 1j * np.sin(t) * np.exp(0.5j * np.sum(t))                  # centred difference of the centre-placed h
    C = np.zeros((16, 16), complex)
    for (mu, a, b), M in LR.items():
        om = 0.5 * (D[b] * e[a, mu] - D[a] * e[b, mu]) * f1
        if om != 0: C = C + om * M
    C = sign * 0.25 * 2 * C
    pt = p + t
    inn = np.prod(np.where(tau[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)
    out = np.prod(np.where(tau[None, :, :] == 0, (1 + np.exp(-1j * pt))[:, None, :] / 2, 1), 2)
    return out[:, :, None] * C[None] * inn[:, None, :]          # phase already in D


def respTp(*a, **k):
    G.VR = VRp
    try: return E.respT(*a, **k)
    finally: G.VR = VR_OLD


T0 = 64; LS = 12
SERIES = [(0.1, 'xy'), (0.1, 'p'), (0.2, 'xy')]


def jobs(): return [(m, pol, n) for m, pol in SERIES for n in range(T0 // 2 + 1)]
def name(j): return f"ct_m{j[0]:.6f}_{j[1]}_s1_Ls{LS}_T{T0}_n{j[2]:02d}.json"


def job(j):
    m, pol, n = j; t0 = time.process_time(); res = respTp(m, LS, T0, 2 * np.pi * n / T0, X.INV['xy'] if pol == 'xy' else E.EP)
    return dict(m=m, pol=pol, spin=1, Ls=LS, T=T0, n=n, vertex='periodic', resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name((r['m'], r['pol'], r['n']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name((r['m'], r['pol'], r['n'])), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'dev':
    rng = np.random.default_rng(1); p = rng.uniform(0, 2 * np.pi, (5, 4)); e = X.INV['xy']
    for tv in ([0, 0, 0, 1e-3], [0, 0, 0, 0.05], [1e-3, 0, 0, 1e-3]):
        a, b = VR_OLD(p, np.array(tv), e, 0.5), VRp(p, np.array(tv), e, 0.5)
        print('block rel diff at t', tv, np.abs(a - b).max() / np.abs(a).max())
    for tv in ([0, 0, 0, 0.3], [0.2, 0, 0, 0.3]):
        t2 = np.array(tv, float); t2[3] += 2 * np.pi
        print('periodic in t (old, new)', np.abs(VR_OLD(p, t2, e, 0.5) - VR_OLD(p, np.array(tv), e, 0.5)).max(), np.abs(VRp(p, t2, e, 0.5) - VRp(p, np.array(tv), e, 0.5)).max())
elif __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
