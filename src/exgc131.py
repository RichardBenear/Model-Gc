"""EX-GC131 (exploratory): does the GC130 frame-rotation cost vanish as the masses shrink relative to the lattice?
Uniform cost of a constant right-index (taste) connection V = Cmat(w), w[z] = a J (planes zx, xy; a = 0.01 s, symmetric second difference), on the flat counted
spinor vacuum, Bloch momenta on the mapped grid (a_map 0.9) in all four directions. Design GC118 A with all masses x s.
rho(s) = K_A(s) / F0(s), F0 = GC124's tensor stiffness for the same design (s = 1, 1/sqrt2, 1/2 from GC124 records;
s = 1/4 from F0/s^2 at s = 1/2, declared). Scored ratio r(s) = rho(s)/rho(1); predicted planar R(s) = R_130 x r(s).
Plan: spec/EX-GC131_plan.md. CVM, our construction.
  python src/exgc131.py run | score
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc127s2 as E, exgc127s2c as C2, exgc129 as K, exgc130 as M
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC131'
AMAP = 0.9; ACON = 0.01; CHUNK = 20000
F0 = {1.0: 0.00030964696677748485, 0.7071067811865476: 0.00015182686262321665, 0.5: 7.526911300975714e-05}
F0[0.25] = F0[0.5] / 4                                                    # F0/s^2 constant (GC124: 3.096e-4 -> 3.011e-4)
R130 = dict(zx=-0.2102004499689493, xy=-0.22132542755599247)
JOBS = [(1.0, 20), (1.0, 24), (0.7071067811865476, 24), (0.7071067811865476, 28), (0.5, 28), (0.5, 32), (0.25, 40), (0.25, 48)]


def W(T, L, flav, route='slog'):
    G = X.gexact(E.S4, np.eye(4)); N = L ** 4; tot = np.zeros(len(flav))
    for lo in range(0, N, CHUNK):
        p, wt = Z.mgrid(L, 4, lo, min(N, lo + CHUNK), AMAP)
        dd = X.dmat(E.S4, p); Bg = C2.Y.Bgen('W', 4, p, np.zeros(4), G); w, V = np.linalg.eigh(Bg)
        Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
        f = np.prod(np.where(M.TAU[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)
        A = Sg - X.adj(Sg) + f.conj()[:, :, None] * T[None] * f[:, None, :]
        if route == 'slog':
            for j, (m, _) in enumerate(flav): tot[j] += -(wt * np.linalg.slogdet(A + m * np.eye(M.NC))[1]).sum()
        else:
            lam = np.linalg.eigvalsh(1j * A)
            for j, (m, _) in enumerate(flav): tot[j] += -(wt[:, None] * 0.5 * np.log(lam ** 2 + m * m)).sum()
    return tot / N


def KA(s, L, route='slog'):
    fl = [(m * s, w) for m, w in M.FL]; out = {}
    W0 = W(np.zeros((16, 16)), L, fl, route)
    for pl in ('zx', 'xy'):
        a = ACON * s; wf = np.zeros((4, 4, 4)); wf[0] = a * M.Jgen(pl)
        out[pl] = ((W(K.Cmat(wf), L, fl, route) + W(K.Cmat(-wf), L, fl, route) - 2 * W0) / a ** 2).tolist()
    return out


def job(j):
    s, L = j; t0 = time.process_time(); r = KA(s, L)
    return dict(s=s, L=L, a_map=AMAP, a_con=ACON * s, masses=[m * s for m, _ in M.FL], weights=[w for _, w in M.FL], K_A_per_flavour=r,
                cpu_s=time.process_time() - t0, meta=Z.meta())


def name(j): return f"s{j[0]:.6f}_L{j[1]}.json"


def run():
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in JOBS if not (REC / name(j)).exists()]
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for res in pool.imap_unordered(job, todo):
            (REC / name((res['s'], res['L']))).write_text(json.dumps(res) + '\n'); print(name((res['s'], res['L'])), 'cpu %.0f' % res['cpu_s'], flush=True)


def score():
    rec = {(round(r['s'], 6), r['L']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
    ka = lambda s, L, pl: float(np.dot(rec[(round(s, 6), L)]['weights'], rec[(round(s, 6), L)]['K_A_per_flavour'][pl]))
    out = dict(K_A={}, box_change={}, rho={}, r={}, R_pred={})
    Ls = {}
    for s, L in JOBS: Ls.setdefault(s, []).append(L)
    for s, (L1, L2) in Ls.items():
        for pl in ('zx', 'xy'):
            k1, k2 = ka(s, L1, pl), ka(s, L2, pl); key = f's{s:.4f}_{pl}'
            out['K_A'][key] = dict(small=k1, large=k2); out['box_change'][key] = abs(k2 / k1 - 1); out['rho'][key] = k2 / F0[s]
    for s in Ls:
        for pl in ('zx', 'xy'):
            key = f's{s:.4f}_{pl}'; r = out['rho'][key] / out['rho'][f's1.0000_{pl}']; out['r'][key] = r; out['R_pred'][key] = R130[pl] * r
    resolved = {s: all(out['box_change'][f's{s:.4f}_{pl}'] <= 0.02 for pl in ('zx', 'xy')) for s in Ls}
    out['resolved'] = {f'{s:.4f}': v for s, v in resolved.items()}
    h = 0.5; r_h = [out['r'][f's0.5000_{pl}'] for pl in ('zx', 'xy')]
    out['slope_1_to_half'] = [float(np.log(abs(x)) / np.log(h)) for x in r_h]
    out['F1_shrinks'] = bool(resolved[0.5] and all(abs(x) <= 0.5 for x in r_h))                   # slope >= 1
    out['F2_sign_negative'] = bool(all(out['K_A'][k]['large'] < 0 for k in out['K_A']))
    out['check_vs_GC130_planar_grid'] = {pl: ka(1.0, 24, pl) / v - 1 for pl, v in (('zx', -1.269059895195366e-4), ('xy', -1.3351018271035408e-4))}
    out['cpu_h'] = sum(r['cpu_s'] for r in rec.values()) / 3600
    (OUT / 'EX-GC131_results.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    {'run': run, 'score': score}[sys.argv[1]]()
