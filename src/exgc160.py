"""EX-GC160 (exploratory): axial-torsion stiffness K_e(q) across momentum in the counted vacuum (construction A, GC130
settings: flat metric, GC129 Whitney operator, design A s = 1, cell-centre placement P_c, vertex T_e = sum e_d L^d L^5).

  K_e(q) = sum_flavours w * Re < tr[ H(k) T_e H(k+q) T_e ] >_k ,   H(k) = F_k (A(k) + m)^-1 F_k^dag,

the exact second-order coefficient of the vacuum cost per site for b(c) = B e cos(q.c) (cost = K B^2 / 4; K(0) = GC130's K_T).
Axis sweep: q along z, uniform k_z grid of Lz points, mapped transverse grid (Lt, a = 0.9); all q = 2 pi n / Lz at once by a
circular correlation in k_z. Diagonal: full uniform antiperiodic grid, q along (1,1,1,1).
Plan: spec/EX-GC160_plan.md. CVM, our construction.
  python src/exgc160.py gates | run [stop_h]
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc127s2 as E, exgc127s2c as C2, exgc129 as K, exgc130 as T130
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC160'
AM, NC, FL, LM, TAU = K.AM, K.NC, K.FL, K.LM, K.TAU
L5 = LM[0] @ LM[1] @ LM[2] @ LM[3]
G0 = X.gexact(E.S4, np.eye(4))


def Tvert(e):
    return sum(e[d] * LM[d] @ L5 for d in range(4) if e[d] != 0)


def Hmats(p, flav):
    """p (N, 4) momenta (z first). Returns list over flavours of H = F G F^dag, shape (N, 16, 16)."""
    dd = X.dmat(E.S4, p); Bg = C2.Y.Bgen('W', 4, p, np.zeros(4), G0)
    w, V = np.linalg.eigh(Bg)
    Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
    A = Sg - X.adj(Sg)
    f = np.prod(np.where(TAU[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)        # (N, 16)
    I = np.eye(NC)
    return [f[:, :, None] * np.linalg.inv(A + m * I) * f.conj()[:, None, :] for m, _ in flav]


def axis_chunk(args):
    """Partial sums over a chunk of transverse points: returns (sum_w X_e[n, flavour] , sum of weights, cpu)."""
    Lz, kts, wts, pols = args; t0 = time.process_time()
    kz = 2 * np.pi * np.arange(Lz) / Lz; Ts = [Tvert(e) for e in pols]
    out = np.zeros((len(pols), len(FL), Lz)); wsum = 0.0
    for kt, wt in zip(kts, wts):
        p = np.column_stack([kz, np.tile(kt, (Lz, 1))]); Hs = Hmats(p, FL)
        for j, H in enumerate(Hs):
            for i, Tm in enumerate(Ts):
                P = H @ Tm                                                    # (Lz, 16, 16)
                x = P; y = np.swapaxes(P, 1, 2)
                c = np.fft.ifft(np.conj(np.fft.fft(np.conj(x), axis=0)) * np.fft.fft(y, axis=0), axis=0)   # c[n]=sum_j x[j] y[j+n]
                out[i, j] += wt * c.sum(axis=(1, 2)).real
        wsum += wt
    return out, wsum, time.process_time() - t0


def axis_sweep(Lz, Lt, pols, a=AM, workers=1, chunks=None):
    u = np.array(list(itertools.product(range(Lt), repeat=3))) * 2 * np.pi / Lt
    kt = u - a * np.sin(u); wt = np.prod(1 - a * np.cos(u), 1)
    nch = chunks or max(1, workers * 4); idx = np.array_split(np.arange(len(kt)), nch)
    jobs = [(Lz, kt[i], wt[i], pols) for i in idx]
    if workers > 1:
        with Pool(workers) as pool: res = pool.map(axis_chunk, jobs)
    else:
        res = [axis_chunk(j) for j in jobs]
    tot = sum(r[0] for r in res); ws = sum(r[1] for r in res); cpu = sum(r[2] for r in res)
    perfl = tot / (Lz * ws)                                                  # (pol, flavour, n)
    return perfl, cpu


def combine(perfl):
    w = np.array([c for _, c in FL]); return np.einsum('j,ijn->in', w, perfl)


def diag_chunk(args):
    L, idx, pols, qdir = args; t0 = time.process_time()
    k1 = 2 * np.pi * (np.arange(L) + 0.5) / L; Ts = [Tvert(e) for e in pols]
    grid = np.array(list(itertools.product(range(L), repeat=4)))
    out = np.zeros((len(pols), len(FL), L // 2 + 1))
    sel = grid[idx]
    Ha = Hmats(k1[sel], FL)
    for n in range(L // 2 + 1):
        pb = k1[(sel + n * np.array(qdir)) % L]; Hb = Hmats(pb, FL)
        for j in range(len(FL)):
            for i, Tm in enumerate(Ts):
                out[i, j, n] += np.einsum('nab,nba->', Ha[j] @ Tm, Hb[j] @ Tm).real
    return out, len(idx), time.process_time() - t0


def diag_sweep(L, pols, qdir=(1, 1, 1, 1), workers=1):
    idx = np.array_split(np.arange(L ** 4), max(1, workers * 8))
    jobs = [(L, i, pols, qdir) for i in idx]
    if workers > 1:
        with Pool(workers) as pool: res = pool.map(diag_chunk, jobs)
    else:
        res = [diag_chunk(j) for j in jobs]
    tot = sum(r[0] for r in res); n = sum(r[1] for r in res); cpu = sum(r[2] for r in res)
    return tot / n, cpu


EZ, EX = np.eye(4)[0], np.eye(4)[1]


# ---------------- gates ----------------
def gates():
    t0 = time.process_time(); out = {}; B = 1e-3; Lz = 16; Lt = 4; fl = FL
    w = np.array([c for _, c in fl])
    perfl, _ = axis_sweep(Lz, Lt, [EZ, EX]); Kmom = combine(perfl)
    flat = [np.eye(4)] * Lz; ks = C2.kset(Lt, AM); Nw = Lz * sum(c for _, c in ks)
    W0 = T130.W_planar(flat, Lt, fl, T130.cellops(flat), ks=ks)
    g1 = {}
    for n in (1, 3):
        for lab, e in (('L', EZ), ('T', EX)):
            prof = [e * np.cos(2 * np.pi * n * c / Lz) for c in range(Lz)]
            Wp = T130.W_planar(flat, Lt, fl, T130.cellops(flat, bs=[B * v for v in prof]), ks=ks)
            Wm = T130.W_planar(flat, Lt, fl, T130.cellops(flat, bs=[-B * v for v in prof]), ks=ks)
            Kfd = float(w @ (2 * (Wp + Wm - 2 * W0) / (Nw * B * B)))
            km = float(Kmom[0 if lab == 'L' else 1, n]); g1[f'n{n}_{lab}'] = dict(fd=Kfd, mom=km, rel=abs(km / Kfd - 1))
    out['G1'] = g1
    g2 = {}
    U0 = T130.W_uniform_b(np.zeros(4), Lz, Lt, fl)
    for lab, e in (('z', EZ), ('x', EX)):
        Up = T130.W_uniform_b(B * e, Lz, Lt, fl); Um = T130.W_uniform_b(-B * e, Lz, Lt, fl)
        Kfd = float(w @ ((Up + Um - 2 * U0) / (Lz * Lt ** 3 * B * B)))      # uniform: cost = K b^2 / 2
        km = float(Kmom[0 if lab == 'z' else 1, 0]); g2[lab] = dict(fd=Kfd, mom=km, rel=abs(km / Kfd - 1))
    out['G2'] = g2
    out['cpu_s'] = time.process_time() - t0; out['meta'] = Z.meta(); return out


def gate3(workers):
    perfl, cpu = axis_sweep(64, 12, [EZ, EX], workers=workers); Kc = combine(perfl)
    r = dict(K0_z=float(Kc[0, 0]), K0_x=float(Kc[1, 0]), ratio_L=float(Kc[0, 1] / Kc[0, 0] - 1), ratio_T=float(Kc[1, 1] / Kc[1, 0] - 1))
    r['pass_K0'] = abs(r['K0_z'] / 0.02476 - 1) <= 0.02 and abs(r['K0_x'] / 0.02467 - 1) <= 0.02
    r['pass_ratio'] = abs(r['ratio_L'] + 0.0011) <= 0.003 and abs(r['ratio_T'] + 0.0301) <= 0.003
    return r, perfl, cpu


# ---------------- production ----------------
def run(stop_h=0.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True); W = int(os.environ.get('MODELG_WORKERS', 4))
    led = OUT / 'ledger.json'; used = json.loads(led.read_text())['cpu_h'] if led.exists() else 0.0
    jobs = [('axis', 128, 12), ('axis', 64, 12), ('axis', 128, 14), ('diag', 16, 0), ('diag', 24, 0)]
    for kind, L, Lt in jobs:
        fn = REC / f'{kind}_L{L}_Lt{Lt}.json'
        if fn.exists(): continue
        if used > stop_h: print('STOP: in-run cap reached', flush=True); return
        t0 = time.time()
        if kind == 'axis':
            perfl, cpu = axis_sweep(L, Lt, [EZ, EX], workers=W); q = (2 * np.pi * np.arange(L) / L).tolist()
        else:
            eL = np.ones(4) / 2; eT = np.array([1, -1, 0, 0]) / np.sqrt(2)
            perfl, cpu = diag_sweep(L, [eL, eT], workers=W); q = (2 * np.pi * np.arange(L // 2 + 1) / L * 2).tolist()  # |q| = 2 n (2pi/L)
        used += cpu / 3600
        rec = dict(kind=kind, L=L, Lt=Lt, a=AM, pols=['L', 'T'], q=q, masses=[m for m, _ in FL], weights=[c for _, c in FL],
                   perflavour=perfl.tolist(), K=combine(perfl).tolist(), cpu_s=cpu, wall_s=time.time() - t0, meta=Z.meta())
        fn.write_text(json.dumps(rec) + '\n'); led.write_text(json.dumps(dict(cpu_h=used)) + '\n')
        print(fn.name, 'cpu %.0f s, ledger %.3f core-h' % (cpu, used), flush=True)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == 'gates':
        r = gates(); print(json.dumps(r, indent=1, default=float)); (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))
    elif sys.argv[1] == 'gate3':
        r, perfl, cpu = gate3(int(os.environ.get('MODELG_WORKERS', 4))); r['cpu_s'] = cpu; print(json.dumps(r, indent=1))
        (OUT / 'gate3.json').write_text(json.dumps(r, indent=1) + '\n')
    elif sys.argv[1] == 'run':
        run(float(sys.argv[2]) if len(sys.argv) > 2 else 0.9)
