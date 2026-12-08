"""EX-GC125 (exploratory): sign of the TT spectral weight from the Euclidean-time correlator on an EXACT periodic time
lattice. Same operator and vertex as exgc116.resp (Whitney, V_R spinor term; spin=False = Hodge control), but the loop
momentum grid is: time direction uniform and antiperiodic, p0 = 2 pi (n + 1/2)/T (fermions), T points, weight 1;
space mapped (a = 0.9) with Ls points per axis. External Q = 2 pi n/T stays on the grid, so C(tau) =
(1/T) sum_n e^{i Q_n tau} Pi(Q_n) is the finite-T lattice correlator itself (no Q quadrature, no time quadrature).
Any positive spatial weights give a legitimate sum over spatial modes, so positivity is tested exactly.
Plan: spec/EX-GC125_plan.md. CVM, our construction.
  python src/exgc125.py dev | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z, exgc116 as G
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC125'
A_MAP = 0.9; EP = np.diag([1.0, -1, 0, 0]) / np.sqrt(2)


def tgrid(Ls, T, lo, hi, a=A_MAP, anti=True, time_mapped=False):
    """Points (N, 4): axes 0-2 mapped spatial (Ls), axis 3 time (T). Returns p, w (mean weight ~1)."""
    idx = np.arange(lo, hi); p = np.empty((hi - lo, 4)); w = np.ones(hi - lo)
    it = idx % T; idx = idx // T
    if time_mapped:
        u = 2 * np.pi * it / T; p[:, 3] = u - a * np.sin(u); w *= 1 - a * np.cos(u)
    else:
        p[:, 3] = 2 * np.pi * (it + (0.5 if anti else 0.0)) / T
    for i in (2, 1, 0):
        u = 2 * np.pi * (idx % Ls) / Ls; idx = idx // Ls; p[:, i] = u - a * np.sin(u); w *= 1 - a * np.cos(u)
    return p, w


def respT(m, Ls, T, Q, e, spin=True, anti=True, time_mapped=False, rule='W'):
    """exgc116.resp with the tgrid loop grid; external momentum Q along time (axis 3)."""
    D = 4; S = X.lat(D); q = np.array([0, 0, 0, Q], float); zero = not np.any(q); N = Ls ** 3 * T; I = np.eye(S['n']); G1, G2 = X.gf(D, e)
    con = pr = 0j; f1 = 1.0 if zero else 0.5
    for lo in range(0, N, Y.CHUNK):
        p, w = tgrid(Ls, T, lo, min(N, lo + Y.CHUNK), anti=anti, time_mapped=time_mapped)
        S0, fo, Spp = Y.pieces(rule, D, p, q, G1, G2, zero)
        Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
        con += -X.tr2(Gp, Spp - X.adj(Spp))
        for t, (S1, Sb, pt, rt) in fo.items():
            t = np.array(t); dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]
            Gt = (m * I - (S0t - X.adj(S0t))) / (Y.Ehat2(rule, pt) + m * m)[:, None, None]
            Yb = S1 - X.adj(Sb); Xb = Sb - X.adj(S1)
            if spin and not zero: Yb = Yb + G.VR(p, t, e, f1); Xb = Xb + G.VR(pt, -t, e, f1)
            pr += 0.5 * 2 * X.tr2(Gp @ Xb, Gt @ Yb)
    sd = N if zero else N / 2
    return dict(Pi=float((con + pr).real / sd), contact=float(con.real / sd), pair=float(pr.real / sd), imag=float(abs((con + pr).imag) / sd))


T0 = 64; LS = 12; LS_GATE = 14
SERIES = [(0.1, 'xy', 1, LS), (0.1, 'p', 1, LS), (0.2, 'xy', 1, LS), (0.1, 'xy', 0, LS), (0.1, 'xy', 1, LS_GATE)]


def jobs():
    return [(m, pol, sp, Ls, n) for m, pol, sp, Ls in SERIES for n in range(T0 // 2 + 1)]


def name(j):
    m, pol, sp, Ls, n = j; return f"ct_m{m:.6f}_{pol}_s{sp}_Ls{Ls}_T{T0}_n{n:02d}.json"


def job(j):
    m, pol, sp, Ls, n = j; t0 = time.process_time()
    res = respT(m, Ls, T0, 2 * np.pi * n / T0, X.INV['xy'] if pol == 'xy' else EP, spin=bool(sp))
    return dict(m=m, pol=pol, spin=sp, Ls=Ls, T=T0, n=n, resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(job, todo):
            j = (r['m'], r['pol'], r['spin'], r['Ls'], r['n']); (REC / name(j)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(j), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'dev':
    # equivalence: mapped time grid with T = Ls = L reproduces exgc116.resp exactly (same points, same order not needed)
    L = 8; Q = 0.3
    a = respT(0.2, L, L, Q, X.INV['xy'], time_mapped=True)['Pi']; b = G.resp(0.2, L, [0, 0, 0, Q], X.INV['xy'])['Pi']
    print('equivalence', a, b, a - b)
    t0 = time.process_time(); r = respT(0.1, LS, T0, 2 * np.pi * 3 / T0, X.INV['xy']); print('timing', r, time.process_time() - t0)
elif __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)


def djob(j):
    m, T, n = j; t0 = time.process_time(); res = respT(m, LS, T, 2 * np.pi * n / T, X.INV['xy'])
    return dict(m=m, pol='xy', spin=1, Ls=LS, T=T, n=n, resp=res, cpu_s=time.process_time() - t0, meta=Z.meta())


if __name__ == '__main__' and sys.argv[1] == 'diag':      # post hoc: T dependence of the slow spinor tail (logged)
    D = OUT / 'diag'; D.mkdir(parents=True, exist_ok=True)
    J = [(m, T, n) for m in (0.1, 0.2) for T in (32, 48) for n in range(T // 2 + 1)]
    J = [j for j in J if not (D / f"ct_m{j[0]:.6f}_T{j[1]}_n{j[2]:02d}.json").exists()]
    with Pool(4) as pool:
        for r in pool.imap_unordered(djob, J):
            (D / f"ct_m{r['m']:.6f}_T{r['T']}_n{r['n']:02d}.json").write_text(json.dumps(r) + '\n')
