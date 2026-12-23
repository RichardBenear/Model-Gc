"""EX-GC173 continuum side: exgc155_cont's ln det(D + m) on an antiperiodic ripple direction (length L), with the
three transverse directions (x0, x1, x3) either a finite antiperiodic torus (trapezoid over p = pi(2j+1)/Lt, as
exgc155_cont) or INFINITE (Gauss-Legendre product rule over the cube |p_mu| <= Lam, weight 1/(2 pi)^3).
Returns D per unit transverse volume, D = 2 [Pi(2) - Pi(1)], and R = D / D_EH with D_EH per unit transverse volume
6 (2 pi)^2 / L x C_EH, C_EH = -7.9e-5 (exgc158_score).  CVM, our construction.
    python src/exgc173_cont.py check | inf"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc137c as Cc
W = [1, -2, 9 / 7, -2 / 7]; BASE = [0.3, 0.6, 0.9, 1.2]; CEH = -7.9e-5


def ops(met, L, Nz, m):
    z, e, Om, w = Cc.fields(met, L, Nz); Dz = Cc.dz_ap(L, Nz); d = met.d; GAM = B.gam(d); ns = GAM.shape[1]
    Gm = np.einsum('nma,aij->nmij', e, GAM); conn = np.einsum('nmij,nmjk->nik', Gm, Om)
    base = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz): base[ns * n:ns * n + ns, ns * n:ns * n + ns] += conn[n] + m * np.eye(ns)
    G2 = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz): G2[ns * n:ns * n + ns, :] = np.einsum('ij,l->ilj', Gm[n, 2], Dz[n]).reshape(ns, ns * Nz)
    base = base + G2; Gd = []
    for mu in (0, 1, 3):
        A = np.zeros((ns * Nz, ns * Nz), complex)
        for n in range(Nz): A[ns * n:ns * n + ns, ns * n:ns * n + ns] = 1j * Gm[n, mu]
        Gd.append(A)
    return base, Gd


def f_points(met, L, Nz, m, P):
    base, Gd = ops(met, L, Nz, m)
    return np.array([np.linalg.slogdet(base + p[0] * Gd[0] + p[1] * Gd[1] + p[2] * Gd[2])[1] for p in P])


def D_density(L, m, P, wts, zf=4.0, DL=0.04):
    """D per unit transverse volume for one mass: sum_p wts * second differences."""
    Nz = int(zf * L); f0 = f_points(B.Metric('flat', L=L, d=4), L, Nz, m, P); Pi = {}
    for n in (1, 2):
        fp = f_points(B.Metric('tt1', eps=DL, n=n, L=L, d=4), L, Nz, m, P)
        fm = f_points(B.Metric('tt1', eps=-DL, n=n, L=L, d=4), L, Nz, m, P)
        Pi[n] = float(np.sum(wts * (fp + fm - 2 * f0))) / DL ** 2
    return 2 * (Pi[2] - Pi[1])


def torus_rule(Lt, Lam):
    nmax = int(np.floor((Lam * Lt / np.pi - 1) / 2)); ps = np.pi * (2 * np.arange(-nmax - 1, nmax + 1) + 1) / Lt
    P = np.array(list(itertools.product(ps, ps, ps))); return P, np.full(len(P), 1 / Lt ** 3)


def gauss_rule(Lam, panels):
    """1D composite Gauss-Legendre on [-Lam, Lam]; panels = list of (a, b, npts) for the half-line, mirrored."""
    xs, ws = [], []
    for a, b, n in panels:
        x, w = np.polynomial.legendre.leggauss(n); xs += list((b - a) / 2 * x + (a + b) / 2); ws += list((b - a) / 2 * w)
    xs = np.array(xs); ws = np.array(ws); X = np.concatenate([-xs[::-1], xs]); Wt = np.concatenate([ws[::-1], ws])
    P = np.array(list(itertools.product(X, X, X))); Wp = np.prod(np.array(list(itertools.product(Wt, Wt, Wt))), axis=1)
    return P, Wp / (2 * np.pi) ** 3


def gauss_sym(edges, npan):
    """Same composite Gauss rule, reduced by the tt1 symmetries (each p_mu -> -p_mu; p0 <-> p1; checked numerically)."""
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        x, w = np.polynomial.legendre.leggauss(npan); xs += list((b - a) / 2 * x + (a + b) / 2); ws += list((b - a) / 2 * w)
    P, Wp = [], []
    for i in range(len(xs)):
        for j in range(i, len(xs)):
            for k in range(len(xs)):
                P.append((xs[i], xs[j], xs[k])); Wp.append(8 * ws[i] * ws[j] * ws[k] * (1 if i == j else 2))
    return np.array(P), np.array(Wp) / (2 * np.pi) ** 3


def R_of(Dd, L): return Dd / (6 * (2 * np.pi) ** 2 / L * CEH)


if __name__ == '__main__':
    out = ROOT / 'results/EX-GC173/cont.json'; res = json.loads(out.read_text()) if out.exists() else {}
    mode = sys.argv[1]
    if mode == 'check':          # reproduce the EX-GC158 torus target (L 8, Lt 2, Lam 6, zf 4)
        L = 8.0; t0 = time.process_time(); P, w = torus_rule(2.0, 6.0)
        Dd = sum(c * D_density(L, m, P, w) for c, m in zip(W, BASE))
        T = json.loads((ROOT / 'results/EX-GC158/targets.json').read_text())['L8.0_Lt2.0_s1.0_Lam6.0_z4.0']
        Dt = sum(c * T[str(m)] for c, m in zip(W, BASE)) / 8.0
        res['check'] = dict(L=L, Lt=2.0, D_density=Dd, target_density=Dt, R=R_of(Dd, L), npts=len(P), cpu_s=time.process_time() - t0)
        print(res['check'])
    out.write_text(json.dumps(res, indent=1) + '\n')


def run_inf(L, Lam, npan, zf=4.0):
    edges = [0, 0.25, 0.5, 1.0, 2.0, 4.0, Lam] if Lam > 4 else [0, 0.25, 0.5, 1.0, 2.0, Lam]
    P, w = gauss_sym(edges, npan)
    t0 = time.process_time(); per = {str(m): D_density(L, m, P, w, zf) for m in BASE}
    Dd = sum(c * per[str(m)] for c, m in zip(W, BASE))
    return dict(L=L, Lam=Lam, npan=npan, zf=zf, npts=len(P), per_mass=per, D_density=Dd, R=R_of(Dd, L), cpu_s=time.process_time() - t0)
