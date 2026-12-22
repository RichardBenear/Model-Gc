"""EX-GC165 Stage 1: spherical bag of N trapped fermions in a region of reversed ring twist.

Reads results/EX-GC165/exgc165_stage0.json (Z(theta), V(theta) per ring site). Our construction.
E(N) = N eps0 + 4 pi int r^2 n [Z(theta)/2 theta'^2 + V(theta) - V(pi)] dr, minimized over (R, w, theta_in).
Run: python src/exgc165_bag.py -> results/EX-GC165/exgc165_stage1.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

ROOT = Path(__file__).resolve().parents[1]
S0 = json.loads((ROOT / 'results/EX-GC165/exgc165_stage0.json').read_text())
T = S0['t']
NF = (1, 2, 4, 8)
TH_MIN = np.pi / 16


def tables(n):
    rows = sorted([r for r in S0['rows'] if r['n'] == n], key=lambda r: r['theta'])
    Zs = CubicSpline([r['theta'] for r in rows], [r['Z'] for r in rows])
    Vs = CubicSpline(S0['thetaV'], S0['V'][str(n)])
    return Zs, Vs


def profile(r, R, w, th_in):
    f = 1 / (1 + np.exp(np.clip((r - R) / w, -60, 60)))
    th = np.pi - (np.pi - th_in) * f
    dth = (np.pi - th_in) * f * (1 - f) / w
    return th, dth


def dirac_e0(r, m, minf):
    """Lowest kappa=-1 level for scalar mass m(r) on uniform grid r (r[0]=h). Shooting, outward RK4 vectorized
    over trial energies; returns minf if unbound."""
    h = r[1] - r[0]

    def shoot(E):
        E = np.atleast_1d(E)
        G = r[0] * np.ones_like(E); F = (E + m[0]) * r[0] ** 2 / 3 * np.ones_like(E)
        sgn = np.zeros_like(E)
        nodes = np.zeros_like(E)
        for i in range(len(r) - 1):
            ri, mi = r[i], m[i]
            rm, mm = ri + h / 2, 0.5 * (m[i] + m[i + 1])
            r1, m1 = r[i + 1], m[i + 1]
            def f(rr, mmv, G, F):
                return G / rr + (E + mmv) * F, -F / rr - (E - mmv) * G
            k1 = f(ri, mi, G, F); k2 = f(rm, mm, G + h / 2 * k1[0], F + h / 2 * k1[1])
            k3 = f(rm, mm, G + h / 2 * k2[0], F + h / 2 * k2[1]); k4 = f(r1, m1, G + h * k3[0], F + h * k3[1])
            Gn = G + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); Fn = F + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            nodes += (np.sign(Gn) != np.sign(G))
            s = np.maximum(np.abs(Gn), np.abs(Fn)); s = np.where(s > 1e100, s, 1.0)
            G, F = Gn / s, Fn / s
        return nodes
    # ground state: E where node count at r_max goes from 0 to 1
    lo, hi = 0.0, minf * (1 - 1e-9)
    if shoot(hi)[0] == 0:
        return minf
    Es = np.linspace(lo, hi, 33)
    nd = shoot(Es)
    i = np.argmax(nd >= 1)
    if i == 0:
        return 0.0
    a, b = Es[i - 1], Es[i]
    for _ in range(30):
        c = 0.5 * (a + b)
        if shoot(c)[0] >= 1: b = c
        else: a = c
    return 0.5 * (a + b)


def fd_e0(r, m, minf):
    """Lowest positive kappa=-1 level, staggered finite differences (G at r_i, F at r_i - h/2), sparse
    shift-invert. Returns minf if no level below minf (unbound)."""
    Nr, h = len(r), r[1] - r[0]
    main = np.ones(Nr) / h - 0.5 / r
    up = -np.ones(Nr - 1) / h - 0.5 / r[:-1]
    C = sp.diags([main, up], [0, 1])           # -(d/dr + 1/r) on F (F_i at r_i - h/2), at G points
    H = sp.bmat([[sp.diags(m), C], [C.T, sp.diags(-m)]]).tocsc()
    ev = eigsh(H, k=4, sigma=0.0, which='LM', return_eigenvectors=False)
    ev = ev[ev > 0]
    e = ev.min() if len(ev) else minf
    return min(e, minf)


def energy(par, n, N, Zs, Vs, minf, nr=1200, solver='fd'):
    R, w, th_in = np.exp(par[0]), np.exp(par[1]), TH_MIN + (np.pi - TH_MIN) / (1 + np.exp(-par[2]))
    rmax = R + 12 * w + 25 / minf
    r = np.linspace(rmax / nr, rmax, nr)
    th, dth = profile(r, R, w, th_in)
    m = 2 * T * np.sin(th / (2 * n))
    e0 = fd_e0(r, m, minf) if solver == 'fd' else dirac_e0(r, m, minf)
    dens = n * (0.5 * Zs(th) * dth ** 2 + Vs(th))
    field = 4 * np.pi * np.trapezoid(r * r * dens, r)
    return N * e0 + field, dict(R=R, w=w, theta_in=th_in, eps0=e0, field=field)


def main():
    t0 = time.process_time()
    out = dict(rows=[])
    for n in (16, 32):                 # Z(pi) < 0 for n = 4, 8 (Stage 0): gradient expansion unbounded there
        Zs, Vs = tables(n)
        minf = 2 * T * np.sin(np.pi / (2 * n))
        for N in NF:
            best = None
            for R0 in (3, 10, 30):
                for w0 in (1.5,):
                    x0 = [np.log(R0), np.log(w0), -1.0]
                    res = minimize(lambda p: energy(p, n, N, Zs, Vs, minf)[0], x0, method='Nelder-Mead',
                                   options=dict(xatol=1e-3, fatol=1e-7 * N * minf, maxiter=250))
                    if best is None or res.fun < best.fun:
                        best = res
            E, info = energy(best.x, n, N, Zs, Vs, minf)
            row = dict(n=n, N=N, m_inf=minf, E=E, ratio=E / (N * minf), binding=1 - E / (N * minf), **info)
            out['rows'].append(row)
            print(row, flush=True)
    out['cpu_s'] = time.process_time() - t0
    (ROOT / 'results/EX-GC165/exgc165_stage1.json').write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
