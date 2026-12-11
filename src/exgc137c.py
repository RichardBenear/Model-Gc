"""EX-GC137 Stage B continuum target: ln det(D + m) of the continuum curved Dirac operator on the antiperiodic
4-torus [0,L)^4 for metrics depending on x2 only (exgc137b.Metric).  Plane waves in x0, x1, x3 (box cutoff
|p_i| <= Lam), pseudo-spectral antiperiodic grid in x2 (Nz points).  D = gamma_a e_a^mu (d_mu + 1/4 w_mu,ab g_a g_b),
w_mu,ab = E_a,nu (d_mu e_b^nu + Gamma^nu_mu,lam e_b^lam).  CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np
import exgc137 as A

GAM = A.GAM


def fields(met, L, Nz, sgn=1.0):
    z = np.arange(Nz) * L / Nz; X = np.zeros((Nz, 4)); X[:, 2] = z
    E = met.E(X); e = np.linalg.inv(E)                        # e[n, nu, b] = e_b^nu
    G = met.Gamma(X); h = 1e-5; Xp = X.copy(); Xp[:, 2] += h; Xm = X.copy(); Xm[:, 2] -= h
    de2 = (np.linalg.inv(met.E(Xp)) - np.linalg.inv(met.E(Xm))) / (2 * h)       # d_2 e
    w = np.zeros((Nz, 4, 4, 4))                                # w[n, mu, a, b]
    for mu in range(4):
        dmu = de2 if mu == 2 else np.zeros_like(de2)
        w[:, mu] = np.einsum('nav,nvb->nab', E, dmu + np.einsum('nvl,nlb->nvb', G[:, :, mu, :], e))
    Om = sgn * 0.25 * np.einsum('nmab,aij,bjk->nmik', w, GAM, GAM)   # (Nz, mu, 4, 4)
    return z, e, Om, w


def dz_ap(L, Nz):
    q = np.pi * (2 * np.arange(-Nz // 2, Nz // 2) + 1) / L; z = np.arange(Nz) * L / Nz
    F = np.exp(-1j * np.outer(q, z)) / np.sqrt(Nz)
    return (F.conj().T * (1j * q)) @ F


def logdet_curved(met, L, m, Lam, Nz, sgn=1.0, fl=None):
    z, e, Om, w = fl if fl is not None else fields(met, L, Nz, sgn); Dz = dz_ap(L, Nz)
    nmax = int(np.floor((Lam * L / np.pi - 1) / 2)); ps = np.pi * (2 * np.arange(-nmax - 1, nmax + 1) + 1) / L
    # e^mu_a gamma_a per grid point: Gm[n, mu] = sum_a e[n, mu, a] gamma_a
    Gm = np.einsum('nma,aij->nmij', e, GAM); conn = np.einsum('nmij,nmjk->nik', Gm, Om)
    base = np.zeros((4 * Nz, 4 * Nz), complex)
    for n in range(Nz):
        base[4 * n:4 * n + 4, 4 * n:4 * n + 4] += conn[n] + m * np.eye(4)
    # derivative along x2: sum_n Gm[n,2] (Dz psi)(n)
    G2 = np.zeros((4 * Nz, 4 * Nz), complex)
    for n in range(Nz):
        G2[4 * n:4 * n + 4, :] = np.einsum('ij,l->ilj', Gm[n, 2], Dz[n]).reshape(4, 4 * Nz)
    base = base + G2
    Gd = [np.zeros((4 * Nz, 4 * Nz), complex) for _ in range(4)]
    for mu in (0, 1, 3):
        for n in range(Nz): Gd[mu][4 * n:4 * n + 4, 4 * n:4 * n + 4] = 1j * Gm[n, mu]
    tot = 0.0
    for p0, p1, p3 in itertools.product(ps, ps, ps):
        M = base + p0 * Gd[0] + p1 * Gd[1] + p3 * Gd[3]
        tot += np.linalg.slogdet(M)[1]
    return tot
