"""EX-GC137 Stage B continuum target: ln det(D + m) of the continuum curved Dirac operator on the antiperiodic
4-torus [0,L)^4 for metrics depending on x2 only (exgc137b.Metric).  Plane waves in x0, x1, x3 (box cutoff
|p_i| <= Lam), pseudo-spectral antiperiodic grid in x2 (Nz points).  D = gamma_a e_a^mu (d_mu + 1/4 w_mu,ab g_a g_b),
w_mu,ab = E_a,nu (d_mu e_b^nu + Gamma^nu_mu,lam e_b^lam).  CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np
import exgc137 as A, exgc137b as B


def fields(met, L, Nz, sgn=1.0):
    d = met.d; GAM = B.gam(d); z = np.arange(Nz) * L / Nz; X = np.zeros((Nz, d)); X[:, 2] = z
    E = met.E(X); e = np.linalg.inv(E)                        # e[n, nu, b] = e_b^nu
    G = met.Gamma(X); h = 1e-5; Xp = X.copy(); Xp[:, 2] += h; Xm = X.copy(); Xm[:, 2] -= h
    de2 = (np.linalg.inv(met.E(Xp)) - np.linalg.inv(met.E(Xm))) / (2 * h)       # d_2 e
    w = np.zeros((Nz, d, d, d))                                # w[n, mu, a, b]
    for mu in range(d):
        dmu = de2 if mu == 2 else np.zeros_like(de2)
        w[:, mu] = np.einsum('nav,nvb->nab', E, dmu + np.einsum('nvl,nlb->nvb', G[:, :, mu, :], e))
    Om = sgn * 0.25 * np.einsum('nmab,aij,bjk->nmik', w, GAM, GAM)   # (Nz, mu, 4, 4)
    return z, e, Om, w


def dz_ap(L, Nz):
    q = np.pi * (2 * np.arange(-Nz // 2, Nz // 2) + 1) / L; z = np.arange(Nz) * L / Nz
    F = np.exp(-1j * np.outer(q, z)) / np.sqrt(Nz)
    return (F.conj().T * (1j * q)) @ F


def logdet_curved(met, L, m, Lam, Nz, sgn=1.0, fl=None):
    z, e, Om, w = fl if fl is not None else fields(met, L, Nz, sgn); Dz = dz_ap(L, Nz); d = met.d; GAM = B.gam(d); ns = GAM.shape[1]
    nmax = int(np.floor((Lam * L / np.pi - 1) / 2)); ps = np.pi * (2 * np.arange(-nmax - 1, nmax + 1) + 1) / L
    # e^mu_a gamma_a per grid point: Gm[n, mu] = sum_a e[n, mu, a] gamma_a
    Gm = np.einsum('nma,aij->nmij', e, GAM); conn = np.einsum('nmij,nmjk->nik', Gm, Om)
    base = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz):
        base[ns * n:ns * n + ns, ns * n:ns * n + ns] += conn[n] + m * np.eye(ns)
    # derivative along x2: sum_n Gm[n,2] (Dz psi)(n)
    G2 = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz):
        G2[ns * n:ns * n + ns, :] = np.einsum('ij,l->ilj', Gm[n, 2], Dz[n]).reshape(ns, ns * Nz)
    base = base + G2
    tr = [mu for mu in range(d) if mu != 2]
    Gd = {mu: np.zeros((ns * Nz, ns * Nz), complex) for mu in tr}
    for mu in tr:
        for n in range(Nz): Gd[mu][ns * n:ns * n + ns, ns * n:ns * n + ns] = 1j * Gm[n, mu]
    tot = 0.0
    for pp in itertools.product(*([ps] * len(tr))):
        M = base + sum(p * Gd[mu] for p, mu in zip(pp, tr))
        tot += np.linalg.slogdet(M)[1]
    return tot
