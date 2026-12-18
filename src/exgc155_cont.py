"""EX-GC155 continuum target: exgc137c's ln det(D + m) on an antiperiodic torus (Lt, Lt, L, Lt) (transverse size Lt
may differ from the ripple-direction size L); D = 2 [Pi(n=2) - Pi(n=1)] per mass, as src/exgc154_cont.py.
CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc137c as Cc


def logdet_rect(met, L, Lt, m, Lam, Nz):
    z, e, Om, w = Cc.fields(met, L, Nz); Dz = Cc.dz_ap(L, Nz); d = met.d; GAM = B.gam(d); ns = GAM.shape[1]
    nmax = int(np.floor((Lam * Lt / np.pi - 1) / 2)); ps = np.pi * (2 * np.arange(-nmax - 1, nmax + 1) + 1) / Lt
    Gm = np.einsum('nma,aij->nmij', e, GAM); conn = np.einsum('nmij,nmjk->nik', Gm, Om)
    base = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz): base[ns * n:ns * n + ns, ns * n:ns * n + ns] += conn[n] + m * np.eye(ns)
    G2 = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz): G2[ns * n:ns * n + ns, :] = np.einsum('ij,l->ilj', Gm[n, 2], Dz[n]).reshape(ns, ns * Nz)
    base = base + G2; tr = [mu for mu in range(d) if mu != 2]
    Gd = {mu: np.zeros((ns * Nz, ns * Nz), complex) for mu in tr}
    for mu in tr:
        for n in range(Nz): Gd[mu][ns * n:ns * n + ns, ns * n:ns * n + ns] = 1j * Gm[n, mu]
    return sum(np.linalg.slogdet(base + sum(p * Gd[mu] for p, mu in zip(pp, tr)))[1] for pp in itertools.product(*([ps] * len(tr))))


def D_cont(L, Lt, m, Lam, zf, DL=0.04, ns_=(1, 2)):
    Nz = int(zf * L); f0 = logdet_rect(B.Metric('flat', L=L, d=4), L, Lt, m, Lam, Nz); Pi = {}
    for n in ns_:
        fp = logdet_rect(B.Metric('tt1', eps=DL, n=n, L=L, d=4), L, Lt, m, Lam, Nz)
        fm = logdet_rect(B.Metric('tt1', eps=-DL, n=n, L=L, d=4), L, Lt, m, Lam, Nz); Pi[n] = (fp + fm - 2 * f0) / DL ** 2
    return Pi
