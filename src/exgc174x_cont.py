"""EX-GC174X continuum targets, same boxes and rules as the EX-GC158 targets (exgc155_cont: antiperiodic torus
(Lt, Lt, L, Lt), plane waves |p| <= Lam in x0, x1, x3, pseudo-spectral x2 with Nz = zf L points).
Per transverse momentum p, M(p) = continuum Dirac matrix (exgc137c) + m.  With S = sqrt(g) (density weight, as the
lattice's cell volumes) the boson matrices mirror the lattice exactly:
  B0 (hypothesis): 1/4 tr_spin[(S M0)^H (S M0)], M0 = M without the spin connection  -> minimal scalar (xi = 0);
  BS (alternative): 1/4 tr_spin[(S M)^H (S M)] with the spin connection              -> "spin-traced square".
Second formula for B0 (recompute): sum_a E_a^H S^2 E_a + m^2 S^2 with E_a = e_a^2 d_2 + i e_a^mu p_mu.
Output per mass D = 2[Pi(2) - Pi(1)] (box totals, as targets.json) for F (ln|det M|, checks the EX-GC158 target),
B0, BS, B0b.  CVM, our construction.      python src/exgc174x_cont.py [L ...]"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc137c as Cc
BASE = [0.3, 0.6, 0.9, 1.2]; DL = 0.04


def spin_trace(K, ns=4):
    Nz = K.shape[0] // ns; return sum(K[a::ns, a::ns] for a in range(ns)) / ns


def values(met, L, Lt, m, Lam, Nz):
    z, e, Om, w = Cc.fields(met, L, Nz); Dz = Cc.dz_ap(L, Nz); GAM = B.gam(4); ns = 4
    S = 1.0 / np.abs(np.linalg.det(e)); Sx = np.repeat(S, ns)
    Gm = np.einsum('nma,aij->nmij', e, GAM); conn = np.einsum('nmij,nmjk->nik', Gm, Om)
    G2 = np.zeros((ns * Nz, ns * Nz), complex)
    for n in range(Nz): G2[ns * n:ns * n + ns, :] = np.einsum('ij,l->ilj', Gm[n, 2], Dz[n]).reshape(ns, ns * Nz)
    C = np.zeros_like(G2)
    for n in range(Nz): C[ns * n:ns * n + ns, ns * n:ns * n + ns] = conn[n]
    tr = (0, 1, 3); Gd = []
    for mu in tr:
        A = np.zeros_like(G2)
        for n in range(Nz): A[ns * n:ns * n + ns, ns * n:ns * n + ns] = 1j * Gm[n, mu]
        Gd.append(A)
    nmax = int(np.floor((Lam * Lt / np.pi - 1) / 2)); ps = np.pi * (2 * np.arange(-nmax - 1, nmax + 1) + 1) / Lt
    I = np.eye(ns * Nz); out = dict(F=0.0, B0=0.0, BS=0.0, B0b=0.0)
    for pp in itertools.product(ps, ps, ps):
        Pd = sum(p * A for p, A in zip(pp, Gd))
        M0 = G2 + Pd + m * I; M = M0 + C
        out['F'] += np.linalg.slogdet(M)[1]
        K0 = Sx[:, None] * M0; out['B0'] += np.linalg.slogdet(spin_trace(K0.conj().T @ K0))[1]
        K = Sx[:, None] * M; out['BS'] += np.linalg.slogdet(spin_trace(K.conj().T @ K))[1]
        P = np.diag(m * m * S * S).astype(complex)
        for a in range(4):
            Ea = e[:, 2, a][:, None] * Dz + np.diag(1j * sum(p * e[:, mu, a] for p, mu in zip(pp, tr)))
            P += Ea.conj().T @ (S[:, None] ** 2 * Ea)
        out['B0b'] += np.linalg.slogdet(P)[1]
    return out


def D_all(L, Lt=2.0, m=0.3, Lam=6.0, zf=4.0, kind='tt1'):
    Nz = int(zf * L); f0 = values(B.Metric('flat', L=L, d=4), L, Lt, m, Lam, Nz); Pi = {}
    for n in (1, 2):
        fp = values(B.Metric(kind, eps=DL, n=n, L=L, d=4), L, Lt, m, Lam, Nz)
        fm = values(B.Metric(kind, eps=-DL, n=n, L=L, d=4), L, Lt, m, Lam, Nz)
        Pi[n] = {k: (fp[k] + fm[k] - 2 * f0[k]) / DL ** 2 for k in f0}
    return {k: 2 * (Pi[2][k] - Pi[1][k]) for k in Pi[1]}


if __name__ == '__main__':
    out = ROOT / 'results/EX-GC174X/cont.json'; res = json.loads(out.read_text()) if out.exists() else {}
    for L in [float(x) for x in (sys.argv[1:] or ['8'])]:
        t0 = time.process_time(); key = f'L{L}_Lt2.0_Lam6.0_z4.0'
        res[key] = {str(m): D_all(L, m=m) for m in BASE}; res[key]['cpu_s'] = time.process_time() - t0
        print(key, json.dumps(res[key]), flush=True); out.write_text(json.dumps(res, indent=1) + '\n')
