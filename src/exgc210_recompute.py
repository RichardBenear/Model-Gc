"""EX-GC210 separate recomputation.  CVM, our construction.   python src/exgc210_recompute.py
Shares nothing with src/exgc210.py except the setups.  Different routes:
 P1  ground state built from analytic plane waves (no diagonalisation); the gauge change applied to C by the site
     unitary, not by re-solving a gauge-transformed Hamiltonian; entropies of all intervals via eigvals of (2C - 1).
 P2  closed form: arg w = Phi / L for the centred Fermi sea, so theta = -2 Phi / L must equal 2 pi m / L, i.e. Phi in pi Z.
 P3  closed form E(Phi)/L = -(2/L) cos(Phi/L) sin(pi N / L) / sin(pi / L); in the uniform gauge the occupied plane waves
     do not depend on Phi, so the state and every entropy are unchanged.
 P4  correlations C(r) = (1/L) sum_occ e^{i k r} summed directly; entropy via eigvals of (2C - 1)."""
import sys, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]


def C_from(L, ms):
    r = np.subtract.outer(np.arange(L), np.arange(L))       # C_xy = (1/L) sum e^{-ik x} e^{ik y}
    return sum(np.exp(-2j * np.pi * m * r / L) for m in ms) / L


def S_of(C, sites):
    lam = np.clip(np.linalg.eigvalsh(2 * C[np.ix_(sites, sites)] - np.eye(len(sites))), -1 + 1e-15, 1 - 1e-15)
    p = (1 + lam) / 2; return float(-(p * np.log(p) + (1 - p) * np.log(1 - p)).sum())


out = {}
L, Phi = 18, np.pi / 2; ms = range(-4, 5)
C = C_from(L, ms); A = np.full(L, Phi / L)
chi = np.random.default_rng(7).uniform(0, 2 * np.pi, L)
Cg = np.exp(-1j * chi)[:, None] * C * np.exp(1j * chi)[None, :]; Ag = A + np.roll(chi, -1) - chi
bond = lambda C, A: np.array([np.exp(1j * A[x]) * C[(x + 1) % L, x] for x in range(L)])
Sall = lambda C: np.array([S_of(C, [(a + i) % L for i in range(l)]) for a in range(L) for l in range(1, L)])
out['P1'] = dict(bond_maxdiff=float(abs(bond(C, A) - bond(Cg, Ag)).max()), entropy_maxdiff=float(abs(Sall(C) - Sall(Cg)).max()))
w = bond(C, A)[0]
out['P2'] = dict(arg_w=float(np.angle(w)), Phi_over_L=Phi / L,
                 gap_closed_form=float(2 / L * min(abs(Phi - np.pi * k) for k in range(-3, 4))))
e = lambda L, Phi: -(2 / L) * np.cos(Phi / L) * np.sin(np.pi * (L // 2) / L) / np.sin(np.pi / L)
Ls = np.array([18, 34, 66, 130, 258]); de = np.array([e(l, Phi) - e(l, 0) for l in Ls])
out['P3'] = dict(de_bond={str(l): float(d) for l, d in zip(Ls, de)},
                 exponent=float(np.polyfit(np.log(Ls), np.log(de), 1)[0]), large_L_limit_de_L2=float(de[-1] * Ls[-1] ** 2))
L = 24; o1 = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 16]; o2 = [1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 15, 23]
C1, C2 = C_from(L, o1), C_from(L, o2)
nn = lambda C: np.array([C[(x + 1) % L, x] for x in range(L)])
out['P4'] = dict(nn_maxdiff=float(abs(nn(C1) - nn(C2)).max()), density_maxdiff=float(abs(np.diag(C1) - np.diag(C2)).max()),
                 conn_corr_maxdiff=float(abs(np.abs(C1[0, 1:]) ** 2 - np.abs(C2[0, 1:]) ** 2).max()),
                 dS_half=S_of(C1, list(range(12))) - S_of(C2, list(range(12))))
Path(ROOT / 'results/EX-GC210/EX-GC210_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
