"""EX-GC166: firm up the EX-GC165 trapped-fermion bag (heavier regulators, exact wall energy). Our construction.

Plan: spec/EX-GC166_plan.md (with its pre-run implementation addendum).
Engine pieces:
  * fields(): light field + PV set B (1.2, 1.5, 1.8), paired +-M, weights STr 1 = STr M^2 = STr M^4 = 0.
  * Z_of(): twist stiffness from the EX-GC165 closed-form kernel (gradient expansion), ring hop T = 0.5.
  * V_curve(): closed-form ring energy per ring site (EX-GC164/165 path).
  * slab_W(): exact vacuum energy per transverse cell for a planar twist profile theta(x): for each field and ring
    mode, the Whitney 4D operator splits into two 2Lx blocks D = [[mu, B], [-B^dag, mu*]] (B = x-derivative
    factor b(p) as a circulant). Transverse momenta enter D^dag D as + S_perp * 1 exactly, so
    ln|det D(S)| = 1/2 sum_i ln(lambda_i + S), lambda_i = eig(D^dag D at S = 0); averaged over S with nodes3.
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc164 as E4
import exgc165 as E5

T = 0.5
SET_B = (1.2, 1.5, 1.8)
NS = (4, 8, 16)


def fields(Ms=SET_B):
    c = E4.weights(Ms)[1:]
    return [(1.0, 0.0)] + [(ci / 2, s * M) for ci, M in zip(c, Ms) for s in (1, -1)]


def mu(M, t, n, j, th):
    return M + t * (1 - np.exp(1j * (2 * np.pi * j + th) / n))


# ---------------- gradient expansion (EX-GC165 kernel) ----------------
def Pi_tot(G, n, th, q, t=T, Ms=SET_B):
    return sum(c * G.Pi(M, t, n, j, th, q) for c, M in fields(Ms) for j in range(n)) / n


def Z_of(G, n, th, t=T, Ms=SET_B):
    p0 = Pi_tot(G, n, th, 0.0, t, Ms)
    z = [(Pi_tot(G, n, th, q, t, Ms) - p0) / q ** 2 for q in E5.QS]
    r1, r2 = (4 * z[0] - z[1]) / 3, (4 * z[1] - z[2]) / 3
    return p0, z, (16 * r1 - r2) / 15


def V_curve(n, thetas, grid, t=T, Ms=SET_B, subtract_pi=True):
    S, W = grid
    tot = np.zeros(len(thetas))
    for c, M in fields(Ms):
        a, b = M + t, t
        if a == 0:
            continue
        A, B = S + a * a + b * b, 2 * a * b
        r = (A - np.sqrt(A * A - B * B)) / abs(B)
        q = (np.sign(B) * r) ** n
        tot += c * -(8 / n) * np.array([float(W @ np.log(1 - 2 * q * np.cos(th) + q * q)) for th in thetas])
    if subtract_pi:
        tot -= c_pi(n, grid, t, Ms)
    return tot


def c_pi(n, grid, t, Ms):
    return V_curve(n, [np.pi], grid, t, Ms, subtract_pi=False)[0]


# ---------------- exact slab ----------------
class Slab:
    def __init__(self, Lx=160, order=32):
        self.Lx = Lx
        p = 2 * np.pi * np.fft.fftfreq(Lx)
        F = np.fft.fft(np.eye(Lx), axis=0)                 # F[p, x]
        self.B1 = (np.conj(F).T * E5.bfun(p)) @ F / Lx        # circulant with symbol b(p)
        self.B2 = self.B1.conj().T
        self.x = np.arange(Lx) - (Lx - 1) / 2
        self.S, self.W = E4.nodes3(order)
        # g1(lambda) = <ln(lambda + S)>_S tabulated on a log grid (cubic spline in ln lambda); exact below 1e-12
        from scipy.interpolate import CubicSpline
        ll = np.linspace(np.log(1e-12), np.log(200.0), 4001)
        self._g1 = CubicSpline(ll, np.log(np.exp(ll)[:, None] + self.S[None, :]) @ self.W)
        self._g0 = float(np.log(self.S) @ self.W)

    def g(self, lam, exact=False):
        """sum_i <ln(lambda_i + S)>_S"""
        lam = np.maximum(lam, 0.0)
        if exact:
            return float(np.sum(np.log(lam[:, None] + self.S[None, :]) @ self.W))
        small = lam < 1e-12
        return float(np.sum(self._g1(np.log(np.where(small, 1e-12, lam)))) + 0.0 * small.sum())

    def lam(self, m, block=1):
        B = self.B1 if block == 1 else self.B2
        Lx = self.Lx
        D = np.zeros((2 * Lx, 2 * Lx), complex)
        D[:Lx, :Lx] = np.diag(m); D[:Lx, Lx:] = B
        D[Lx:, :Lx] = -B.conj().T; D[Lx:, Lx:] = np.diag(np.conj(m))
        return np.linalg.eigvalsh(D.conj().T @ D)

    def W_field(self, m, both=True):
        """energy per transverse cell (summed over x) for one field, one ring mode, weight 1.
        16 components = 4 copies of the 4Lx operator; each 4Lx operator = blocks 1 and 2."""
        l1 = 0.5 * self.g(self.lam(m, 1))
        l2 = 0.5 * self.g(self.lam(m, 2)) if both else l1     # block 2 = block 1 (gate G3)
        return -4 * (l1 + l2)

    def W_profile(self, n, theta_x, t=T, Ms=SET_B):
        """per ring site, all fields and modes"""
        return sum(c * self.W_field(mu(M, t, n, j, theta_x)) for c, M in fields(Ms) for j in range(n)) / n

    def profile(self, w, th_in, Rp=24.0):
        f = 1 / (1 + np.exp(np.clip((np.abs(self.x) - Rp) / w, -60, 60)))
        return np.pi - (np.pi - th_in) * f, f
