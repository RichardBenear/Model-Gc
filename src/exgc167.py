"""EX-GC167: the GC166 bag computed fully in spherical geometry with a free radial profile. Our construction.

Plan: spec/EX-GC167_plan.md. Engine pieces:
  * theta(r): cubic spline through node values at r = 0, 5, ..., 85 (free, logistic map into [pi/64, pi]) and
    r = 90 (fixed at pi), clamped theta' = 0 at both ends, theta = pi beyond 90.
  * energy(): E_rho = N eps0 + n * Int 4 pi r^2 [V(theta) + rho Z(theta)/2 theta'^2] dr (V(pi) = 0), eps0 from the
    GC165 radial Dirac finite-difference solver with mass 2 t sin(theta / 2n).
  * slab_rho(): exact flat slab theta(|x|) with the profile's shape (GC166 determinant engine) -> rho_pl.
  * geometry(): exact-kernel / gradient-expansion ratio of the gradient energy, sphere vs slab (quadratic order).
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5
import exgc166 as X

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC167'
T = X.T
TH_MIN = np.pi / 64
RK = np.arange(0.0, 90.1, 5.0)          # 19 nodes, the last fixed at pi
NFREE = len(RK) - 1


def minf_of(n):
    return 2 * T * np.sin(np.pi / (2 * n))


def tables(n):
    if n == 24:
        A = json.loads((D / 'exgc167_tables24.json').read_text())
    else:
        A = json.loads((ROOT / 'results/EX-GC166/exgc166_A.json').read_text())
    rows = sorted([r for r in A['Z'] if r['n'] == n], key=lambda r: r['theta'])
    return CubicSpline([r['theta'] for r in rows], [r['Z'] for r in rows]), CubicSpline(A['thetaV'], A['V'][str(n)])


def node_values(p):
    return np.r_[TH_MIN + (np.pi - TH_MIN) / (1 + np.exp(-np.asarray(p))), np.pi]


def params_of(vals):
    v = np.clip(np.asarray(vals[:NFREE]), TH_MIN + 1e-9, np.pi - 1e-9)
    u = (v - TH_MIN) / (np.pi - TH_MIN)
    return np.log(u / (1 - u))


def fermi_nodes(R, w, th_c):
    f = 1 / (1 + np.exp((RK - R) / w))
    return np.pi - (np.pi - th_c) * f


def make(vals, r, scale=1.0):
    """theta and theta' on r for node values (optionally rescaled: theta(r / scale))."""
    s = CubicSpline(RK * scale, vals, bc_type=((1, 0.0), (1, 0.0)))
    inside = r <= RK[-1] * scale
    th = np.where(inside, s(np.minimum(r, RK[-1] * scale)), np.pi)
    dth = np.where(inside, s(np.minimum(r, RK[-1] * scale), 1), 0.0)
    return np.clip(th, TH_MIN, np.pi), dth


class Bag:
    def __init__(self, n, nr=1200):
        self.n, self.nr = n, nr
        self.Zs, self.Vs = tables(n)
        self.minf = minf_of(n)
        self.rmax = RK[-1] * 1.3 + 25 / self.minf
        self.r = np.linspace(self.rmax / nr, self.rmax, nr)

    def parts(self, vals, scale=1.0, solver='fd'):
        th, dth = make(vals, self.r, scale)
        m = 2 * T * np.sin(th / (2 * self.n))
        e0 = B5.fd_e0(self.r, m, self.minf) if solver == 'fd' else B5.dirac_e0(self.r, m, self.minf)
        w4 = 4 * np.pi * self.r ** 2
        Vint = self.n * np.trapezoid(w4 * self.Vs(th), self.r)
        Gint = self.n * np.trapezoid(w4 * 0.5 * self.Zs(th) * dth ** 2, self.r)
        return e0, Vint, Gint

    def energy(self, vals, N, rho, scale=1.0, solver='fd'):
        e0, V, G = self.parts(vals, scale, solver)
        return N * e0 + V + rho * G

    def optimize(self, start_vals, N, rho, maxiter=400):
        F = N * self.minf
        f = lambda p: self.energy(node_values(p), N, rho) / F
        res = minimize(f, params_of(start_vals), method='L-BFGS-B',
                       options=dict(maxiter=maxiter, ftol=1e-12, gtol=1e-9, eps=1e-5))
        vals = node_values(res.x)
        return dict(ratio=float(res.fun), vals=vals.tolist(), nit=int(res.nit), nfev=int(res.nfev),
                    message=str(res.message))


def shape_info(vals):
    r = np.linspace(0, 90, 9001)
    th, _ = make(np.asarray(vals), r)
    th0 = th[0]
    half = np.pi - (np.pi - th0) / 2
    f = (np.pi - th) / (np.pi - th0)
    def cross(level):
        i = np.argmax(f < level)
        return float(r[i]) if f[-1] < level else None
    return dict(theta_center=float(th0), R_half=cross(0.5), r90=cross(0.9), r10=cross(0.1),
                theta85=float(make(np.asarray(vals), np.array([85.0]))[0][0]))


# ---------------- exact flat slab with the profile's shape ----------------
def slab_rho(n, vals, Lx=240, order=32, Vtab=None):
    """rho_pl = (W_slab - Sum V_local(theta(x))) / Sum Z/2 theta'^2 for theta(|x|) on a periodic line."""
    s = X.Slab(Lx, order)
    th, dth = make(np.asarray(vals), np.abs(s.x))
    Wslab = s.W_profile(n, th)
    # local potential from the same determinant: uniform profiles on a theta grid, spline
    if Vtab is None:
        Vtab = np.pi * np.linspace(1 / 64, 1, 23)
    if isinstance(Vtab, dict):                      # cached uniform energies {'theta': [...], 'V': [...]}
        tg, Vu = np.array(Vtab['theta']), np.array(Vtab['V'])
    else:
        tg = np.asarray(Vtab)
        Vu = np.array([s.W_profile(n, np.full(Lx, t)) / Lx for t in tg])
    Vloc = CubicSpline(tg, Vu)
    Zs, _ = tables(n)
    loc = float(np.sum(Vloc(th)))
    grad_GE = float(np.sum(0.5 * Zs(th) * dth ** 2))
    return dict(Lx=Lx, Vtab=dict(theta=tg.tolist(), V=Vu.tolist()), Wslab=Wslab, Vlocal=loc, nonlocal_part=Wslab - loc, grad_GE=grad_GE,
                rho_pl=(Wslab - loc) / grad_GE)


# ---------------- exact-kernel geometry factor ----------------
def transforms(vals, q):
    r = np.linspace(0, 90, 9001)
    th, _ = make(np.asarray(vals), r)
    dl = th - np.pi
    qr = np.outer(q, r)
    F3 = 4 * np.pi * np.trapezoid(r ** 2 * dl * np.sinc(qr / np.pi), r, axis=1)
    F1 = 2 * np.trapezoid(dl * np.cos(qr), r, axis=1)
    return F3, F1


def geometry(vals, run, Z):
    """r_sph, r_pl and g for one kernel run (dict with q, wq, Pi0, Pi); Z = gradient-expansion stiffness at theta0."""
    q, wq = np.array(run['q']), np.array(run['wq'])
    dP = np.array(run['Pi']) - run['Pi0']
    F3, F1 = transforms(vals, q)
    num3, den3 = np.sum(wq * q ** 2 * dP * F3 ** 2), np.sum(wq * q ** 2 * Z * q ** 2 * F3 ** 2)
    num1, den1 = np.sum(wq * dP * F1 ** 2), np.sum(wq * Z * q ** 2 * F1 ** 2)
    rs, rp = num3 / den3, num1 / den1
    tail = dict(F3=float(abs(F3[-1]) / np.max(abs(F3))), F1=float(abs(F1[-1]) / np.max(abs(F1))))
    return dict(theta0=run['theta0'], k=run['k'], r_sph=float(rs), r_pl=float(rp), g=float(rs / rp), tail=tail)
