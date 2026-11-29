"""EX-GC73: an independent weak-field prediction of the co-moving pair observable. Linear response in kappa, quasi-static
co-moving fields, packets evolving freely (exactly, mode by mode). Two versions of the same calculation:
  LAT  - lattice dispersion and spinors (the run's own packets), lattice charge q = dH/dN and link momentum P, lattice
         co-moving Laplacian symbol;
  CONT - continuum Dirac packets (same Gaussian, centre, width and k0; continuum spinors), continuum densities
         q = T00 + T^ii = m psi^+ beta psi + 2 Re psi^+ alpha.(-i grad) psi, j = T0x = Re psi^+ (-i d_x) psi, continuum
         kernel 1/((1 - V^2) kx^2 + ky^2 + kz^2), free space (zero-padded FFT).
Force on packet 1 from packet 2's fields: dPy/dt = -sum q1 d_y phi2 + sum j1 d_y beta2, with (op_V) phi = kappa q,
(op_V) beta = lam kappa j (PN2 at linear order). Py(t) integrated on the run's time grid, F1 by the same quadratic fit.
LAT checks the framework against the measured runs; CONT is the weak-field (linearised) prediction of our continuum
equations, which 51/62 identified with weak-field GR in this gauge (lambda = 4). Plan: spec/EX-GC73_plan.md. EXPLORATORY.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc67 as E67, exgc72 as E72   # E72 registers f08, f12 (and E71's m045, m08, m10)

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC73"
AL, BE = np.array(G.AL), G.BE


def kgrid(n):
    k = 2 * np.pi * np.fft.fftfreq(n); return np.stack(np.meshgrid(k, k, k, indexing="ij"), -1)


def packet_amp(n, m, x0, sigma, k0, mode):
    """k-space spinor amplitudes a_k of the nominal packet (LAT: exactly S.packet_k's construction before the inverse FFT)."""
    K = kgrid(n); d = K - np.asarray(k0, float); d = (d + np.pi) % (2 * np.pi) - np.pi
    Kp = np.sin(K) if mode == "LAT" else np.asarray(k0, float) + d           # continuum packet: unwrapped momentum around k0
    h = np.einsum("...j,jab->...ab", Kp, AL) + m * BE; E = np.sqrt(np.sum(Kp ** 2, -1) + m * m)
    P = 0.5 * (np.eye(4) + h / E[..., None, None]); g = np.exp(-np.sum(d ** 2, -1) * sigma ** 2 / 2) * np.exp(-1j * (K @ np.asarray(x0, float)))
    a = P @ np.array([1, 0, 0, 0], complex); a = a / np.linalg.norm(a, axis=-1, keepdims=True) * g[..., None]
    return a, Kp, E


def evolve_amp(a, Kp, E, t):
    """exact free evolution: positive and negative energy parts with exp(-+iEt) (LAT: the face zeroing is not applied)."""
    h = np.einsum("...j,jab->...ab", Kp, AL) + BE * MASS[0]
    Pp = 0.5 * (np.eye(4) + h / E[..., None, None]); ap = np.einsum("...ab,...b->...a", Pp, a); am = a - ap
    return ap * np.exp(-1j * E * t)[..., None] + am * np.exp(1j * E * t)[..., None]


MASS = [0.0]


def densities(a, Kp, n, m, mode):
    psi = np.fft.ifftn(a, axes=(0, 1, 2)); psi = psi / np.linalg.norm(psi)
    if mode == "LAT":
        return psi, G.charge(psi, np.ones((n, n, n)), m, 0.0), T53.link_P(psi)[0]
    K = Kp; pk = np.fft.fftn(psi, axes=(0, 1, 2))
    rb = np.real(np.sum(psi.conj() * (psi @ BE.T), -1)); q = m * rb
    for ax in range(3):
        dpsi = np.fft.ifftn(1j * K[..., ax][..., None] * pk, axes=(0, 1, 2))        # d_ax psi (spectral)
        q += 2 * np.real(np.sum(psi.conj() * ((-1j * dpsi) @ AL[ax].T), -1))
    dx = np.fft.ifftn(1j * K[..., 0][..., None] * pk, axes=(0, 1, 2)); j = np.real(np.sum(psi.conj() * (-1j * dx), -1))
    return psi, q, j


PAD = 3


class Kernel:
    """free-space solver of ((1 - V^2) d_xx + d_yy + d_zz) u = s and its d_y, on a 2n zero-padded grid."""
    def __init__(self, n, V, mode, pad=PAD):
        self.n = n; M = pad * n; self.M = M; k = 2 * np.pi * np.fft.fftfreq(M); KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
        sym = (lambda x: 2 - 2 * np.cos(x)) if mode == "LAT" else (lambda x: x * x)
        L = (1 - V * V) * sym(KX) + sym(KY) + sym(KZ); L[0, 0, 0] = 1.0; self.inv = -1.0 / L; self.inv[0, 0, 0] = 0.0
        self.dy = (1j * np.sin(KY)) if mode == "LAT" else (1j * KY)            # LAT: central difference
    def dy_field(self, s):
        n = self.n; M = self.M; sp = np.zeros((M, M, M)); sp[:n, :n, :n] = s
        u = np.fft.ifftn(self.inv * self.dy * np.fft.fftn(sp)).real; return u[:n, :n, :n]


def force_history(grid, V, mode, ts):
    """(lapse part, shift part per unit lambda) of dPy/dt on packet 1 at each t; kappa as in the run."""
    g = E67.GRID[grid]; n, m, sig, sep = g["n"], g["m"], g["sig"], g["sep"]; MASS[0] = m; c = n // 2
    k0 = S.k_for_v(V, m, 0.0) if V else 0.0; _, _, kap, _, _ = E67.setup(V, 0.5, g)
    x1 = (c, c - sep // 2, c); x2 = (c, c + sep - sep // 2, c)
    a1, Kp, E = packet_amp(n, m, x1, sig, (k0, 0, 0), mode); a2, _, _ = packet_amp(n, m, x2, sig, (k0, 0, 0), mode); ker = Kernel(n, V, mode)
    FL, FS = [], []
    for t in ts:
        _, q1, j1 = densities(evolve_amp(a1, Kp, E, t), Kp, n, m, mode); _, q2, j2 = densities(evolve_amp(a2, Kp, E, t), Kp, n, m, mode)
        FL.append(float(-np.sum(q1 * ker.dy_field(kap * q2)))); FS.append(float(np.sum(j1 * ker.dy_field(kap * j2))))
    w = np.abs(a1) ** 2; w = w.sum(-1); vE = float(np.sum(w * Kp[..., 0]) / np.sum(w * E))     # flat-N centre-of-energy velocity (k-space)
    return np.array(FL), np.array(FS), dict(kappa=kap, k0=k0, vE=vE)


def F1_of(ts, F):
    """Py(t) = integral of F (cubic interpolation of the sampled force onto a 0.01 grid, trapezoid), then the run's estimator:
    linear coefficient of a quadratic fit on the run's own record grid (dt = 0.1)."""
    from scipy.interpolate import CubicSpline
    tf = np.linspace(0, ts[-1], int(round(ts[-1] / 0.01)) + 1); Ff = CubicSpline(ts, F)(tf)
    P = np.concatenate([[0.0], np.cumsum(0.5 * (Ff[1:] + Ff[:-1]) * np.diff(tf))]); tr = np.round(np.arange(0, ts[-1] + 1e-9, 0.1), 10)
    return float(np.polyfit(tr, np.interp(tr, tf, P), 2)[1])


def predict(grid, mode, lam_list=(3.7, 4.0, 4.26), dt=0.5):
    T = E67.GRID[grid]["T"]; ts = np.round(np.arange(0, T + 1e-9, dt), 10); out = {}
    for V in (0.0, 0.2):
        FL, FS, info = force_history(grid, V, mode, ts); out[str(V)] = dict(F1_lapse=F1_of(ts, FL), F1_shift_per_lam=F1_of(ts, FS), F0_lapse=FL[0], **info)
    r, mv = out["0.0"], out["0.2"]; F0 = r["F1_lapse"] + 4.0 * r["F1_shift_per_lam"]
    A = mv["F1_lapse"] / F0 / np.sqrt(0.96); B = mv["F1_shift_per_lam"] / F0 / np.sqrt(0.96); fE = np.sqrt(0.96) / np.sqrt(1 - mv["vE"] ** 2)
    out["R_nom"] = {str(l): A + l * B for l in lam_list}; out["R_E"] = {str(l): (A + l * B) * fE for l in lam_list}
    out["lam_star_nom"] = (1 - A) / B; out["lam_star_E"] = (1 / fE - A) / B; out["grid"] = grid; out["mode"] = mode
    return out


def check_newton(grid="f12"):
    """C1: CONT rest pair at t = 0 against the exact force between two overlapping Gaussian spheres (density std sigma/sqrt 2)."""
    g = E67.GRID[grid]; FL, FS, info = force_history(grid, 0.0, "CONT", [0.0])
    n, m, sig, sep = g["n"], g["m"], g["sig"], g["sep"]; c = n // 2; a, Kp, E = packet_amp(n, m, (c, c, c), sig, (0, 0, 0), "CONT")
    _, q, _ = densities(a, Kp, n, m, "CONT"); Q = float(q.sum()); pt = info["kappa"] * Q * Q / (4 * np.pi * sep ** 2)
    from scipy.special import erf
    s = sig / np.sqrt(2); u = sep / (2 * s); fac = erf(u) - sep / (s * np.sqrt(np.pi)) * np.exp(-u * u)     # two overlapping Gaussian spheres
    return dict(F=FL[0], point=pt, overlap_factor=fac, gauss=pt * fac, rel=FL[0] / (pt * fac) - 1, Q=Q)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "check":
        res = check_newton()
    else:
        grid, mode = job.split("_"); res = predict(grid, mode)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC73_{job}.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float)[:1500])
