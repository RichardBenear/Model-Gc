"""EX-GC97 Stage B (exploratory): does event counting give matter's coupling weights? 1+1D classical staggered Dirac field
with the attractive Lorentz-scalar contact (lattice Gross-Neveu / Soler), stationary solitary waves chi = e^{-i w t} phi.

Flat Hamiltonian (sites x = 0..n-1, spacing h; cell k = sites 2k (upper u) and 2k+1 (lower d), cell size a = 2h):
  H = sum_x hop_x + sum_x m (-1)^x |chi_x|^2 + sum_k V_k,
  hop_x = -(i/2h)(chi_x* chi_{x+1} - c.c.),   V_k = -(G/2a) (|chi_2k|^2 - |chi_2k+1|^2)^2.
Lapse weights (all identical at N = 1):
  hop: N_x N_{x+1};  mass: N_x;  contact:
    C     : covariant, ((N_2k + N_2k+1)/2)^2 for the whole V_k;
    R1site: R1 per monomial: |chi_x|^4 pieces (one-site events) N_x, cross piece N_2k N_2k+1;
    R1nn  : R1 with the whole cell contact as one two-site event, N_2k N_2k+1.
Plan: spec/EX-GC97_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc97.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy
from scipy.optimize import root
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC97'; REC = OUT / 'records'
M, G, L = 1.0, 1.0, 40.0
WS = (0.9, 0.7, 0.5); HS = (0.2, 0.1, 0.05); COUPLINGS = ('C', 'R1site', 'R1nn')
GS = (1e-4, 5e-5); DTS = (0.005, 0.0025); US = (0.05, 0.1)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


class Lat:
    def __init__(self, h):
        self.h = h; self.a = 2 * h; self.K = int(round(2 * L / self.a)) | 1; self.n = 2 * self.K   # odd cell count: centre cell
        self.x = (np.arange(self.n) - 2 * (self.K // 2)) * h          # site positions; centre cell's upper site at x = 0
        self.sg = np.where(np.arange(self.n) % 2 == 0, 1.0, -1.0)

    # ---- energy pieces (arrays) for weights
    def pieces(self, c):
        h, a = self.h, self.a; cn = np.conj(c)
        hop = np.zeros(self.n); hop[:-1] = np.real(-(1j / (2 * h)) * (cn[:-1] * c[1:] - c[:-1] * np.conj(c[1:])))
        mass = M * self.sg * np.abs(c) ** 2
        r = np.abs(c) ** 2; re, ro = r[0::2], r[1::2]
        os_e, os_o, cross = -(G / (2 * a)) * re ** 2, -(G / (2 * a)) * ro ** 2, (G / a) * re * ro
        return hop, mass, os_e, os_o, cross

    def weights(self, N, coupling):
        """Weights (and their dN derivatives are taken by FD-free formulas in charge()) for each piece."""
        wh = np.zeros(self.n); wh[:-1] = N[:-1] * N[1:]; wm = N.copy(); Ne, No = N[0::2], N[1::2]
        if coupling == 'C':
            wc = ((Ne + No) / 2) ** 2; return wh, wm, wc, wc, wc
        if coupling == 'R1site':
            return wh, wm, Ne, No, Ne * No
        if coupling == 'R1nn':
            return wh, wm, Ne * No, Ne * No, Ne * No
        raise ValueError(coupling)

    def H(self, c, N=None, coupling='C'):
        N = np.ones(self.n) if N is None else N
        return float(sum((w * p).sum() for w, p in zip(self.weights(N, coupling), self.pieces(c))))

    def charge(self, c, coupling):
        """Q_a = sum_x dH/dN_x at N = 1 (analytic: exponent of each piece's weight)."""
        hop, mass, oe, oo, cr = self.pieces(c)
        n_int = dict(C=(2, 2, 2), R1site=(1, 1, 2), R1nn=(2, 2, 2))[coupling]
        return float(2 * hop.sum() + mass.sum() + n_int[0] * oe.sum() + n_int[1] * oo.sum() + n_int[2] * cr.sum())

    def rhs(self, c, N, coupling):
        """i dc/dt = dH/dc* (Hamilton's equation for the complex field; H real)."""
        h, a = self.h, self.a; wh, wm, we, wo, wc = self.weights(N, coupling); r = np.abs(c) ** 2; re, ro = r[0::2], r[1::2]
        d = np.zeros(self.n, complex)
        t = -(1j / (2 * h)) * wh[:-1]                         # hop between x and x+1
        d[:-1] += t * c[1:]; d[1:] += np.conj(t) * c[:-1]
        d += wm * M * self.sg * c
        de = (-(G / a) * we * re + (G / a) * wc * ro); do = (-(G / a) * wo * ro + (G / a) * wc * re)
        d[0::2] += de * c[0::2]; d[1::2] += do * c[1::2]
        return -1j * d

    def step(self, c, dt, N, coupling):
        f = lambda y: self.rhs(y, N, coupling)
        k1 = f(c); k2 = f(c + dt / 2 * k1); k3 = f(c + dt / 2 * k2); k4 = f(c + dt * k3)
        return c + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    def P(self, c):
        """Lattice momentum: sum chi* (-i d/dx) chi with the same-sublattice central difference (cell spacing a)."""
        d = np.zeros(self.n, complex); d[2:-2] = (c[4:] - c[:-4]) / (2 * self.a)
        return float(np.real(np.conj(c) * (-1j) * d).sum())

    # ---- stationary solitary wave: chi_2k = A_k e^{-iwt}, chi_2k+1 = i B_k e^{-iwt}, A, B real
    def solve(self, w):
        h, a, K = self.h, self.a, self.K; xc = self.x[0::2]; xd = self.x[1::2]; kap = np.sqrt(M * M - w * w)
        den = lambda x: M + w * np.cosh(2 * kap * x)
        amp = np.sqrt(2 * kap ** 2 / G)
        A0 = np.sqrt(a) * amp * np.sqrt(M + w) * np.cosh(kap * xc) / den(xc)
        B0 = -np.sqrt(a) * amp * np.sqrt(M - w) * np.sinh(kap * xd) / den(xd)

        def F(z):
            A, B = z[:K], z[K:]; s = (A * A - B * B) / a
            Bm = np.r_[0.0, B[:-1]]; Ap = np.r_[A[1:], 0.0]
            fA = (B - Bm) / (2 * h) + M * A - G * s * A - w * A
            fB = -(Ap - A) / (2 * h) - M * B + G * s * B - w * B
            return np.r_[fA, fB]
        sol = root(F, np.r_[A0, B0], method='hybr', options=dict(xtol=1e-14, maxfev=200000))
        z = sol.x; res = float(np.abs(F(z)).max())
        c = np.zeros(self.n, complex); c[0::2] = z[:K]; c[1::2] = 1j * z[K:]
        return c, res, bool(sol.success)

    def boost(self, c, w, u):
        """Lorentz boost of the stationary state: psi'(x', 0) = S e^{i w gamma u x'} phi(gamma x'), S = exp(theta sigma_x/2)."""
        g = 1 / np.sqrt(1 - u * u); th = np.arctanh(u); ch, sh = np.cosh(th / 2), np.sinh(th / 2)
        xu, xd = self.x[0::2], self.x[1::2]
        A = CubicSpline(xu, np.real(c[0::2])); B = CubicSpline(xd, np.imag(c[1::2]))      # phi_u = A, phi_d = i B
        up = lambda x: A(g * x); dn = lambda x: 1j * B(g * x)
        cu = (ch * up(xu) + sh * dn(xu)) * np.exp(1j * w * g * u * xu)
        cd = (sh * up(xd) + ch * dn(xd)) * np.exp(1j * w * g * u * xd)
        out = np.zeros(self.n, complex); out[0::2] = cu; out[1::2] = cd; return out


def site_charge(lat, c, coupling):
    """q_x = dH/dN_x at N = 1, from each piece's weight."""
    hop, mass, oe, oo, cr = lat.pieces(c); q = mass.copy(); q[:-1] += hop[:-1]; q[1:] += hop[:-1]
    if coupling == 'R1site':
        q[0::2] += oe + cr; q[1::2] += oo + cr
    else:                                  # C: d((Ne+No)/2)^2/dNe = 1; R1nn: d(Ne No)/dNe = 1
        t = oe + oo + cr; q[0::2] += t; q[1::2] += t
    return q


def rate(lat, c, N, coupling, dt):
    return (lat.P(lat.step(c, dt, N, coupling)) - lat.P(lat.step(c, -dt, N, coupling))) / (2 * dt)


def body(h, w):
    t0 = time.process_time(); lat = Lat(h); c, res, ok = lat.solve(w)
    hop, mass, oe, oo, cr = lat.pieces(c); E = lat.H(c)
    r = dict(h=h, w=w, n=lat.n, solve_res=res, solve_ok=ok, E=E, E_hop=float(hop.sum()), E_mass=float(mass.sum()),
             E_os=float(oe.sum() + oo.sum()), E_cross=float(cr.sum()), Qcharge=float((np.abs(c) ** 2).sum()),
             derrick=float((hop.sum() + oe.sum() + oo.sum() + cr.sum()) / E), edge=float(np.abs(c[:4]).max() + np.abs(c[-4:]).max()))
    # stationarity check: one flat step keeps |chi| (rotating phase only)
    c1 = lat.step(c, 0.005, np.ones(lat.n), 'C'); r['stat_dev'] = float(np.abs(np.abs(c1) - np.abs(c)).max() / np.abs(c).max())
    r['stat_phase_w'] = float(-np.angle(c1[2 * (lat.K // 2)] / c[2 * (lat.K // 2)]) / 0.005)
    # inertia (flat, coupling-independent)
    Mb = {}
    for u in US:
        cb = lat.boost(c, w, u); g = 1 / np.sqrt(1 - u * u)
        Mb[f'{u:g}'] = dict(P=lat.P(cb), H=lat.H(cb), M=lat.P(cb) / (g * u), Hg=lat.H(cb) / g, Qc=float((np.abs(cb) ** 2).sum()))
    r['boost'] = Mb; m1, m2 = Mb['0.05']['M'], Mb['0.1']['M']; r['M_i'] = (4 * m1 - m2) / 3
    rng = np.random.default_rng(97); cpl = {}
    for cp in COUPLINGS:
        Qa = lat.charge(c, cp); qs = site_charge(lat, c, cp); fd = []
        for s in list(np.argsort(np.abs(c))[-4:]) + list(rng.choice(np.flatnonzero(np.abs(c) > 1e-3 * np.abs(c).max()), 4, replace=False)):
            W = []
            for dn in (0.1, -0.1):
                N = np.ones(lat.n); N[s] += dn; W.append(lat.weights(N, cp))
            dH = sum(((wp - wm) * pc).sum() for wp, wm, pc in zip(W[0], W[1], lat.pieces(c)))   # H(N+) - H(N-) piece by piece
            fd.append(abs(dH / 0.2 - qs[s]) / abs(qs[s]))
        assert abs(qs.sum() / Qa - 1) < 1e-12
        F = {}
        for g in GS:
            for sgn in (1, -1):
                for dt in (DTS if g == GS[0] else DTS[:1]):
                    F[f'{sgn * g:g}_{dt:g}'] = rate(lat, c, 1 + sgn * g * lat.x, cp, dt)
        Qp = lambda g, dt: -(F[f'{g:g}_{dt:g}'] - F[f'{-g:g}_{dt:g}']) / (2 * g)
        cpl[cp] = dict(Q_a=Qa, fd_max_rel=float(max(fd)), F=F, Q_p=Qp(GS[0], DTS[0]), Q_p_dt2=Qp(GS[0], DTS[1]), Q_p_g2=Qp(GS[1], DTS[0]),
                       F_even=(F[f'{GS[0]:g}_{DTS[0]:g}'] + F[f'{-GS[0]:g}_{DTS[0]:g}']) / 2)
        cpl[cp]['lin_rel'] = abs(cpl[cp]['Q_p_g2'] / cpl[cp]['Q_p'] - 1); cpl[cp]['dt_rel'] = abs(cpl[cp]['Q_p_dt2'] / cpl[cp]['Q_p'] - 1)
    r['couplings'] = cpl; r['cpu_s'] = time.process_time() - t0; r['meta'] = meta(); return r


def run():
    REC.mkdir(parents=True, exist_ok=True); used = 0.0
    for h in HS:
        for w in WS:
            f = REC / f'body_h{h:g}_w{w:g}.json'
            if f.exists():
                used += json.loads(f.read_text())['cpu_s']; continue
            r = body(h, w); used += r['cpu_s']; f.write_text(json.dumps(r, indent=1) + '\n')
            print('h %g w %g done %.0f cpu-s E %.6f M/E %.6f' % (h, w, r['cpu_s'], r['E'], r['M_i'] / r['E']) +
                  ''.join(' | %s Qa/E %.6f Qp/Qa %.6f' % (k, v['Q_a'] / r['E'], v['Q_p'] / v['Q_a']) for k, v in r['couplings'].items()),
                  'cpu-h', round(used / 3600, 3), flush=True)
            if used > 0.9 * 3600: print('IN-RUN STOP'); return


if __name__ == '__main__':
    {'run': run}[sys.argv[1]]()
