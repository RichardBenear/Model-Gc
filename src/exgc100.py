"""EX-GC100 Stage B (exploratory): must a contact span a d-simplex? 2+1D classical Kogut-Susskind staggered Dirac field
with an attractive Lorentz-scalar cell contact (lattice Soler / Gross-Neveu); stationary solitary waves chi = e^{-iwt} phi.

Sites (i, j), spacing h, positions ((i-K)h, (j-K)h); cells 2x2 (a = 2h) with corner (2I, 2J).
  H = sum_links hop + sum_x m eps_x |chi_x|^2 + sum_cells V_c,
  hop on link (x, x+mu) = -(i/2h) eta_mu(x) (chi_x* chi_{x+mu} - c.c.),  eta_1 = 1, eta_2 = (-1)^i, eps = (-1)^{i+j},
  V_c = -(G/2a^2) S_c^2,  S_c = sum_{x in c} eps_x |chi_x|^2.
Lapse weights: hop N_x N_y, mass N_x; contact (whole V_c) by coupling:
  C: (cell-mean N)^3;  s1: N_00;  s2: N_00 N_10;  s3: N_00 N_10 N_01 (triangle);  s4: all four;
  R1mono: per monomial of S_c^2 (on-site |chi|^4 -> N_x, cross pair -> N_x N_y).
Plan: spec/EX-GC100_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc100.py dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy
import scipy.sparse as sps
from scipy.sparse.linalg import spsolve
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC100'; REC = OUT / 'records'
M, G, L = 1.0, 1.0, 16.0
WS = (0.9, 0.75, 0.6); HS = (0.2, 0.14, 0.1)
COUPLINGS = ('C', 's1', 's2', 's3', 's4', 'R1mono'); CEXP = dict(C=3, s1=1, s2=2, s3=3, s4=4)
GS = (1e-4, 5e-5); DTS = (0.005, 0.0025); US = (0.05, 0.1)
CORN = ((0, 0), (1, 0), (0, 1), (1, 1))
SSITES = dict(s1=CORN[:1], s2=CORN[:2], s3=CORN[:3], s4=CORN)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def townes():
    """Ground state R of R'' + R'/r - R + R^3 = 0 (R(0) = 2.20620086465...), as an interpolant on r >= 0."""
    R0 = 2.2062008646532; f = lambda r, y: [y[1], -y[1] / max(r, 1e-12) + y[0] - y[0] ** 3]
    s = solve_ivp(f, (1e-8, 6.0), [R0, 0.0], rtol=1e-12, atol=1e-14, dense_output=True)
    def R(r):
        r = np.asarray(r, float); f = r.ravel(); out = np.empty_like(f); m = f < 6.0
        out[m] = s.sol(f[m])[0] if m.any() else out[m]
        out[~m] = s.sol(6.0)[0] * np.exp(-(f[~m] - 6.0)) * np.sqrt(6.0 / f[~m])
        return out.reshape(r.shape)
    return R


class Lat:
    def __init__(self, h):
        self.h = h; self.a = 2 * h; K = int(round(L / self.a)); self.Kc = 2 * K; n = 2 * self.Kc; self.n = n
        self.ax = (np.arange(n) - self.Kc) * h          # site (Kc, Kc) at the origin (an even, eps = +1 site, cell corner)
        I, J = np.meshgrid(np.arange(n), np.arange(n), indexing='ij'); self.X, self.Y = self.ax[I], self.ax[J]
        self.eps = np.where((I + J) % 2 == 0, 1.0, -1.0); self.eta2 = np.where(I % 2 == 0, 1.0, -1.0)[:, :-1]
        self.even = (I + J) % 2 == 0

    # ---------------- energy pieces
    def S(self, c):
        r = self.eps * np.abs(c) ** 2; return r[0::2, 0::2] + r[1::2, 0::2] + r[0::2, 1::2] + r[1::2, 1::2]

    def pieces(self, c):
        h, a = self.h, self.a; cn = np.conj(c)
        hx = np.real(-(1j / (2 * h)) * (cn[:-1, :] * c[1:, :] - c[:-1, :] * np.conj(c[1:, :])))
        hy = np.real(-(1j / (2 * h)) * self.eta2 * (cn[:, :-1] * c[:, 1:] - c[:, :-1] * np.conj(c[:, 1:])))
        mass = M * self.eps * np.abs(c) ** 2; Vc = -(G / (2 * a * a)) * self.S(c) ** 2
        return hx, hy, mass, Vc

    def mono(self, c):
        """Monomials of V_c: on-site (per site) and cross (per cell pair, list of ((corner p, corner q), array))."""
        a = self.a; r = self.eps * np.abs(c) ** 2; os_ = -(G / (2 * a * a)) * np.abs(c) ** 4
        R = {pq: r[pq[0]::2, pq[1]::2] for pq in CORN}; cross = []
        for i in range(4):
            for j in range(i + 1, 4):
                cross.append(((CORN[i], CORN[j]), -(G / (a * a)) * R[CORN[i]] * R[CORN[j]]))
        return os_, cross

    def cellN(self, N, pq):
        return N[pq[0]::2, pq[1]::2]

    def wcontact(self, N, cp):
        if cp == 'C':
            return (sum(self.cellN(N, pq) for pq in CORN) / 4) ** 3
        w = np.ones_like(self.cellN(N, CORN[0]))
        for pq in SSITES[cp]: w = w * self.cellN(N, pq)
        return w

    def terms(self, c, N, cp):
        """List of (weight array, piece array) whose products sum to H."""
        hx, hy, mass, Vc = self.pieces(c)
        T = [(N[:-1, :] * N[1:, :], hx), (N[:, :-1] * N[:, 1:], hy), (N, mass)]
        if cp == 'R1mono':
            os_, cross = self.mono(c); T.append((N, os_)); T += [(self.cellN(N, p) * self.cellN(N, q), v) for (p, q), v in cross]
        else:
            T.append((self.wcontact(N, cp), Vc))
        return T

    def H(self, c, N, cp):
        return float(sum((w * p).sum() for w, p in self.terms(c, N, cp)))

    def dH(self, c, N1, N2, cp):
        """H(N1) - H(N2), differenced piece by piece (no round-off from the total)."""
        return float(sum(((w1 - w2) * p).sum() for (w1, p), (w2, _) in zip(self.terms(c, N1, cp), self.terms(c, N2, cp))))

    def site_charge(self, c, cp):
        hx, hy, mass, Vc = self.pieces(c); q = mass.copy()
        q[:-1, :] += hx; q[1:, :] += hx; q[:, :-1] += hy; q[:, 1:] += hy
        if cp == 'R1mono':
            os_, cross = self.mono(c); q += os_
            for (p, qq), v in cross:
                q[p[0]::2, p[1]::2] += v; q[qq[0]::2, qq[1]::2] += v
        elif cp == 'C':
            for pq in CORN: q[pq[0]::2, pq[1]::2] += 0.75 * Vc
        else:
            for pq in SSITES[cp]: q[pq[0]::2, pq[1]::2] += Vc
        return q

    def charge(self, c, cp):
        hx, hy, mass, Vc = self.pieces(c)
        base = 2 * (hx.sum() + hy.sum()) + mass.sum()
        if cp == 'R1mono':
            os_, cross = self.mono(c); return float(base + os_.sum() + 2 * sum(v.sum() for _, v in cross))
        return float(base + CEXP[cp] * Vc.sum())

    # ---------------- dynamics
    def rhs(self, c, N, cp):
        h, a = self.h, self.a; d = M * N * self.eps * c
        tx = -(1j / (2 * h)) * N[:-1, :] * N[1:, :]; ty = -(1j / (2 * h)) * self.eta2 * N[:, :-1] * N[:, 1:]
        d[:-1, :] += tx * c[1:, :]; d[1:, :] += np.conj(tx) * c[:-1, :]
        d[:, :-1] += ty * c[:, 1:]; d[:, 1:] += np.conj(ty) * c[:, :-1]
        r = self.eps * np.abs(c) ** 2
        if cp == 'R1mono':
            f = -(G / (a * a)) * N * np.abs(c) ** 2          # on-site: d/dchi* of -(G/2a^2) N |chi|^4
            fc = np.zeros_like(f)
            for i, p in enumerate(CORN):
                for j, q in enumerate(CORN):
                    if i != j:
                        fc[p[0]::2, p[1]::2] += -(G / (a * a)) * self.cellN(N, p) * self.cellN(N, q) * r[q[0]::2, q[1]::2]
            d += (f + self.eps * fc) * c
        else:
            Wc = -(G / (a * a)) * self.wcontact(N, cp) * self.S(c); F = np.zeros(c.shape)
            for pq in CORN: F[pq[0]::2, pq[1]::2] = Wc
            d += F * self.eps * c
        return -1j * d

    def step(self, c, dt, N, cp):
        f = lambda y: self.rhs(y, N, cp)
        k1 = f(c); k2 = f(c + dt / 2 * k1); k3 = f(c + dt / 2 * k2); k4 = f(c + dt * k3)
        return c + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    def P(self, c):
        """x-momentum: sum chi* (-i) (chi_{x+2} - chi_{x-2}) / (2a), same-sublattice central difference."""
        d = np.zeros(c.shape, complex); d[2:-2, :] = (c[4:, :] - c[:-4, :]) / (2 * self.a)
        return float(np.real(np.conj(c) * (-1j) * d).sum())

    # ---------------- stationary solitary wave: phi = u on even sites, i v on odd sites (u, v real)
    def ops(self):
        """Real operator B with (D phi) = (B z) restricted to the u/iv ansatz: D = hop + m eps (flat)."""
        n, h = self.n, self.h; idx = np.arange(n * n).reshape(n, n); rows, cols, vals = [], [], []
        ev = self.even
        def add(x, y, t):            # D_xy = t (complex); contribution to real equations for z (z = u or v)
            # phi_y = z_y (even) or i z_y (odd);  equation at x: even -> Re part, odd -> Im part
            fy = np.where(ev.ravel()[y], 1.0, 1j); val = t * fy
            out = np.where(ev.ravel()[x], np.real(val), np.imag(val))
            rows.append(x); cols.append(y); vals.append(out)
        tx = -(1j / (2 * h)) * np.ones((n - 1, n)); ty = -(1j / (2 * h)) * self.eta2.astype(complex)
        a, b = idx[:-1, :].ravel(), idx[1:, :].ravel(); add(a, b, tx.ravel()); add(b, a, np.conj(tx).ravel())
        a, b = idx[:, :-1].ravel(), idx[:, 1:].ravel(); add(a, b, ty.ravel()); add(b, a, np.conj(ty).ravel())
        d = idx.ravel(); add(d, d, (M * self.eps).ravel().astype(complex))
        return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n * n, n * n))

    def solve(self, w, z0=None, tol=1e-11, maxit=40, verbose=False):
        n, a = self.n, self.a; B = self.ops(); epsr = self.eps.ravel()
        cellid = (np.arange(n)[:, None] // 2 * (n // 2) + np.arange(n)[None, :] // 2).ravel()
        Cm = sps.csr_matrix((np.ones(n * n), (cellid, np.arange(n * n))), shape=(n * n // 4, n * n))   # cell sum
        if z0 is None:
            z0 = self.guess(w)
        z = z0.copy(); hist = []
        for it in range(maxit):
            # phi eps |phi|^2: even eps=+1 |u|^2; odd eps=-1 |v|^2 -> S = Cm (eps z^2)
            S = Cm @ (epsr * z * z); Sx = Cm.T @ S
            F = B @ z - (G / (a * a)) * Sx * epsr * z - w * z
            res = float(np.abs(F).max()); hist.append(res)
            if verbose: print(it, res, flush=True)
            if res < tol: break
            Jn = -(G / (a * a)) * (sps.diags(Sx * epsr) + sps.diags(epsr * z) @ Cm.T @ Cm @ sps.diags(2 * epsr * z))
            J = B + Jn - w * sps.identity(n * n)
            z = z - spsolve(J.tocsc(), F)
        c = np.where(self.even, z.reshape(n, n), 1j * z.reshape(n, n)); return c, z, res, hist

    def guess(self, w):
        """NR guess: u = sqrt(2) h sqrt(Eb/G) R(beta r) on even sites, v = (A u)/(m + w) on odd sites."""
        Eb = M - w; beta = np.sqrt(2 * M * Eb); R = townes(); r = np.hypot(self.X, self.Y)
        u = np.sqrt(2) * self.h * np.sqrt(Eb / G) * R(beta * r) * self.even
        c = u.astype(complex); Bz = self.ops() @ u.ravel()       # odd rows = (hop u) imag part
        v = np.where(self.even.ravel(), 0.0, Bz / (M + w)); return u.ravel() + v

    def boost(self, c, w, u):
        """psi'(x', y, 0) = S e^{i w gamma u x'} phi(gamma x', y), S = exp(theta alpha_x / 2); alpha_x maps sublattice
        (a, b) to (1-a, b) (eta_1 = 1), with bicubic interpolation per sublattice."""
        g = 1 / np.sqrt(1 - u * u); th = np.arctanh(u); ch, sh = np.cosh(th / 2), np.sinh(th / 2); out = np.zeros(c.shape, complex)
        sp = {}
        for (p, q) in CORN:
            xs, ys = self.ax[p::2], self.ax[q::2]; f = c[p::2, q::2]
            sp[(p, q)] = (RectBivariateSpline(xs, ys, f.real), RectBivariateSpline(xs, ys, f.imag))
        ev = lambda key, x, y: sp[key][0].ev(x, y) + 1j * sp[key][1].ev(x, y)
        for (p, q) in CORN:
            X, Y = self.X[p::2, q::2], self.Y[p::2, q::2]
            val = ch * ev((p, q), g * X, Y) + sh * ev((1 - p, q), g * X, Y)
            out[p::2, q::2] = val * np.exp(1j * w * g * u * X)
        return out


def rate(lat, c, N, cp, dt):
    return (lat.P(lat.step(c, dt, N, cp)) - lat.P(lat.step(c, -dt, N, cp))) / (2 * dt)


def bodies(h, verbose=False):
    """Solitary waves at WS by continuation in w (0.9 from the NR guess, then steps of 0.05)."""
    lat = Lat(h); out = {}; z = None; w = 0.9; path = []
    while w > min(WS) - 1e-9:
        c, z, res, hist = lat.solve(w, z0=z); path.append(dict(w=round(w, 4), res=res, its=len(hist)))
        if verbose: print('  w %.3f res %.1e its %d' % (w, res, len(hist)), flush=True)
        if any(abs(w - x) < 1e-9 for x in WS): out[min(WS, key=lambda x: abs(x - w))] = (c, res)
        w = round(w - 0.05, 4)
    return lat, out, path


def measure(lat, c, w):
    hx, hy, mass, Vc = lat.pieces(c); E = float(hx.sum() + hy.sum() + mass.sum() + Vc.sum()); os_, cross = lat.mono(c)
    r = dict(E=E, E_hop=float(hx.sum() + hy.sum()), E_mass=float(mass.sum()), E_int=float(Vc.sum()), E_os=float(os_.sum()),
             E_cross=float(sum(v.sum() for _, v in cross)), Qcharge=float((np.abs(c) ** 2).sum()))
    r['derrick'] = (r['E_hop'] + 2 * r['E_int']) / E
    edge = np.abs(c).copy(); edge[4:-4, 4:-4] = 0; r['edge'] = float(edge.max() / np.abs(c).max())
    one = np.ones(c.shape); c1 = lat.step(c, 0.005, one, 'C')
    r['stat_dev'] = float(np.abs(np.abs(c1) - np.abs(c)).max() / np.abs(c).max())
    Mb = {}
    for u in US:
        cb = lat.boost(c, w, u); g = 1 / np.sqrt(1 - u * u)
        Mb[f'{u:g}'] = dict(P=lat.P(cb), H=lat.H(cb, one, 'C'), M=lat.P(cb) / (g * u), Hg=lat.H(cb, one, 'C') / g, Qc=float((np.abs(cb) ** 2).sum()))
    r['boost'] = Mb; r['M_i'] = (4 * Mb['0.05']['M'] - Mb['0.1']['M']) / 3
    rng = np.random.default_rng(100); cpl = {}
    big = np.argsort(np.abs(c).ravel())[-4:]; mid = rng.choice(np.flatnonzero(np.abs(c).ravel() > 1e-3 * np.abs(c).max()), 4, replace=False)
    for cp in COUPLINGS:
        Qa = lat.charge(c, cp); qs = lat.site_charge(c, cp); assert abs(qs.sum() / Qa - 1) < 1e-12
        fd = []
        for s in list(big) + list(mid):
            i, j = divmod(int(s), lat.n); dn = 1e-4; Np, Nm = np.ones(c.shape), np.ones(c.shape); Np[i, j] += dn; Nm[i, j] -= dn
            dH = lat.dH(c, Np, Nm, cp)
            fd.append(abs(dH / (2 * dn) - qs[i, j]) / abs(qs[i, j]))
        F = {}
        for g in GS:
            for sg in (1, -1):
                for dt in (DTS if g == GS[0] else DTS[:1]):
                    F[f'{sg * g:g}_{dt:g}'] = rate(lat, c, 1 + sg * g * lat.X, cp, dt)
        Qp = lambda g, dt: -(F[f'{g:g}_{dt:g}'] - F[f'{-g:g}_{dt:g}']) / (2 * g)
        d = dict(Q_a=Qa, fd_max_rel=float(max(fd)), F=F, Q_p=Qp(GS[0], DTS[0]), Q_p_dt2=Qp(GS[0], DTS[1]), Q_p_g2=Qp(GS[1], DTS[0]))
        d['lin_rel'] = abs(d['Q_p_g2'] / d['Q_p'] - 1); d['dt_rel'] = abs(d['Q_p_dt2'] / d['Q_p'] - 1); cpl[cp] = d
    r['couplings'] = cpl; return r


def summary(r):
    return 'E %.5f Eint/E %.4f derrick %.2e M/E %.5f Hg/E %.6f edge %.1e stat %.1e | ' % (
        r['E'], r['E_int'] / r['E'], r['derrick'], r['M_i'] / r['E'], r['boost']['0.05']['Hg'] / r['E'], r['edge'], r['stat_dev']) + \
        ' '.join('%s Qa/E %.4f Qp/Qa %.5f fd %.0e' % (k, v['Q_a'] / r['E'], v['Q_p'] / v['Q_a'], v['fd_max_rel']) for k, v in r['couplings'].items())


def dev():
    h = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2
    t0 = time.process_time(); lat, out, path = bodies(h, verbose=True); print('solve cpu', round(time.process_time() - t0, 1), flush=True)
    for w, (c, res) in out.items():
        t1 = time.process_time(); r = measure(lat, c, w); print('w', w, summary(r), 'cpu', round(time.process_time() - t1, 1), flush=True)


def run():
    REC.mkdir(parents=True, exist_ok=True); used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json'))
    for h in HS:
        if all((REC / f'body_h{h:g}_w{w:g}.json').exists() for w in WS): continue
        t0 = time.process_time(); lat, out, path = bodies(h); ts = (time.process_time() - t0) / len(WS)
        for w, (c, res) in out.items():
            t1 = time.process_time(); r = dict(h=h, w=w, n=lat.n, L=L, G=G, solve_res=res, path=path, **measure(lat, c, w))
            r['cpu_s'] = time.process_time() - t1 + ts; r['meta'] = meta(); used += r['cpu_s']
            (REC / f'body_h{h:g}_w{w:g}.json').write_text(json.dumps(r, indent=1) + '\n')
            print('h', h, 'w', w, summary(r), 'cpu-h %.3f' % (used / 3600), flush=True)
        if used > 0.9 * 3600: print('IN-RUN STOP'); return
    print('cpu-h', used / 3600)


if __name__ == '__main__':
    {'dev': dev, 'run': run}[sys.argv[1]]()
