"""EX-GC98 Stage B (exploratory): 2D TE Maxwell light on a Yee lattice in a lapse field, with the energy weights of the
covariant rule (C), the site-count rule (R1) and the two-cell-coincidence rule (R2). Measures the speed exponent and the
bending ratio. Plan: spec/EX-GC98_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.

Fields: N, nodes (i, j); Ex on x-links, Ey on y-links, B on plaquettes. H = 1/2 sum (w_E E^2 + w_B B^2) h^2.
  dEx/dt = d_y(w_B B),  dEy/dt = -d_x(w_B B),  dB/dt = -(d_x(w_E Ey) - d_y(w_E Ex))   (speed^2 = w_E w_B)
  python src/exgc98.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC98'; REC = OUT / 'records'
LBOX = 32.0; K0 = 2.0; ENV = 6.0; SPONGE = 4.0; A_WELL, S_WELL = 0.02, 4.0
RULES = ('C', 'R1', 'R2'); HS = (0.25, 0.125); BS = (6.0, 8.0, 10.0); DN = 0.01


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


class Yee:
    def __init__(self, h, N, rule):
        self.h = h; n = int(round(2 * LBOX / h)) + 1; self.n = n; ax = (np.arange(n) - (n - 1) / 2) * h; self.ax = ax
        self.X, self.Y = np.meshgrid(ax, ax, indexing='ij'); Nn = N(self.X, self.Y); self.N = Nn
        a, b = Nn[:-1, :], Nn[1:, :]                     # x-link ends
        c, e = Nn[:, :-1], Nn[:, 1:]                     # y-link ends
        q = Nn[:-1, :-1], Nn[1:, :-1], Nn[:-1, 1:], Nn[1:, 1:]
        if rule == 'C':
            self.wEx, self.wEy = (a + b) / 2, (c + e) / 2; self.wB = (sum(q) / 4) ** 3
        elif rule == 'R1':
            self.wEx, self.wEy = a * b, c * e; self.wB = q[0] * q[1] * q[2] * q[3]
        elif rule == 'R2':
            self.wEx, self.wEy = a * b, c * e; self.wB = np.sqrt(q[0] * q[1] * q[2] * q[3])
        else:
            raise ValueError(rule)
        self.dt = 0.4 * h
        d = lambda x: np.clip((np.abs(x) - (LBOX - SPONGE)) / SPONGE, 0, 1) ** 2 * 3.0     # sponge damping rate
        xm = (ax[:-1] + ax[1:]) / 2
        self.sx = np.exp(-self.dt * (d(xm)[:, None] + d(ax)[None, :])); self.sy = np.exp(-self.dt * (d(ax)[:, None] + d(xm)[None, :]))
        self.sb = np.exp(-self.dt * (d(xm)[:, None] + d(xm)[None, :]))

    def init(self, x0, y0, imp):
        """Forward (+x) TE packet: E = curl(psi z) (divergence-free), B one half-step back."""
        h, dt = self.h, self.dt; xm = (self.ax[:-1] + self.ax[1:]) / 2
        PX, PY = np.meshgrid(xm, xm, indexing='ij'); env = lambda x, y: np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * ENV ** 2))
        psi = -imp * env(PX, PY) * np.sin(K0 * (PX - x0)) / K0                    # on plaquettes
        Ex = np.zeros((self.n - 1, self.n)); Ey = np.zeros((self.n, self.n - 1))
        Ex[:, 1:-1] = (psi[:, 1:] - psi[:, :-1]) / h; Ey[1:-1, :] = -(psi[1:, :] - psi[:-1, :]) / h
        B = env(PX + 0.5 * dt, PY) * np.cos(K0 * (PX + 0.5 * dt - x0))               # B at t = -dt/2 (speed ~1)
        self.Ex, self.Ey, self.B = Ex, Ey, B

    def step(self):
        h, dt = self.h, self.dt
        fx, fy = self.wEx * self.Ex, self.wEy * self.Ey
        self.B -= dt * ((fy[1:, :] - fy[:-1, :]) - (fx[:, 1:] - fx[:, :-1])) / h; self.B *= self.sb
        g = self.wB * self.B
        self.Ex[:, 1:-1] += dt * (g[:, 1:] - g[:, :-1]) / h; self.Ey[1:-1, :] -= dt * (g[1:, :] - g[:-1, :]) / h
        self.Ex *= self.sx; self.Ey *= self.sy

    def div(self):
        """div E at interior nodes outside the sponge (the sponge's scalar damping does not preserve div E)."""
        h = self.h; d = ((self.Ex[1:, 1:-1] - self.Ex[:-1, 1:-1]) + (self.Ey[1:-1, 1:] - self.Ey[1:-1, :-1])) / h
        m = (np.abs(self.X[1:-1, 1:-1]) < LBOX - SPONGE - 1) & (np.abs(self.Y[1:-1, 1:-1]) < LBOX - SPONGE - 1); return d[m]

    def energy_density(self):
        """Node-centred energy density (link/plaquette energies averaged onto nodes) and total."""
        ex = self.wEx * self.Ex ** 2; ey = self.wEy * self.Ey ** 2; b = self.wB * self.B ** 2; u = np.zeros((self.n, self.n))
        u[:-1, :] += ex / 2; u[1:, :] += ex / 2; u[:, :-1] += ey / 2; u[:, 1:] += ey / 2
        for s in ((slice(None, -1), slice(None, -1)), (slice(1, None), slice(None, -1)), (slice(None, -1), slice(1, None)), (slice(1, None), slice(1, None))):
            u[s] += b / 4
        return u / 2

    def centroid(self):
        u = self.energy_density(); m = u.sum(); return float((u * self.X).sum() / m), float((u * self.Y).sum() / m), float(m * self.h ** 2)


def track(h, rule, N, x0, y0, T, imp_at, every=2.0):
    s = Yee(h, N, rule); s.init(x0, y0, imp_at); rows = []; nst = int(round(T / s.dt)); k_every = int(round(every / s.dt))
    d0 = float(np.abs(s.div()).max())
    for k in range(nst + 1):
        if k % k_every == 0:
            cx, cy, E = s.centroid(); rows.append(dict(t=k * s.dt, x=cx, y=cy, E=E))
        if k < nst: s.step()
    return rows, dict(div0=d0, div_end=float(np.abs(s.div()).max()), n=s.n, dt=s.dt), s


def well(A):
    return lambda X, Y: 1 - A * np.exp(-(X ** 2 + Y ** 2) / (2 * S_WELL ** 2))


def speed_job(h, rule):
    out = {}
    for N0 in (1 + DN, 1 - DN):
        wE = {'C': N0, 'R1': N0 ** 2, 'R2': N0 ** 2}[rule]; wB = {'C': N0 ** 3, 'R1': N0 ** 4, 'R2': N0 ** 2}[rule]
        rows, chk, _ = track(h, rule, lambda X, Y: np.full_like(X, N0), -12.0, 0.0, 24.0, np.sqrt(wB / wE))
        t = np.array([r['t'] for r in rows]); x = np.array([r['x'] for r in rows]); sel = (t >= 4) & (t <= 22)
        out[f'{N0:g}'] = dict(v=float(np.polyfit(t[sel], x[sel], 1)[0]), rows=rows, **chk)
    v1, v2 = out[f'{1 + DN:g}']['v'], out[f'{1 - DN:g}']['v']; out['k'] = float(np.log(v1 / v2) / np.log((1 + DN) / (1 - DN))); return out


def theta_newton(h, b):
    """Profile-averaged k = 1 eikonal deflection: theta(y) = -int d_y ln N dx (toward the well), weighted by the packet's
    initial transverse energy profile exp(-(y-b)^2/ENV^2)."""
    ax = np.arange(-LBOX, LBOX + 1e-9, h / 4); X, Y = np.meshgrid(ax, ax, indexing='ij'); lnN = np.log(well(A_WELL)(X, Y))
    th = -np.gradient(lnN, h / 4, axis=1).sum(0) * (h / 4); w = np.exp(-(ax - b) ** 2 / ENV ** 2)
    return float((th * w).sum() / w.sum())


def bend_job(h, rule, b):
    res = {}
    for tag, A in (('well', A_WELL), ('flat', 0.0)):
        rows, chk, _ = track(h, rule, well(A), -20.0, b, 38.0, 1.0)
        t = np.array([r['t'] for r in rows]); x = np.array([r['x'] for r in rows]); y = np.array([r['y'] for r in rows])
        sel = (x >= 8) & (x <= 18); vx = np.polyfit(t[sel], x[sel], 1)[0]; vy = np.polyfit(t[sel], y[sel], 1)[0]
        res[tag] = dict(angle=float(vy / vx), vx=float(vx), rows=rows, **chk)
    th = res['well']['angle'] - res['flat']['angle']; tn = theta_newton(h, b)
    return dict(b=b, angle=th, theta_N=tn, ratio=th / tn, **res)


def flat_energy(h):
    """B1: flat (N = 1) staggered-time energy E^n.E^n + B^{n-1/2}.B^{n+1/2} conservation with the sponge off."""
    global SPONGE
    keep = SPONGE; SPONGE = 1e-9
    s = Yee(h, lambda X, Y: np.ones_like(X), 'C'); s.init(-4.0, 0.0, 1.0)
    def Econs():
        Bold = s.B.copy(); Ex, Ey = s.Ex.copy(), s.Ey.copy(); s.step(); val = 0.5 * ((Ex ** 2).sum() + (Ey ** 2).sum() + (Bold * s.B).sum()) * s.h ** 2
        return val
    vals = [Econs() for _ in range(int(round(12.0 / s.dt)))]; SPONGE = keep
    return float((max(vals) - min(vals)) / abs(vals[0]))


def run():
    REC.mkdir(parents=True, exist_ok=True); used = 0.0
    for h in HS:
        f = REC / f'flat_h{h:g}.json'
        if not f.exists():
            c0 = time.process_time(); r = dict(h=h, energy_rel=flat_energy(h)); r['cpu_s'] = time.process_time() - c0; r['meta'] = meta()
            f.write_text(json.dumps(r, indent=1) + '\n'); print('flat', h, r, flush=True)
        for rule in RULES:
            f = REC / f'speed_h{h:g}_{rule}.json'
            if not f.exists():
                c0 = time.process_time(); r = speed_job(h, rule); r['cpu_s'] = time.process_time() - c0; r['meta'] = meta()
                f.write_text(json.dumps(r, indent=1) + '\n'); print('speed', h, rule, 'k %.4f' % r['k'], round(r['cpu_s']), 's', flush=True)
            for b in BS:
                f = REC / f'bend_h{h:g}_{rule}_b{b:g}.json'
                if not f.exists():
                    c0 = time.process_time(); r = bend_job(h, rule, b); r['cpu_s'] = time.process_time() - c0; r['meta'] = meta()
                    f.write_text(json.dumps(r, indent=1) + '\n')
                    print('bend', h, rule, b, 'angle %.5f thetaN %.5f ratio %.4f div %.1e' % (r['angle'], r['theta_N'], r['ratio'], r['well']['div_end']),
                          round(r['cpu_s']), 's', flush=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')); print('cpu-h', used / 3600)


if __name__ == '__main__':
    {'run': run}[sys.argv[1]]()
