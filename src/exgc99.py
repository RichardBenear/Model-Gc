"""EX-GC99 Stage B (exploratory): 2D massless Klein-Gordon scalar on a node lattice in a lapse field, with covariant
weights (C: pi^2 N^3, grad link-mean N) and single-rule-U weights (U: pi^2 N, grad N_x N_y). Speed exponent and bending
ratio, geometry and scoring as EX-GC98. Plan: spec/EX-GC99_plan.md. Our construction; not LaViolette's Model G and not
Chain Theory.
  H = 1/2 sum_nodes w_pi pi^2 h^2 + 1/2 sum_links w_g (dphi/h)^2 h^2;  phidot = w_pi pi,  pidot = div(w_g grad phi)
  python src/exgc99.py run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc98 import meta, well, theta_newton, LBOX, K0, ENV, A_WELL       # same lapse, eikonal reference and constants
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC99'; REC = OUT / 'records'
SPONGE = 4.0; RULES = ('C', 'U'); HS = (0.25, 0.125); BS = (6.0, 8.0, 10.0); DN = 0.01


def weights(rule, Nn):
    a, b = Nn[:-1, :], Nn[1:, :]; c, e = Nn[:, :-1], Nn[:, 1:]
    if rule == 'C':
        return Nn ** 3, (a + b) / 2, (c + e) / 2
    if rule == 'U':
        return Nn.copy(), a * b, c * e
    raise ValueError(rule)


class KG:
    def __init__(self, h, N, rule, sponge=SPONGE):
        self.h = h; n = int(round(2 * LBOX / h)) + 1; self.n = n; ax = (np.arange(n) - (n - 1) / 2) * h; self.ax = ax
        self.X, self.Y = np.meshgrid(ax, ax, indexing='ij'); self.N = N(self.X, self.Y)
        self.wp, self.wgx, self.wgy = weights(rule, self.N); self.dt = 0.4 * h
        d = np.clip((np.abs(ax) - (LBOX - sponge)) / sponge, 0, 1) ** 2 * 3.0 if sponge > 0 else 0 * ax
        self.s = np.exp(-self.dt * (d[:, None] + d[None, :]))

    def force(self):
        h = self.h; gx = self.wgx * (self.phi[1:, :] - self.phi[:-1, :]) / h; gy = self.wgy * (self.phi[:, 1:] - self.phi[:, :-1]) / h
        f = np.zeros_like(self.phi); f[:-1, :] += gx / h; f[1:, :] -= gx / h; f[:, :-1] += gy / h; f[:, 1:] -= gy / h
        return f

    def init(self, x0, y0, c):
        """Forward (+x) packet: phi at t = 0, pi at t = -dt/2 (phidot = -c d_x phi = w_pi pi)."""
        env = lambda t: np.exp(-((self.X - x0 - c * t) ** 2 + (self.Y - y0) ** 2) / (2 * ENV ** 2))
        ph = lambda t: env(t) * np.cos(K0 * (self.X - x0 - c * t))
        self.phi = ph(0.0); t = -0.5 * self.dt; eps = 1e-4
        self.pi = ((ph(t + eps) - ph(t - eps)) / (2 * eps)) / self.wp

    def step(self):
        self.phi += self.dt * self.wp * self.pi; self.phi *= self.s
        self.pi += self.dt * self.force(); self.pi *= self.s

    def energy_density(self):
        h = self.h; u = 0.5 * self.wp * self.pi ** 2
        ex = 0.5 * self.wgx * ((self.phi[1:, :] - self.phi[:-1, :]) / h) ** 2; ey = 0.5 * self.wgy * ((self.phi[:, 1:] - self.phi[:, :-1]) / h) ** 2
        u[:-1, :] += ex / 2; u[1:, :] += ex / 2; u[:, :-1] += ey / 2; u[:, 1:] += ey / 2; return u

    def centroid(self):
        u = self.energy_density(); m = u.sum(); return float((u * self.X).sum() / m), float((u * self.Y).sum() / m), float(m * self.h ** 2)


def track(h, rule, N, x0, y0, T, c, every=2.0):
    s = KG(h, N, rule); s.init(x0, y0, c); rows = []; nst = int(round(T / s.dt)); ke = int(round(every / s.dt))
    for k in range(nst + 1):
        if k % ke == 0:
            cx, cy, E = s.centroid(); rows.append(dict(t=k * s.dt, x=cx, y=cy, E=E))
        if k < nst: s.step()
    return rows


def speed_job(h, rule):
    out = {}
    for N0 in (1 + DN, 1 - DN):
        c = N0 ** {'C': 2.0, 'U': 1.5}[rule]
        rows = track(h, rule, lambda X, Y: np.full_like(X, N0), -12.0, 0.0, 24.0, c)
        t = np.array([r['t'] for r in rows]); x = np.array([r['x'] for r in rows]); sel = (t >= 4) & (t <= 22)
        out[f'{N0:g}'] = dict(v=float(np.polyfit(t[sel], x[sel], 1)[0]), rows=rows)
    out['k'] = float(np.log(out[f'{1 + DN:g}']['v'] / out[f'{1 - DN:g}']['v']) / np.log((1 + DN) / (1 - DN))); return out


def bend_job(h, rule, b):
    res = {}
    for tag, A in (('well', A_WELL), ('flat', 0.0)):
        rows = track(h, rule, well(A), -20.0, b, 38.0, 1.0)
        t = np.array([r['t'] for r in rows]); x = np.array([r['x'] for r in rows]); y = np.array([r['y'] for r in rows])
        sel = (x >= 8) & (x <= 18); vx = np.polyfit(t[sel], x[sel], 1)[0]; vy = np.polyfit(t[sel], y[sel], 1)[0]
        res[tag] = dict(angle=float(vy / vx), vx=float(vx), rows=rows)
    th = res['well']['angle'] - res['flat']['angle']; tn = theta_newton(h, b)
    return dict(b=b, angle=th, theta_N=tn, ratio=th / tn, **res)


def flat_energy(h):
    """Leapfrog-conserved energy (pi at half steps: pi^- . pi^+ form) with the sponge off, N = 1, over t = 12."""
    s = KG(h, lambda X, Y: np.ones_like(X), 'C', sponge=0.0); s.init(-4.0, 0.0, 1.0); vals = []
    for _ in range(int(round(12.0 / s.dt))):
        pm = s.pi.copy(); s.phi += s.dt * s.wp * s.pi; p_old = s.pi.copy(); s.pi = s.pi + s.dt * s.force()
        ex = (s.phi[1:, :] - s.phi[:-1, :]) ** 2; ey = (s.phi[:, 1:] - s.phi[:, :-1]) ** 2
        vals.append(0.5 * ((pm * s.pi).sum() * s.h ** 2 + (ex.sum() + ey.sum())))
    return float((max(vals) - min(vals)) / abs(vals[0]))


def run():
    REC.mkdir(parents=True, exist_ok=True)
    for h in HS:
        f = REC / f'flat_h{h:g}.json'
        if not f.exists():
            c0 = time.process_time(); r = dict(h=h, energy_rel=flat_energy(h)); r['cpu_s'] = time.process_time() - c0; r['meta'] = meta()
            f.write_text(json.dumps(r, indent=1) + '\n'); print('flat', h, r['energy_rel'], flush=True)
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
                    print('bend', h, rule, b, 'angle %.5f thN %.5f ratio %.4f' % (r['angle'], r['theta_N'], r['ratio']), round(r['cpu_s']), 's', flush=True)
    print('cpu-h', sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600)


def dev():
    """Development check at h = 0.25 (records not kept)."""
    print('flat', flat_energy(0.25))
    for rule in RULES:
        print(rule, 'k', speed_job(0.25, rule)['k'], 'b6 ratio', bend_job(0.25, rule, 6.0)['ratio'], flush=True)


if __name__ == '__main__':
    {'run': run, 'dev': dev}[sys.argv[1]]()
