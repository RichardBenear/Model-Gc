"""EX-GC77 (exploratory): relaxed knot pairs and the h^2 step. Plan: spec/EX-GC77_plan.md.

Per job (spacing h, label): 77A damped relaxation of the product-ansatz pair in its own self-consistent co-moving well
(damping -G (v + u d_x phi), fields re-solved every 0.5), then 77B the exact t = 0 dPy/dt of the lower knot (+-dt RK4
steps), then 77C evolution to T = 4. Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and
not Chain Theory.

  python src/exgc77.py <h> <job>       h = 0.2 | 0.15; job = rest_c rest_0 mov_c4 mov_c3 mov_0
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc26a_skyrmion as ref

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC77_OUT', ROOT / 'results/EX-GC77')); RAW = ROOT / 'local_raw/EX-GC77'
D_NOM = 9.2; U = 0.2; L_M = D_NOM / 2 + 7; L_F = 16.0; NIT = 8
GAMMA = 2.0; RELAX_MAX = float(os.environ.get('EXGC77_RELAX', 6.0)); RELAX_TOL = 1e-4; RESOLVE = 0.5
T_RUN = float(os.environ.get('EXGC77_T', 4.0))
JOBS = {'rest_c': (0.0, X.KAPPA, 4.0), 'rest_0': (0.0, 0.0, 4.0), 'mov_c4': (U, X.KAPPA, 4.0), 'mov_c3': (U, X.KAPPA, 3.0), 'mov_0': (U, 0.0, 4.0)}
# rest states: h = 0.2 is 75's (= 26E1's); h = 0.15 on the PC is 26E2's (75's cloud rebuild is not on the PC; deviation D1)
REST = {0.2: (json.loads((ROOT / 'results/EX-GC75/rest_h0.2.json').read_text())['sha256'],
              ['local_raw/EX-GC75/rest_B1_h0.2_L7.npy', 'local_raw/EX-GC26D/rest_B1_h0.2_L7.npy', 'local_raw/EX-GC26E1/rest_B1_h0.2_L7.npy']),
        0.15: (json.loads((ROOT / 'results/EX-GC26E2/static_B1.json').read_text())['sha256'],
               ['local_raw/EX-GC26E2/rest_B1_h0.15_L7.npy', 'local_raw/EX-GC77/rest_B1_h0.15_L7.npy'])}


def save(tag, r):
    OUT.mkdir(parents=True, exist_ok=True); keep = X.OUT; X.OUT = OUT; X.save(tag, r); X.OUT = keep


def rest_state(h):
    want, cands = REST[h]
    for c in cands:
        p = ROOT / c
        if p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == want:
            return ref.Grid(h, 7.0), np.load(p), str(c)
    raise SystemExit(f'no rest state for h = {h} with sha {want}; looked in {cands}')


def halves(a):
    n = a.shape[-2]; return a[..., :, :n // 2, :].sum((-3, -2, -1)), a[..., :, (n + 1) // 2:, :].sum((-3, -2, -1))


def pair_state(h, u, x0):
    X.load(); G1, p1, src = rest_state(h); G = ref.Grid(h, L_M)
    q, v = X.boost(G1, p1, u, x0) if u else (p1, np.zeros_like(p1))
    off = (G.n - G1.n) // 2; sh = int(round(D_NOM / 2 / h)); P = G.vacuum(); V = np.zeros_like(P)
    for sgn in (-1, 1):
        s = (slice(None), slice(off, off + G1.n), slice(off + sgn * sh, off + sgn * sh + G1.n), slice(off, off + G1.n))
        Pk = G.vacuum(); Pk[s] = q; Vk = np.zeros_like(P); Vk[s] = v; P = X.quat_product(P, Pk); V = V + Vk
    return G, G.fix(P), ref.tangent(G.fix(P), V) * G.inner, sh * h, src


class Faces:
    def __init__(self, F, yb):
        n = F.nf; m = np.zeros((n, n, n), bool); m[[0, -1]] = True; m[:, [0, -1]] = True; m[:, :, [0, -1]] = True
        self.m = m; self.pts = [x[m] for x in F.X]; self.yb = yb

    def values(self, u, xb, Qb, Jb, kappa, lam):
        g = 1 / np.sqrt(1 - u * u); x, y, z = self.pts; phi = 0.; B = np.zeros((3, x.size))
        for (yb, Q, J) in zip((-self.yb, self.yb), Qb, Jb):
            R = np.sqrt((g * (x - xb)) ** 2 + (y - yb) ** 2 + z ** 2)
            phi = phi - kappa * g * Q / (4 * np.pi * R); B -= lam * kappa * g * np.array(J)[:, None] / (4 * np.pi * R[None])
        return -0.5 + phi, B

    def apply(self, f, B, vals):
        f[self.m] = vals[0]
        for c in range(3):
            B[c][self.m] = vals[1][c]


def dx(a, h):
    out = np.zeros_like(a); out[1:-1] = (a[2:] - a[:-2]) / (2 * h); return out


def charges(G, p, v, N, B):
    q, j, _ = X.sources(G, p, v, N, B); fac = G.h ** 3
    Q = halves(q * fac); Jv = [halves(j[c] * fac) for c in range(3)]
    return (float(Q[0]), float(Q[1])), [[float(Jv[c][b]) for c in range(3)] for b in range(2)], q, j


def solve_fields(G, F, FC, p, v, u, kappa, lam, xb):
    """76's nonlinear co-moving residual iteration with analytic moving faces."""
    I = (slice(1, -1),) * 3; n = F.nf; one = np.ones(p.shape[1:]); z3 = np.zeros((3,) + p.shape[1:])
    Qb, Jb, _, _ = charges(G, p, v, one, z3); f = -0.5 * np.ones((n,) * 3); B = np.zeros((3,) + f.shape); res = []
    for it in range(NIT):
        FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam)); N = np.sqrt(-0.5 / f)
        Qb, Jb, q, j = charges(G, p, v, F.crop(N), F.crop(B)); Qf = F.embed(q); Jf = F.embed(j)
        FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam))
        r = np.zeros_like(f); r[I] = X.op(N, f) / G.h ** 2 - kappa * Qf[I] - (u * u / N * dx(dx(f, G.h) / N, G.h))[I]; f = f - X.poisson(r, G.h, u)
        rb = 0.
        for c in range(3):
            s = np.zeros_like(f); s[I] = X.op(N, B[c]) / G.h ** 2 - lam * kappa * Jf[c][I] - (u * u / N * dx(dx(B[c], G.h) / N, G.h))[I]
            B[c] = B[c] - X.poisson(s, G.h, u); rb = max(rb, float(abs(s).max()))
        res.append((float(abs(r).max()), rb))
    FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam)); N = np.sqrt(-0.5 / f)
    g = -u * dx(f, G.h) / N; gB = np.stack([-u * dx(B[c], G.h) / N for c in range(3)])
    return [f, g, B, gB], Qb, Jb, res


def no_fields(F):
    f = -0.5 * np.ones((F.nf,) * 3); return [f, np.zeros_like(f), np.zeros((3,) + f.shape), np.zeros((3,) + f.shape)]


def lower_Q(G, F, p, v, fl):
    N = np.sqrt(-0.5 / fl[0]); d = X.dens(G, p, v, F.crop(N), F.crop(fl[2])); return float(halves(d['q'] * G.h ** 3 / X.NORM)[0])


def relax(G, F, FC, p, v, u, kappa, lam, x0, log):
    """77A: damped evolution with frozen fields between re-solves."""
    dt = 0.05 * G.h; per = int(round(RESOLVE / dt)); t = 0.; xb = x0; hist = []; Qprev = []
    while True:
        fl, Qb, Jb, res = solve_fields(G, F, FC, p, v, u, kappa, lam, xb) if kappa else (no_fields(F), None, None, [])
        N = np.sqrt(-0.5 / fl[0]); Nm = F.crop(N); be = F.crop(fl[2]); z1 = np.zeros_like(Nm); z3 = np.zeros_like(be)
        Q = lower_Q(G, F, p, v, fl); hist.append(dict(t=t, Q=Q, xb=xb, res=res[-1] if res else None)); Qprev.append(Q)
        log(f'relax t {t:.1f} Q {Q:.6f} xb {xb:.4f}')
        if (len(Qprev) > 2 and abs(Qprev[-1] / Qprev[-3] - 1) < RELAX_TOL) or t >= RELAX_MAX - 1e-9:
            return p, v, fl, Qb, Jb, xb, hist
        def a(q, w):
            damp = ref.tangent(q, w + u * np.stack([dx(q[k], G.h) for k in range(4)])) if u else w
            return X.accel(G, q, w, Nm, z1, be, z3) - GAMMA * damp * G.inner
        for _ in range(per):
            p, v = X.rk4_matter(G, p, v, dt, a)
        t += RESOLVE; xb += u * RESOLVE


def pyl(G, F, st):
    N = np.sqrt(-0.5 / st[2]); d = X.dens(G, st[0], st[1], F.crop(N), F.crop(st[4])); return float(halves(d['P'][1] * G.h ** 3 / X.NORM)[0])


def force0(G, F, st, kappa, lam, dt):
    """77B: dPy/dt of the lower knot at t = 0 by one RK4 step forward and one backward."""
    a = X.step(G, F, [x.copy() for x in st], dt, kappa, lam); b = X.step(G, F, [x.copy() for x in st], -dt, kappa, lam)
    return (pyl(G, F, a) - pyl(G, F, b)) / (2 * dt)


def measure(G, F, st, t):
    p, v, f, g, B, gB = st; N = np.sqrt(-0.5 / f); d = X.dens(G, p, v, F.crop(N), F.crop(B)); fac = G.h ** 3 / X.NORM; Hd = d['H']
    Py = halves(d['P'][1] * fac); Q = halves(d['q'] * fac); n = G.n
    lo = (slice(None), slice(0, n // 2), slice(None)); w = Hd[lo]
    return dict(t=t, H=float(Hd.sum() * fac), Nmin=float(N.min()), Py=[float(Py[0]), float(Py[1])], Q=[float(Q[0]), float(Q[1])],
                c_lo=[float((w * x[lo]).sum() / w.sum()) for x in G.X])


def run(h, job):
    u, kappa, lam = JOBS[job]; tag = f'h{h:g}_{job}'; t0 = time.process_time(); tw = time.time()
    RAW.mkdir(parents=True, exist_ok=True); logf = open(RAW / f'{tag}.progress', 'w')
    def log(s):
        print(tag, s, f'cpu {time.process_time() - t0:.0f}s', flush=True); logf.write(s + '\n'); logf.flush()
    x0 = -u * (RELAX_MAX + T_RUN) / 2
    G, p, v, yb, src = pair_state(h, u, x0); F = X.Fields(G, LF=L_F if kappa else L_M + 0.5 * h); FC = Faces(F, yb)
    p, v, fl, Qb, Jb, xb, rhist = relax(G, F, FC, p, v, u, kappa, lam, x0, log); c_relax = time.process_time() - t0
    st = [p, v] + fl
    F0 = {str(dt): force0(G, F, st, kappa, lam, dt) for dt in (0.01, 0.005)}; log(f'force0 {F0}')
    rows = [measure(G, F, st, 0.)]; dt = 0.05 * h; steps = int(round(T_RUN / dt)); ev = max(1, int(round(0.1 / dt)))
    for k in range(1, steps + 1):
        st = X.step(G, F, st, dt, kappa, lam)
        if kappa:
            FC.apply(st[2], st[4], FC.values(u, xb + u * k * dt, Qb, Jb, kappa, lam))
        if k % ev == 0 or k == steps:
            rows.append(measure(G, F, st, k * dt))
            if k % (10 * ev) == 0:
                log(f"t {k * dt:.1f} Py {rows[-1]['Py'][0]:.4e} Q {rows[-1]['Q'][0]:.5f}")
    res = dict(h=h, job=job, u=u, kappa=kappa, lam=lam, d=2 * yb, T=T_RUN, dt=dt, gamma=GAMMA, relax_max=RELAX_MAX, rest_source=src,
               n_matter=G.n, n_field=F.nf, relax=rhist, charges=dict(Q=Qb, J=Jb), force0=F0, rows=rows,
               cpu_relax=c_relax, cpu_s=time.process_time() - t0, wall_s=time.time() - tw)
    save(tag, res); return res


if __name__ == '__main__':
    run(float(sys.argv[1]), sys.argv[2])
