"""EX-GC76 (exploratory): the knot pair test (EX-GC75's K3). Two B = 1 knots in the 75 lapse-plus-shift lattice, at rest
and co-moving at u = 0.2 (separation across the motion), each with a no-gravity control from the same start. Fields start
self-consistent (nonlinear co-moving residual iteration) and the field-box faces carry the analytic co-moving far field of
the two knots, moved with them each step. Plan: spec/EX-GC76_plan.md. Reference matter model, not Model Gc. Our
construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc76.py run <job>        jobs: rest_c rest_0 mov_c4 mov_c3 mov_0 (and timing)
  python src/exgc76.py timing           a few steps of rest_c and mov_0, for the budget
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc26a_skyrmion as ref

ROOT = Path(__file__).resolve().parents[1]; OUT = Path(os.environ.get('EXGC76_OUT', ROOT / 'results/EX-GC76'))
H = 0.2; D = 9.2; U = 0.2; T_RUN = float(os.environ.get('EXGC76_T', 8.0)); DT = 0.05 * H; L_M = D / 2 + 7; L_F = 16.0; NIT = 8
JOBS = {'rest_c': (0.0, X.KAPPA, 4.0), 'rest_0': (0.0, 0.0, 4.0), 'mov_c4': (U, X.KAPPA, 4.0), 'mov_c3': (U, X.KAPPA, 3.0), 'mov_0': (U, 0.0, 4.0)}


def save(tag, r):
    OUT.mkdir(parents=True, exist_ok=True); X.OUT, keep = OUT, X.OUT; X.save(tag, r); X.OUT = keep


def pair_state(u, x0):
    """Product ansatz of two copies of the 75 rest knot (boosted with 26B data), at y = -D/2 and +D/2, x = x0."""
    X.load(); G1, p1, _ = X.rest(H); G = ref.Grid(H, L_M)
    q, v = X.boost(G1, p1, u, x0) if u else (p1, np.zeros_like(p1))
    off = (G.n - G1.n) // 2; sh = int(round(D / 2 / H)); P = G.vacuum(); V = np.zeros_like(P)
    for sgn in (-1, 1):
        s = (slice(None), slice(off, off + G1.n), slice(off + sgn * sh, off + sgn * sh + G1.n), slice(off, off + G1.n))
        Pk = G.vacuum(); Pk[s] = q; Vk = np.zeros_like(P); Vk[s] = v; P = X.quat_product(P, Pk); V = V + Vk
    P = G.fix(P); V = ref.tangent(P, V) * G.inner
    return G, P, V


def halves(G, a):
    c = (G.n - 1) // 2; return a[..., :, :c, :].sum((-3, -2, -1)), a[..., :, c + 1:, :].sum((-3, -2, -1))


class Faces:
    """Analytic co-moving far field of two point charges on the six faces of the field box."""
    def __init__(self, F):
        self.F = F; n = F.nf; m = np.zeros((n, n, n), bool); m[[0, -1]] = True; m[:, [0, -1]] = True; m[:, :, [0, -1]] = True
        self.m = m; self.pts = [x[m] for x in F.X]

    def values(self, u, xb, Qb, Jb, kappa, lam):
        g = 1 / np.sqrt(1 - u * u); x, y, z = self.pts; phi = 0.; B = np.zeros((3, x.size))
        for (yb, Q, J) in zip((-D / 2, D / 2), Qb, Jb):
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
    q, j, d = X.sources(G, p, v, N, B); fac = G.h ** 3
    Q = halves(G, q * fac); Jv = [halves(G, j[c] * fac) for c in range(3)]
    return (float(Q[0]), float(Q[1])), [[float(Jv[c][b]) for c in range(3)] for b in range(2)], q, j


def initial_fields(G, F, FC, p, v, u, kappa, lam, xb):
    """Nonlinear co-moving static fields: residual op(N,f)/h^2 - kappa q - (u^2/N) d_x(d_x f / N) driven to zero by
    linear co-moving corrections (DST, zero on the faces), faces held at the analytic far field of the current charges."""
    I = (slice(1, -1),) * 3; n = F.nf; one = np.ones(p.shape[1:]); z3 = np.zeros((3,) + p.shape[1:])
    Qb, Jb, _, _ = charges(G, p, v, one, z3); f = -0.5 * np.ones((n,) * 3); B = np.zeros((3,) + f.shape); hist = []
    for it in range(NIT):
        FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam)); N = np.sqrt(-0.5 / f)
        Qb, Jb, q, j = charges(G, p, v, F.crop(N), F.crop(B)); Q = F.embed(q); Jf = F.embed(j)
        FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam))
        res_f = np.zeros_like(f); res_f[I] = X.op(N, f) / G.h ** 2 - kappa * Q[I] - (u * u / N * dx(dx(f, G.h) / N, G.h))[I]
        f = f - X.poisson(res_f, G.h, u)
        rB = []
        for c in range(3):
            r = np.zeros_like(f); r[I] = X.op(N, B[c]) / G.h ** 2 - lam * kappa * Jf[c][I] - (u * u / N * dx(dx(B[c], G.h) / N, G.h))[I]
            B[c] = B[c] - X.poisson(r, G.h, u); rB.append(float(abs(r).max()))
        hist.append(dict(it=it, res_f=float(abs(res_f).max()), res_B=max(rB), Q=Qb, J=Jb, Nmin=float(N.min())))
        print('init it %d res_f %.2e res_B %.2e Q %.6f %.6f Jx %.6f' % (it, hist[-1]['res_f'], hist[-1]['res_B'], Qb[0], Qb[1], Jb[0][0]), flush=True)
    FC.apply(f, B, FC.values(u, xb, Qb, Jb, kappa, lam)); N = np.sqrt(-0.5 / f)
    g = -u * dx(f, G.h) / N; gB = -u * dx(B, G.h) / N[None] if False else np.stack([-u * dx(B[c], G.h) / N for c in range(3)])
    return f, g, B, gB, Qb, Jb, hist


def measure(G, F, st, t):
    p, v, f, g, B, gB = st; N = np.sqrt(-0.5 / f); d = X.dens(G, p, v, F.crop(N), F.crop(B)); fac = G.h ** 3 / X.NORM
    Hd = d['H']; c = (G.n - 1) // 2; out = dict(t=t, H=float(Hd.sum() * fac), Nmin=float(N.min()))
    Py = halves(G, d['P'][1] * fac); Px = halves(G, d['P'][0] * fac); Q = halves(G, d['q'] * fac)
    out.update(Py=[float(Py[0]), float(Py[1])], Px=[float(Px[0]), float(Px[1])], Q=[float(Q[0]), float(Q[1])])
    for lab, sl in (('lo', np.s_[:, :c, :]), ('hi', np.s_[:, c + 1:, :])):
        w = Hd[sl]; out['c_' + lab] = [float((w * x[sl]).sum() / w.sum()) for x in G.X]
    return out


def run(job, T=T_RUN, every=0.1, tag=None):
    u, kappa, lam = JOBS[job]; tag = tag or job; t0 = time.process_time(); tw = time.time()
    x0 = -u * T / 2; G, p, v = pair_state(u, x0); F = X.Fields(G, LF=L_F); FC = Faces(F)
    if kappa:
        f, g, B, gB, Qb, Jb, init = initial_fields(G, F, FC, p, v, u, kappa, lam, x0)
    else:
        f = -0.5 * np.ones((F.nf,) * 3); g = np.zeros_like(f); B = np.zeros((3,) + f.shape); gB = np.zeros_like(B); Qb = Jb = init = None
    st = [p, v, f, g, B, gB]; steps = int(round(T / DT)); ev = max(1, int(round(every / DT))); rows = [measure(G, F, st, 0.)]
    t_init = time.process_time() - t0; c1 = time.process_time()
    for k in range(1, steps + 1):
        st = X.step(G, F, st, DT, kappa, lam)
        if kappa:
            FC.apply(st[2], st[4], FC.values(u, x0 + u * k * DT, Qb, Jb, kappa, lam))
        if k % ev == 0 or k == steps:
            rows.append(measure(G, F, st, k * DT))
            if k % (10 * ev) == 0:
                r = rows[-1]; print(tag, 't %.1f H %.6f Py %.3e %.3e Nmin %.5f cpu %.0fs' % (r['t'], r['H'], r['Py'][0], r['Py'][1], r['Nmin'], time.process_time() - t0), flush=True)
    res = dict(job=job, u=u, kappa=kappa, lam=lam, h=H, d=D, T=T, dt=DT, x0=x0, L_M=L_M, L_F=L_F, n_matter=G.n, n_field=F.nf,
               charges_init=dict(Q=Qb, J=Jb), init=init, rows=rows, cpu_init=t_init,
               cpu_per_time_unit=(time.process_time() - c1) / T, cpu_s=time.process_time() - t0, wall_s=time.time() - tw)
    save(tag, res); return res


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        run(sys.argv[2])
    elif sys.argv[1] == 'timing':
        for j in ('mov_c4', 'mov_0'):
            r = run(j, T=0.1, tag='timing_' + j); print('timing', j, 'cpu/unit %.0f s, init %.0f s' % (r['cpu_per_time_unit'], r['cpu_init']), flush=True)
