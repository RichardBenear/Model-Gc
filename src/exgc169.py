"""EX-GC169 Part A/B: weight of the vacuum-made bag under the counting rules. Our construction.
Plan: spec/EX-GC169_plan.md. Lapse N weights: mass and ring hop N, spatial hops N^2, Euclidean time unweighted.
  python src/exgc169.py T n N [tord]   Z_N, V_N tables for ring n at lapse N -> exgc169_tab_n{n}_N{N}[_t{tord}].json
  python src/exgc169.py W              weights, von Laue, gates -> exgc169_weight.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc164 as E4
import exgc165 as E5
import exgc165_bag as B5
import exgc166 as X
import exgc167 as P
from exgc166_stage import THZ

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC169'
T = X.T
NS_LAPSE = (0.98, 0.99, 1.0, 1.01, 1.02)
TORD = 20


def gl01(order):
    """Gauss-Legendre on u in [0,1] with p = pi u^2 map; returns d(p) values and weights (sum 1)."""
    x, w = np.polynomial.legendre.leggauss(order)
    u = (x + 1) / 2
    a, b = E4.d(np.pi * u * u), w * u
    return a, b / b.sum()


def nodes2(order):
    a, w = gl01(order)
    S, W = [], []
    for i in range(order):
        j = np.arange(i, order)
        S.append(a[i] + a[j]); W.append(np.where(j == i, 1, 2) * w[i] * w[j])
    return np.concatenate(S), np.concatenate(W)


class GridN:
    """Kernel Pi(q) at lapse N: x direction (q) Gauss 128, transverse y,z symmetric 2D, time 1D."""
    def __init__(self, N, npx=128, o2=24, ot=20):
        x, w = np.polynomial.legendre.leggauss(npx)
        self.px, self.wx = np.pi * x, w / 2
        S2, W2 = nodes2(o2)
        at, wt = gl01(ot)
        self.N = N
        self.S = (N ** 4 * S2[:, None] + at[None, :]).ravel()
        self.W = (W2[:, None] * wt[None, :]).ravel()
        self.dx = N ** 4 * E4.d(self.px)

    def Pi(self, M, t, n, j, th, q):
        N = self.N
        k = (2 * np.pi * j + th) / n
        m1, m2 = N * (M + t * (1 - np.cos(k))), -N * t * np.sin(k)
        a, b = N * t * np.sin(k) / n, -N * t * np.cos(k) / n
        a2, b2 = N * t * np.cos(k) / n ** 2, N * t * np.sin(k) / n ** 2
        mm = m1 * m1 + m2 * m2
        u, w = m1 * a + m2 * b, m1 * b - m2 * a
        dq = N ** 4 * E4.d(self.px + q)
        Bx = N ** 4 * np.real(E5.bfun(self.px) * np.conj(E5.bfun(self.px + q)))
        Dl = self.dx[:, None] + self.S[None, :] + mm
        Dlq = dq[:, None] + self.S[None, :] + mm
        B = Bx[:, None] + self.S[None, :]
        first = -16 * (m1 * a2 + m2 * b2) / Dl
        second = 16 * (u * u - w * w - B * (a * a + b * b)) / (Dl * Dlq)
        return float(self.wx @ (first + second) @ self.W)


def Z_N(G, n, th, Ms=X.SET_B):
    tot = lambda q: sum(c * G.Pi(M, T, n, j, th, q) for c, M in X.fields(Ms) for j in range(n)) / n
    p0 = tot(0.0)
    z = [(tot(q) - p0) / q ** 2 for q in E5.QS]
    r1, r2 = (4 * z[0] - z[1]) / 3, (4 * z[1] - z[2]) / 3
    return p0, (16 * r1 - r2) / 15


def grid4_split(o3=32, o4=96):
    x, w = np.polynomial.legendre.leggauss(o3); u = (x + 1) / 2
    x4, w4 = np.polynomial.legendre.leggauss(o4); u4 = (x4 + 1) / 2
    a3, b3 = E4.d(np.pi * u * u), w * u
    a4, b4 = E4.d(np.pi * u4 * u4), w4 * u4
    S3 = (a3[:, None, None, None] + a3[None, :, None, None] + a3[None, None, :, None] + 0 * a4[None, None, None, :]).ravel()
    S4 = (0 * a3[:, None, None, None] + 0 * a3[None, :, None, None] + 0 * a3[None, None, :, None] + a4[None, None, None, :]).ravel()
    W = (b3[:, None, None, None] * b3[None, :, None, None] * b3[None, None, :, None] * b4[None, None, None, :]).ravel()
    return S3, S4, W / W.sum()


def V_N(n, thetas, N, Ms=X.SET_B, g=None):
    """V_N(theta) - V_N(pi) per ring site (closed-form ring product with S_eff = N^2 S3 + S4 / N^2)."""
    S3, S4, W = g if g is not None else grid4_split()
    S = N * N * S3 + S4 / (N * N)
    return X.V_curve(n, list(thetas) + [np.pi], (S, W), T, Ms, subtract_pi=False)[:-1] - \
        X.V_curve(n, [np.pi], (S, W), T, Ms, subtract_pi=False)[0]


def tab_file(n, N, tord=TORD):
    return D / (f'exgc169_tab_n{n}_N{N}' + ('' if tord == TORD else f'_t{tord}') + '.json')


def stage_T(n, N, tord=TORD):
    t0 = time.process_time()
    G = GridN(N, ot=tord)
    ths = THZ if (tord == TORD and N != 1.0) else np.array([np.pi, np.pi / 2])
    Z = [Z_N(G, n, th) for th in ths]
    out = dict(n=n, N=N, tord=tord, theta=list(map(float, ths)), Pi0=[z[0] for z in Z], Z=[z[1] for z in Z])
    if tord == TORD:
        thV = np.linspace(0, np.pi, 257)
        out['thetaV'] = thV.tolist(); out['V'] = V_N(n, thV, N).tolist()
    out['cpu_s'] = time.process_time() - t0
    tab_file(n, N, tord).write_text(json.dumps(out, indent=1))
    print(n, N, tord, out['cpu_s'], flush=True)


class BagN:
    def __init__(self, n, N, rho, nr=1200):
        A = json.loads(tab_file(n, N).read_text())
        o = np.argsort(A['theta'])
        if N == 1.0:                       # N = 1: the GC168 tables (G1 checks the new code against them)
            import exgc168 as E8
            self.Zs, self.Vs = E8.tables(n)
        else:
            self.Zs = CubicSpline(np.array(A['theta'])[o], np.array(A['Z'])[o])
            self.Vs = CubicSpline(A['thetaV'], A['V'])
        self.n, self.N, self.rho = n, N, rho
        self.minf = P.minf_of(n)
        rmax = P.RK[-1] * 1.3 + 25 / self.minf
        self.r = np.linspace(rmax / nr, rmax, nr)

    def parts(self, vals, scale=1.0, solver='fd'):
        th, dth = P.make(np.asarray(vals), self.r, scale)
        m = 2 * T * np.sin(th / (2 * self.n))
        N = self.N
        f = B5.fd_e0 if solver == 'fd' else B5.dirac_e0
        e0 = N * N * f(self.r, m / N, self.minf / N)
        w4 = 4 * np.pi * self.r ** 2
        Vint = self.n * np.trapezoid(w4 * self.Vs(th), self.r)
        Gint = self.n * self.rho * np.trapezoid(w4 * 0.5 * self.Zs(th) * dth ** 2, self.r)
        return 8 * e0, Vint, Gint

    def E(self, vals, scale=1.0):
        return sum(self.parts(vals, scale))

    def optimize(self, vals):
        F = 8 * self.minf
        f = lambda p: self.E(P.node_values(p)) / F
        res = minimize(f, P.params_of(vals), method='L-BFGS-B', options=dict(maxiter=400, ftol=1e-12, gtol=1e-9, eps=1e-5))
        return float(res.fun) * F, P.node_values(res.x)


def stage_W():
    t0 = time.process_time()
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, rings={})
    # G1: N = 1 tables vs GC166/168 tables
    G1 = {}
    for n in (12, 14):
        import exgc168 as E8
        Zs0, Vs0 = E8.tables(n)
        A = json.loads(tab_file(n, 1.0).read_text())
        th = np.array(A['thetaV'])
        G1[n] = dict(V_rel=float(np.max(np.abs(np.array(A['V']) - Vs0(th))) / float(np.max(np.abs(Vs0(th))))),
                     Zpi_rel=float(abs(A['Z'][0] - Zs0(np.pi)) / Zs0(np.pi)),
                     Zhalf_rel=float(abs(A['Z'][1] - Zs0(np.pi / 2)) / Zs0(np.pi / 2)))
    out['G1'] = G1
    # G4: time-node order at N 1.02, n 12, theta pi/2
    a = json.loads(tab_file(12, 1.02).read_text()); b = json.loads(tab_file(12, 1.02, 32).read_text())
    zi = a['Z'][list(map(float, a['theta'])).index(float(np.pi / 2))]
    out['G4'] = abs(zi - b['Z'][1]) / abs(zi)
    for n in (12, 14):
        S = json.loads((ROOT / f'results/EX-GC168/exgc168_slab_n{n}.json').read_text())
        vals, rho = np.array(S['vals']), S['rho']
        Ns = [N for N in NS_LAPSE if tab_file(n, N).exists()]
        bags = {N: BagN(n, N, rho) for N in Ns}
        F = 8 * bags[1.0].minf
        E1 = bags[1.0].E(vals)
        parts = {N: bags[N].parts(vals) for N in Ns}
        Wd = {}
        for dlt in [d for d in (0.01, 0.02) if round(1 + d, 2) in parts]:
            hi, lo = parts[round(1 + dlt, 2)], parts[round(1 - dlt, 2)]
            Wd[str(dlt)] = dict(W=(sum(hi) - sum(lo)) / (2 * dlt * E1),
                                fermion=(hi[0] - lo[0]) / (2 * dlt), potential=(hi[1] - lo[1]) / (2 * dlt),
                                gradient=(hi[2] - lo[2]) / (2 * dlt))
        p1 = parts[1.0]
        # free reference and G2
        free = {N: 8 * N * bags[N].minf for N in Ns}
        b1 = bags[1.0]
        unif = {N: N * N * B5.fd_e0(b1.r, np.full_like(b1.r, b1.minf / N), b1.minf / N * 1.0001) for N in (0.98, 1.02)}
        G2 = max(abs(unif[N] - N * b1.minf) / (N * b1.minf) for N in unif)
        # re-optimized at 0.98 and 1.02
        Eo = {N: bags[N].optimize(vals)[0] for N in (0.99, 1.01)}
        W_re = (Eo[1.01] - Eo[0.99]) / (0.02 * E1)
        # von Laue: theta(lambda r) -> scale = 1/lambda
        Sl = (b1.E(vals, 1 / 1.01) - b1.E(vals, 1 / 0.99)) / (0.02 * E1)
        W = Wd['0.01']['W']
        Bfrac = 1 - E1 / F
        out['rings'][str(n)] = dict(rho=rho, E1=E1, B=Bfrac, B_GC168=S['B'], parts1=dict(fermion=p1[0], potential=p1[1], gradient=p1[2]),
                                    W=Wd, W_reopt=W_re, eta=W - 1, eta_over_B=(W - 1) / Bfrac, S_vonLaue=Sl,
                                    residual=W - 1 - Sl, G2=G2, G3=abs(Wd['0.01']['W'] - Wd['0.02']['W']) if '0.02' in Wd else None,
                                    free=free)
        print(n, out['rings'][str(n)], flush=True)
    out['cpu_s'] = time.process_time() - t0
    (D / 'exgc169_weight.json').write_text(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    if sys.argv[1] == 'T':
        stage_T(int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else TORD)
    else:
        stage_W()
