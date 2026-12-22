"""EX-GC165 Stage 0: induced stiffness of the ring twist theta(x) (closed-form kernel), and V(theta).

Plan: spec/EX-GC165_plan.md. Our construction. Run: python src/exgc165.py  -> results/EX-GC165/exgc165_stage0.json
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc164 as E4

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC165'
T = 1.0
NS = (4, 8, 16, 32)
THETAS = np.pi * np.array([1, 7 / 8, 3 / 4, 5 / 8, 1 / 2, 3 / 8, 1 / 4, 1 / 8, 1 / 16])
QS = (0.01, 0.02, 0.04)


def bfun(p):
    return (np.exp(1j * p) - 1) / np.sqrt((2 + np.cos(p)) / 3)


class Grid:
    def __init__(self, npx=128, nperp=32):
        x, w = np.polynomial.legendre.leggauss(npx)
        self.px, self.wx = np.pi * x, w / 2            # average over [-pi, pi]
        S, W = E4.nodes3(nperp)
        self.S, self.W = S, W
        self.dx = E4.d(self.px)

    def Pi(self, M, t, n, j, th, q):
        """Kernel Pi(q) for one field (weight 1), ring mode j, per field per mode (no 1/n)."""
        k = (2 * np.pi * j + th) / n
        m1, m2 = M + t * (1 - np.cos(k)), -t * np.sin(k)
        a, b = t * np.sin(k) / n, -t * np.cos(k) / n            # mu'
        a2, b2 = t * np.cos(k) / n ** 2, t * np.sin(k) / n ** 2  # mu''
        mm = m1 * m1 + m2 * m2
        u, w = m1 * a + m2 * b, m1 * b - m2 * a
        dq = E4.d(self.px + q)
        Bx = np.real(bfun(self.px) * np.conj(bfun(self.px + q)))
        D = self.dx[:, None] + self.S[None, :]
        Dq = dq[:, None] + self.S[None, :]
        B = Bx[:, None] + self.S[None, :]
        Dl, Dlq = D + mm, Dq + mm
        first = -16 * (m1 * a2 + m2 * b2) / Dl
        second = 16 * (u * u - w * w - B * (a * a + b * b)) / (Dl * Dlq)
        return float(self.wx @ (first + second) @ self.W)


def fields():
    Ms, c = E4.SETS['A'], E4.weights(E4.SETS['A'])[1:]
    return [(1.0, 0.0)] + [(ci / 2, s * M) for ci, M in zip(c, Ms) for s in (1, -1)]


def Pi_tot(G, n, th, q, t=T):
    """Per ring site, all fields with weights, all ring modes."""
    return sum(c * G.Pi(M, t, n, j, th, q) for c, M in fields() for j in range(n)) / n


def Z_of(G, n, th):
    p0 = Pi_tot(G, n, th, 0.0)
    z = [(Pi_tot(G, n, th, q) - p0) / q ** 2 for q in QS]
    # Richardson in q^2: z(q) = Z + c q^2 + e q^4
    r1 = (4 * z[0] - z[1]) / 3
    r2 = (4 * z[1] - z[2]) / 3
    return p0, z, (16 * r1 - r2) / 15


def grid4(o3=32, o4=96):
    """explicit 4D Gauss-Legendre grid (p = pi u^2 map), for the closed-form ring energy"""
    x, w = np.polynomial.legendre.leggauss(o3); u = (x + 1) / 2
    x4, w4 = np.polynomial.legendre.leggauss(o4); u4 = (x4 + 1) / 2
    a3, b3 = E4.d(np.pi * u * u), w * u
    a4, b4 = E4.d(np.pi * u4 * u4), w4 * u4
    S = (a3[:, None, None, None] + a3[None, :, None, None] + a3[None, None, :, None] + a4[None, None, None, :]).ravel()
    W = (b3[:, None, None, None] * b3[None, :, None, None] * b3[None, None, :, None] * b4[None, None, None, :]).ravel()
    return S, W / W.sum()


def V_curve(n, thetas, grid=None, t=T):
    """theta-dependent part of V per ring site (closed-form ring product, EX-GC164 recompute path), V(pi) subtracted."""
    S, W = grid if grid is not None else grid4()
    tot = np.zeros(len(thetas))
    for c, M in fields():
        a, b = M + t, t
        if a == 0:
            continue
        A, B = S + a * a + b * b, 2 * a * b
        r = (A - np.sqrt(A * A - B * B)) / abs(B)
        q = (np.sign(B) * r) ** n
        tot += c * -(8 / n) * np.array([float(W @ np.log(1 - 2 * q * np.cos(th) + q * q)) for th in thetas])
    return tot - tot[-1] if abs(thetas[-1] - np.pi) < 1e-12 else tot


def main():
    t0 = time.process_time()
    G = Grid()
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, t=T,
               thetas=THETAS.tolist(), qs=QS, rows=[])
    thV = np.linspace(0, np.pi, 65)
    g4 = grid4()
    for n in NS:
        for th in THETAS:
            p0, z, Z = Z_of(G, n, th)
            out['rows'].append(dict(n=n, theta=float(th), Pi0=p0, zq=z, Z=Z))
            print(n, round(th / np.pi, 4), p0, Z, flush=True)
        out.setdefault('V', {})[str(n)] = V_curve(n, thV, g4).tolist()
    out['thetaV'] = thV.tolist()
    # G2: higher order at theta pi and pi/4
    G2 = Grid(256, 48)
    out['G2'] = [dict(n=n, theta=float(th), Z_main=next(r['Z'] for r in out['rows'] if r['n'] == n and abs(r['theta'] - th) < 1e-12),
                      Z_hi=Z_of(G2, n, th)[2]) for n in (4, 8) for th in (np.pi, np.pi / 4)]
    out['cpu_s'] = time.process_time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'exgc165_stage0.json').write_text(json.dumps(out, indent=1))
    print('cpu', out['cpu_s'])
    for g in out['G2']: print(g)


if __name__ == '__main__':
    main()
