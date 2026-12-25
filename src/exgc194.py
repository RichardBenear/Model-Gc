"""EX-GC194 (exploratory, desk): does "neighbouring cells may tick in any order" force GR's constraint and its sign?
CVM, our construction; the closure condition itself is known mathematics (Hojman-Kuchar-Teitelboim 1976).
Forecasts: explore/LOG.md row.  H = k(pi.pi - b pi^2)/sqrt q - z sqrt q (R - 2L + g R^2) + p^2/(2 sqrt q) + c2 sqrt q (dphi)^2/2.
All terms without derivatives are ultralocal and drop out of {H[N],H[M]}, so
{H[N],H[M]} = dV[N].v_M - dV[M].v_N, v = delta H/delta(pi, p), with dV a directional derivative (complex step, exact).
python src/exgc194.py -> results/EX-GC194/EX-GC194_results.json"""
import json, time
from pathlib import Path
import numpy as np
SYM = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]

def fields(n, seed):
    """smooth random periodic fields (box 2 pi, |mode| <= 1), identical for every n"""
    rng = np.random.default_rng([194, seed]); x = 2 * np.pi * np.arange(n) / n; X = np.meshgrid(x, x, x, indexing='ij')
    def f(a):
        s = np.zeros((n,) * 3)
        for k in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, -1), (1, 0, 1)): s = s + rng.normal() * np.cos(sum(k[i] * X[i] for i in range(3)) + rng.uniform(0, 2 * np.pi))
        return a * s
    q, pi = np.zeros((3, 3) + (n,) * 3), np.zeros((3, 3) + (n,) * 3)
    for i, j in SYM: q[i, j] = q[j, i] = (i == j) + f(.03); pi[i, j] = pi[j, i] = .3 * (i == j) + f(.3)
    return q, pi, f(.5), f(.5), 1 + f(.2), 1 + f(.2)
def deriv(kind, n):
    h = 2 * np.pi / n
    if kind == 'fd': return lambda f, a: (np.roll(f, -1, a - 3) - np.roll(f, 1, a - 3)) / (2 * h)
    k = np.fft.fftfreq(n, 1 / n); k[n // 2] = 0
    def d(f, a):
        sh = [1, 1, 1]; sh[a] = n; return np.fft.ifft(1j * k.reshape(sh) * np.fft.fft(f, axis=a - 3), axis=a - 3)
    # real and imaginary parts apart: FFT round-off must not leak into the 1e-30 complex step
    return lambda f, a: d(f.real, a).real + 1j * d(f.imag, a).real if np.iscomplexobj(f) else d(f, a).real
def inv(q):
    c = lambda a, b: q[(a + 1) % 3, (b + 1) % 3] * q[(a + 2) % 3, (b + 2) % 3] - q[(a + 1) % 3, (b + 2) % 3] * q[(a + 2) % 3, (b + 1) % 3]
    C = np.array([[c(a, b) for b in range(3)] for a in range(3)]); det = sum(q[0, b] * C[0, b] for b in range(3)); return C / det, det
def ricci(q, d):
    u, det = inv(q); dq = np.array([d(q, a) for a in range(3)])                         # dq[a,i,j]
    G = .5 * (np.einsum('kl...,ilj...->kij...', u, dq) + np.einsum('kl...,jli...->kij...', u, dq) - np.einsum('kl...,lij...->kij...', u, dq))
    tr = np.einsum('kik...->i...', G); Rij = sum(d(G[k], k) for k in range(3)) - np.array([d(tr, a) for a in range(3)]).swapaxes(0, 1)
    Rij = Rij + np.einsum('kij...,k...->ij...', G, tr) - np.einsum('kil...,ljk...->ij...', G, G); return np.einsum('ij...,ij...->...', u, Rij), u, det
def bracket(F, d, n, k=1., b=.5, z=1., L=0., g=0., c2=1.):
    q, pi, phi, p, N, M = F; u, det = inv(q); rt = np.sqrt(det); vol = (2 * np.pi / n) ** 3
    lo = np.einsum('ia...,jb...,ab...->ij...', q, q, pi); tr = np.einsum('ij...,ij...->...', q, pi); e = 1e-30
    vq, vf = 2 * k * (lo - b * q * tr) / rt, p / rt
    def V(Q, f, W):
        R, U, D = ricci(Q, d); df = np.array([d(f, a) for a in range(3)]); s = np.sqrt(D); return vol * (W * s * (-z * (R - 2 * L + g * R * R) + .5 * c2 * np.einsum('ij...,i...,j...->...', U, df, df))).sum()
    dV = lambda W, A: V(q + 1j * e * A * vq, phi + 1j * e * A * vf, W).imag / e
    B = dV(N, M) - dV(M, N)
    dN, dM = (np.array([d(x, a) for a in range(3)]) for x in (N, M)); xi = np.einsum('ij...,j...->i...', u, N * dM - M * dN)
    dxi = np.array([d(xi, a) for a in range(3)]); dq = np.array([d(q, a) for a in range(3)]); lie = np.einsum('a...,aij...->ij...', xi, dq) + 2 * np.einsum('aj...,ia...->ij...', q, dxi)
    D = vol * (np.einsum('ij...,ij...->...', pi, lie) + p * sum(xi[a] * d(phi, a) for a in range(3))).sum()
    lap = lambda f: sum(d(rt * sum(u[a, c] * d(f, c) for c in range(3)), a) for a in range(3)) / rt
    return float(B), float(D), float(2 * k * z * (2 * b - 1) * vol * (tr * (N * lap(M) - M * lap(N))).sum())
def run(kind, n, S=4, **kw):
    d = deriv(kind, n); r = np.array([bracket(fields(n, s), d, n, **kw) for s in range(S)]); sc = np.sqrt((r[:, 1] ** 2).mean())
    return dict(kind=kind, n=n, **kw, residual=float(np.sqrt(((r[:, 0] - r[:, 1]) ** 2).mean()) / sc), minus_predicted=float(np.sqrt(((r[:, 0] - r[:, 1] - r[:, 2]) ** 2).mean()) / sc), rows=r.tolist())
def main():
    t0 = time.time(); n = 32; res = {}
    res['J1'] = run('sp', n); res['J2'] = [run('sp', n, b=b) for b in (0., 1 / 3, .45, .55, 1.)]; res['J3'] = run('sp', n, k=-1., z=-1.); res['J3b_size'] = run('sp', n, k=5., z=.2)
    res['J4'] = [run('sp', n, c2=.8), run('sp', n, k=1.5)]; res['J5'] = [run('sp', n, L=l) for l in (-2., 3.)]; res['J6'] = run('sp', n, g=.1); res['J7'] = [run('fd', m, S=3, k=s, z=s) for s in (1., -1.) for m in (16, 32, 64)]
    r = [x['residual'] for x in res['J7'][:3]]; res['J7_slopes'] = [float(np.log2(r[i] / r[i + 1])) for i in (0, 1)]
    # J8 uniform sector: H = k(pi.pi - pi^2/2)/V + M; momentum p on the scale, s on the shear diag(1,-1,0)
    J = {}
    for k in (1., -1.):
        T = lambda P: k * ((P ** 2).sum() - .5 * P.sum() ** 2); J[str(int(k))] = dict(shear_energy=float(T(np.array([1., -1, 0]))), scale_energy=float(T(np.ones(3))), scale_momentum_squared_per_matter=float(-1 / T(np.ones(3))))
    G = np.linalg.inv(np.eye(3) - .5 * np.ones((3, 3))); J['velocity_ratio_scale_over_shear'] = float(np.ones(3) @ G @ np.ones(3) / (np.array([1, -1, 0]) @ G @ np.array([1, -1, 0]))); res['J8'] = J
    for a, v in res.items():
        for x in (v if isinstance(v, list) else [v]): print(a, {i: j for i, j in x.items() if i != 'rows'} if isinstance(x, dict) else x)
    res['wall_s'] = round(time.time() - t0, 1); Path('results/EX-GC194').mkdir(parents=True, exist_ok=True); Path('results/EX-GC194/EX-GC194_results.json').write_text(json.dumps(res, indent=1)); print(res['wall_s'])
if __name__ == '__main__': main()
