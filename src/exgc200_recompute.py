"""EX-GC200 separate recompute; imports nothing from src/exgc200.py or src/exgc199.py.
(a) continuum fermion and scalar: exact integrals at fixed cut-off, and the statement c1 - A = half the x-stretch / y-squeeze response, by direct finite differences of the vacuum state.
(b) lattice: 4x4 Wilson-free Dirac matrices with 2 sin(P/2) hops and a smooth stretch P -> P(1 - f(P) K), i.e. the wide-blend limit without any isometry code.
(c) spacetime meaning: the diagonal rates of Einstein's action checked symbolically.   python src/exgc200_recompute.py"""
import json
import numpy as np, sympy as S
out = {}; s0 = np.eye(2); sx, sy, sz = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]); al = [np.kron(sx, s) for s in (sx, sy, sz)]; be = np.kron(sz, s0)
def states(H): e, u = np.linalg.eigh(H); return u[..., :2], u[..., 2:], e[..., 2]
def coeffs(ham_of_K, d=1e-4):
    """sum over momenta of |<pair| d vacuum / dK>|^2 / E_pair for K along x, y, and x - y, from finite differences of the projector"""
    o, u, E = states(ham_of_K(0, 0)); amp = lambda a, b: (np.swapaxes(u.conj(), -1, -2) @ ((lambda q: q @ np.swapaxes(q.conj(), -1, -2))(states(ham_of_K(d * a, d * b))[0]) - (lambda q: q @ np.swapaxes(q.conj(), -1, -2))(states(ham_of_K(-d * a, -d * b))[0])) @ o) / (2 * d)
    X, Y, D = amp(1, 0), amp(0, 1), amp(1, -1); f = lambda a, b: ((a.conj() * b).real.sum((-1, -2)) / (2 * E)).mean(); return f(X, X), f(X, Y), f(D, D)
n = 36; g = 2 * np.pi * (np.arange(n) + .5) / n - np.pi; U = 1 / (6 * np.pi); P = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
def lat(m, shape):
    s, ds = 2 * np.sin(P / 2), np.cos(P / 2) * shape(P); H = lambda a, b: sum((s[:, i] - (a, b, 0)[i] * ds[:, i])[:, None, None] * al[i] for i in range(3)) + m * be; c1, A, D = coeffs(H); return dict(c1=2 * c1 / U, A=2 * A / U, ratio=A / c1, half_stretch_squeeze_minus_c1_plus_A=(D / 2 - (c1 - A)) / c1)
out['lattice_two_flavours'] = {f'm{m}': dict(sawtooth=lat(m, lambda P: P), periodic=lat(m, lambda P: 2 * np.sin(P / 2) * np.cos(P / 2))) for m in (.1, .3, 1.)}
r = np.random.default_rng(200); v = r.normal(size=(200000, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; H = lambda a, b: sum((v[:, i] * (1 - (a, b, 0)[i]))[:, None, None] * al[i] for i in range(3)); c1, A, D = coeffs(H); out['continuum_massless'] = dict(ratio=A / c1, exact=-.5)
x2, y2 = v[:, 0] ** 2, v[:, 1] ** 2; out['scalar_massless_shell_ratio'] = dict(value=float(((1 - x2) * (1 - y2)).mean() / ((1 - x2) ** 2).mean()), exact=.75)
Kx, Ky, Kz, G, c, a = S.symbols('Kx Ky Kz G c A'); K = [Kx, Ky, Kz]; EH = (sum(k ** 2 for k in K) - sum(K) ** 2) / (16 * S.pi * G); mat = c * sum(k ** 2 for k in K) + 2 * a * (Kx * Ky + Ky * Kz + Kz * Kx)
out['G_number_only'] = str(S.solve(S.expand(mat - c * sum(K) ** 2 - EH).coeff(Kx * Ky), G)); out['G_same_direction'] = str(S.solve(S.expand(mat - c * sum(k ** 2 for k in K) - EH).coeff(Kx * Ky), G)); out['uniform_over_shear_after_number_only'] = str(S.simplify((mat - c * sum(K) ** 2).subs({Kx: 1, Ky: 1, Kz: 1}) / (mat - c * sum(K) ** 2).subs({Kx: 1, Ky: -1, Kz: 0})))
json.dump(out, open('results/EX-GC200/EX-GC200_recompute.json', 'w'), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
