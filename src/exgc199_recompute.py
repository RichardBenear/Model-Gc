"""EX-GC199 separate recompute.  Imports only the published records, not src/exgc199.py.
(a) continuum closed forms: a(P), C = 1/(24 pi), and row 1 at k != 0 from the Dirac stress tensor.
(b) position-space check of C on an OPEN chain with uniform hops (no momentum labels, no band formulas): pair sum over the whole chain for cells added at many places.
(c) sign of row 1 from a bend-and-unbend history evolved exactly with a smooth lattice stretch (no isometry): cells' spacing a(x, t) and tick rate N(x, t).
python src/exgc199_recompute.py"""
import json, os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[k] = '1'
import numpy as np
from scipy.integrate import quad
out = {}
# (a)
m = .7; out['C_continuum_over_target'] = 24 * np.pi * 2 * quad(lambda P: (P * m / 2 / (P * P + m * m)) ** 2 / (2 * np.hypot(P, m)), 0, np.inf)[0] / 2 / np.pi
def spin(P, m): E = np.hypot(P, m); th = np.arctan2(P, m) / 2; return np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)]), E          # H = P sx + m sz: positive, negative
r = []
for P, k in ((.3, .2), (-.1, .5), (1.1, -.4)):
    Q = P + k; p1, _, E1 = spin(Q, m); _, n0, E0 = spin(P, m); sx, sz = np.array([[0, 1], [1, 0]]), np.diag([1, -1]); B = p1 @ (sx * (P + Q) / 2 + m * sz) @ n0; T11 = p1 @ (sx * (P + Q) / 2) @ n0; E = E1 + E0; A = -T11 / E; r.append(float((k * k * A + E * B) / (E * B)))
out['row1_continuum_residuals'] = r
# (b)
def chain(n, m): s = 2 * n; H = np.diag(m * (-1.) ** np.arange(s)); i = np.arange(s - 1); H[i, i + 1] = H[i + 1, i] = np.where(i % 2 == 0, -1., 1.); return H
def add(n, w, J):
    """linear interpolation of a stretch (tanh profile), then nearest isometry; different kernel and profile from the main code"""
    N = n + 1; x = (np.arange(2 * N) - .5) / 2; c = J; old = x - .5 * (1 + np.tanh((x - c) / w)); V = np.zeros((2 * N, 2 * n)); 
    for a in range(2 * N):
        s = a % 2; pos = old[a] - (s - .5) / 2; j = int(np.floor(pos)); f = pos - j
        for q, c2 in ((j - 1, -f * (f - 1) * (f - 2) / 6), (j, (f * f - 1) * (f - 2) / 2), (j + 1, -f * (f + 1) * (f - 2) / 2), (j + 2, f * (f * f - 1) / 6)):
            if 0 <= q < n: V[a, 2 * q + s] = c2
    u, _, vt = np.linalg.svd(V, full_matrices=False); return u @ vt
def Copen(n, m, w):
    e0, U0 = np.linalg.eigh(chain(n, m)); H = chain(n + 1, m); e, U = np.linalg.eigh(H); o, p = U[:, :n + 1], U[:, n + 1:]; S = 0; Js = range(4 * w, n + 1 - 4 * w)
    for J in Js:
        V = add(n, w, J); Q = np.linalg.svd(V)[0][:, 2 * n:]; g = Q @ np.linalg.eigh(Q.T @ H @ Q)[1][:, 0]; O = np.c_[V @ U0[:, :n], g]; S = S + (p.T @ O) @ np.linalg.inv(o.T @ O)
    return float((S ** 2 / (e[n + 1:][:, None] - e[:n + 1][None])).sum() / len(Js) * 24 * np.pi)
out['C_open_chain_over_target'] = {f'w{w}_m{m}': Copen(100, m, w) for w in (2, 4) for m in (.2, .3)}
# (c) bend and unbend: N = 1 + zeta', ln a changes at rate K = sign k^2 zeta; H = sum of N h_mass a-weighted; excitation left at the end, both signs
def bend(sign, n=80, m=.3, q=2, amp=.4, T=60., dt=.05):
    k = 2 * np.pi * q / n; s = 2 * n; xs = (np.arange(s) - .5) / 2; xb = xs + .25; i = np.arange(s); hop = np.where(i % 2 == 0, -1., 1.); z = lambda t: amp * np.sin(np.pi * t / T) ** 4; dz = lambda t: amp * 4 * np.sin(np.pi * t / T) ** 3 * np.cos(np.pi * t / T) * np.pi / T
    def H(t, lam): N = 1 + dz(t) * np.cos(k * xs); Nb = 1 + dz(t) * np.cos(k * xb); h = np.diag(m * (-1.) ** i * N); b = hop * Nb * np.exp(-lam * np.cos(k * xb)); h[i, (i + 1) % s] += b; h[(i + 1) % s, i] += b; return h
    e, U = np.linalg.eigh(H(0., 0.)); Psi = U[:, :n].astype(complex); lam = 0.; steps = int(T / dt)
    for j in range(steps):
        t = (j + .5) * dt; lam += sign * k * k * z(t) * dt / 2; ee, W = np.linalg.eigh(H(t, lam)); Psi = W @ (np.exp(-1j * ee * dt)[:, None] * (W.T @ Psi)); lam += sign * k * k * z(t) * dt / 2
    h1 = H(T, lam); e1, U1 = np.linalg.eigh(h1); return float((np.abs(U1[:, n:].T @ Psi) ** 2).sum()), lam
out['pairs_left_after_bending'] = {name: bend(sg, T=8., amp=.2)[0] for name, sg in (('K_minus_k2_zeta', -1.), ('no_cells_added', 0.), ('K_plus_k2_zeta', 1.))}
json.dump(out, open('results/EX-GC199/EX-GC199_recompute.json', 'w'), indent=1); print(json.dumps(out, indent=1))
