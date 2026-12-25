"""EX-GC191 separate recompute and post hoc diagnosis.  Imports nothing from src/exgc191.py.
(1) Arms A and D3 by summing layers one by one (power series) with exact integer binomials, instead of a matrix inverse.
(2) Arms A, D1, D2, D5 from the continuum equation k (l psi'' + psi') = (lam l + mu) psi, solved in closed form (hyperU).
    For D5 this is the smooth branch only (POST HOC: the matrix reading of D5 was polluted by other roots).
(3) Catalogue: same random patterns by FFT with finite-difference curvature.
(4) Post hoc: largest |eigenvalue| of e^-M T per arm (above 1 means the sum over layers does not converge).
python src/exgc191_recompute.py -> results/EX-GC191/EX-GC191_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json
from math import comb, exp, sqrt
from pathlib import Path
import numpy as np
ls = np.arange(50, 201, 10); out = {}

def T_exact(L, lam, kind='A'):
    T = np.zeros((L, L))
    for a in range(1, L + 1):
        for b in range(a, L + 1):
            n = a + b
            if kind == 'A': v = comb(n, a) / 2 ** (n + 1)
            else: v = 0.0 if (a % 2 and b % 2) else comb(n // 2, a // 2) / 2 ** (n // 2) / (sqrt(2) if n % 2 else 1) / (1 + sqrt(3))
            T[a - 1, b - 1] = T[b - 1, a - 1] = v * exp(-lam * n / 2)
    return T
def series(T, M, nmax=400):
    v = np.zeros(len(T)); v[19] = 1; s = v.copy()
    for _ in range(nmax): v = exp(-M) * (T @ v); s += v
    return s, float(v.max() / s.max())
def R_of(f, step):
    k2 = lambda p: (-np.log(p[ls - 1 + step] / p[ls - 1 - step]) / (2 * step)) ** 2
    return float(np.mean(ls * (k2(f(.15)) - k2(f(.05))) / .1))
for lam in (.01, .02):
    for kind, step in (('A', 1), ('D3', 2)):
        T = T_exact(400, lam, kind); out[f'series_{kind}_lam{lam}'] = R_of(lambda M: series(T, M)[0], step)

# continuum solution: k (l psi'' + psi') = (lam l + mu) psi, decaying branch exp(-g l) U(1/2 + mu/(2 k g), 1, 2 g l), g = sqrt(lam/k)
import mpmath as mp
def R_cont(mu_of_M, lam, k=1.0):
    g = mp.sqrt(mp.mpc(lam) / k)
    def k2(M):
        mu = mu_of_M(M); f = lambda l: mp.exp(-g * l) * mp.hyperu(mp.mpf(1) / 2 + mu / (2 * k * g), 1, 2 * g * l)
        return [complex((-mp.diff(f, int(l)) / f(int(l))) ** 2) for l in ls]
    r = ls * (np.array(k2(.15)) - np.array(k2(.05))) / .1; return [float(r.real.mean()), float(r.imag.mean())]
sym = {}
for lam in (.01, .02):
    sym[f'A_{lam}'] = R_cont(lambda M: M, lam); sym[f'D2_{lam}'] = R_cont(lambda M: -M, lam)
    for q in (.5, 1.): sym[f'D1_a{q}_{lam}'] = R_cont(lambda M: np.log(1 - (np.exp(M) - 1) / q), lam)   # 1+a - a S0 = e^M
    for be in (2., -2.):
        sym[f'D5_real_beta{be:+.0f}_{lam}'] = R_cont(lambda M: M, lam, 1 / (1 - 1j * be))
        sym[f'D5_phase_beta{be:+.0f}_{lam}'] = R_cont(lambda M: 1j * M, lam, 1 / (1 - 1j * be))
out['continuum_smooth_branch_R_mean_[re,im]'] = sym
out['D1_exact_local_-e^M/(a(1-(e^M-1)/a))'] = {str(a): -exp(.1) / (a * (1 - (exp(.1) - 1) / a)) for a in (.5, 1.)}

# catalogue by FFT
rng = np.random.default_rng(20261225); l = 100; d = np.arange(-l + 1, 3 * l); N = 1 << 14
w = np.array([comb(2 * l + x, l) / 2 ** (2 * l + x + 1) for x in map(int, d)]); neg0 = negdom = 0; mink = 9e9
for _ in range(2000):
    x = np.zeros(N); x[d % N] = rng.choice((1, -1), len(d)) * w; P = np.abs(np.fft.fft(x)); h = 2 * np.pi / N
    k = lambda i: -(np.log(P[(i + 1) % N]) - 2 * np.log(P[i]) + np.log(P[i - 1])) / h ** 2 / (2 * l)
    j = int(P.argmax()); neg0 += k(0) < 0; negdom += k(j) < 0; mink = min(mink, k(j))
out['catalogue_fft'] = dict(frac_neg_at_zero=neg0 / 2000, n_neg_at_dominant=int(negdom), min_k_dominant=float(mink))

# spectral radius of e^-M T, lam 0.01, M 0.1
T = T_exact(300, .01); ev = np.linalg.eigvalsh(T); z = exp(-.1); sr = dict(A=z * ev.max(), D1_a05=z * np.abs(1.5 - .5 * ev).max(), D1_a1=z * np.abs(2 - ev).max(), D2_inverse=z / np.abs(ev).min())
a, b = np.meshgrid(np.arange(1., 301), np.arange(1., 301), indexing='ij')
for be in (2., -2.): sr[f'D5_beta{be:+.0f}'] = z * np.abs(np.linalg.eigvals(T * np.exp(1j * be * (a - b) ** 2 / (2 * (a + b))) * np.sqrt(1 - 1j * be))).max()
out['spectral_radius'] = {k: float(v) for k, v in sr.items()}
Path('results/EX-GC191/EX-GC191_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
