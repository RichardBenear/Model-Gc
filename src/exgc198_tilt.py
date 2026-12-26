"""EX-GC198 Amendment 1: the free constants of the contact term, without and with invariance under tilted (boosted) slices.  python src/exgc198_tilt.py"""
import json
import numpy as np
from exgc198 import OUT, basis, bil, sym, eta, particle, rng
def rows(d, s, spin, boost, npt=220):
    b2, b0 = basis(d); fs = b2 + b0; A, r, F = [], [], []
    val = lambda h, w, k: np.einsum('ab,abcd,cd', h, particle(w, k, s, spin), h)
    for i in range(npt):
        w, k, h = rng.normal(), rng.normal(size=d), sym(d); x = rng.normal(size=d + 1); p = np.r_[w, k]; g = np.outer(p, x) + np.outer(x, p); F.append([f(h, w, k) for f in fs])
        A.append([bil(f, h, g, w, k) for f in fs]); r.append(-np.einsum('ab,abcd,cd', h, particle(w, k, s, spin), g))
        if boost:
            y = rng.uniform(-.8, .8); u = rng.normal(size=d); u /= np.linalg.norm(u); L = np.eye(d + 1); L[0, 0] = np.cosh(y); L[0, 1:] = L[1:, 0] = np.sinh(y) * u; L[1:, 1:] += (np.cosh(y) - 1) * np.outer(u, u); q = L @ p; H = L @ h @ L.T
            A.append([f(H, q[0], q[1:]) - f(h, w, k) for f in fs]); r.append(-(val(H, q[0], q[1:]) - val(h, w, k)))
    A, r, F = map(np.array, (A, r, F)); x = np.linalg.lstsq(A, r, rcond=1e-11)[0]; _, sv, vt = np.linalg.svd(A); null = vt[(sv > 1e-10 * sv[0]).sum():]; V = null @ F.T
    U, s2, _ = np.linalg.svd(V, full_matrices=False); keep = s2 > 1e-10 * np.abs(F).max(); return float(np.abs(A @ x - r).max() / np.abs(r).max()), U[:, keep].T @ null, fs
def main():
    out = {}
    for d in (1, 2, 3, 4):
        for spin in ((0,) if d == 1 else (0, 2)): out[f'd{d}_spin{spin}'] = {('tilt' if b else 'level'): dict(zip(('misfit', 'free'), (lambda t: (t[0], len(t[1])))(rows(d, 1.3, spin, b)))) for b in (0, 1)}
    _, N, fs = rows(3, 1.3, 0, 0); pts = [(sym(3), rng.normal(), rng.normal(size=3)) for _ in range(60)]
    dep = np.array([[f(h, w, k) for f in fs] for h, w, k in pts]) - np.array([[f(np.block([[np.zeros((1, 1)), np.zeros((1, 3))], [np.zeros((3, 1)), h[1:, 1:]]]), 0., k) for f in fs] for h, w, k in pts])
    out['K3b_singular_values_of_dependence_on_w_h00_h0i'] = np.linalg.svd(N @ dep.T, compute_uv=False).tolist()                       # one zero: one direction is purely spatial
    _, E, fs = rows(3, 1.3, 0, 1); h = np.zeros((4, 4)); h[1, 1], h[2, 2] = 1, -1; ev = lambda w, k: sum(c * f(h, w, np.array([0, 0, k])) for c, f in zip(E[0], fs)); out['K3c_wave_speed_squared_of_remaining_term'] = -ev(0., 1.) / ev(1., 0.)
    sv = out['K3b_singular_values_of_dependence_on_w_h00_h0i']; out['K3b_ok'] = bool(sv[1] < 1e-8 * sv[0]); out['K3c_ok'] = bool(all(out[f'd{d}_spin{q}']['tilt']['free'] == 1 and out[f'd{d}_spin{q}']['tilt']['misfit'] < 1e-8 for d in (3, 4) for q in (0, 2)) and abs(out['K3c_wave_speed_squared_of_remaining_term'] - 1) < 1e-8)
    (OUT / 'EX-GC198_tilt.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=0))
if __name__ == '__main__': main()
