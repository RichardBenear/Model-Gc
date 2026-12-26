"""EX-GC198 (exploratory desk): does any-order ticking fix the contact term, given only the particles' positive part?
CVM, our construction; the mathematics is standard.  Forecasts: explore/LOG.md row.   python src/exgc198.py
Second-order action of matter on a rippled geometry h (upper indices), wave (w, k):  S = particle part + contact part.
Particle part of a state of mass^2 s and energy E = sqrt(s + k^2): n(E -> on shell)/(E^2 - w^2), n = the state's |<0|T|state>|^2 >= 0.
Any-order ticking = S unchanged under h^{mn} -> h^{mn} + p^m x^n + p^n x^m (relabelling of space and time)."""
import json, itertools
from pathlib import Path
import numpy as np
from scipy.integrate import quad
OUT = Path('results/EX-GC198'); rng = np.random.default_rng(198)
def eta(d): return np.diag([1.] + [-1.] * d)
def pi(w, k): g = eta(len(k)); lo = g @ np.r_[w, k]; return np.outer(lo, lo) - g * (w * w - k @ k)
def n_state(w, k, spin):
    """rank-4 weight of a state, transverse to (w, k); w = E on shell gives the true positive weight times s-independent factors"""
    P = pi(w, k); D = len(k) + 1; a = np.einsum('ab,cd->abcd', P, P)
    return a if spin == 0 else .5 * (np.einsum('ac,bd->abcd', P, P) + np.einsum('ad,bc->abcd', P, P)) - a / (D - 1)
def particle(w, k, s, spin):
    """states of both frequency signs: even powers of E stay E^2, odd powers E^(2a+1) become E^(2a) w"""
    E = np.sqrt(s + k @ k); p, m = n_state(E, k, spin), n_state(-E, k, spin); return ((p + m) / 2 + w * (p - m) / (2 * E)) / (E * E - w * w)
def basis(d):
    """all rotation-invariant quadratic forms in h with two powers of (w, k) [first list] or none [second list]"""
    def terms(h, w, k): a, v, H = h[0, 0], h[0, 1:], h[1:, 1:]; t = np.trace(H); return a, v, H, t
    q0 = [lambda a, v, H, t, w, k: a * a, lambda a, v, H, t, w, k: a * t, lambda a, v, H, t, w, k: t * t, lambda a, v, H, t, w, k: (H * H).sum(), lambda a, v, H, t, w, k: v @ v]
    q2 = [lambda *x, f=f: x[4] ** 2 * f(*x) for f in q0] + [lambda *x, f=f: (x[5] @ x[5]) * f(*x) for f in q0] + [
        lambda a, v, H, t, w, k: w * a * (v @ k), lambda a, v, H, t, w, k: w * t * (v @ k), lambda a, v, H, t, w, k: w * (v @ H @ k),
        lambda a, v, H, t, w, k: (v @ k) ** 2, lambda a, v, H, t, w, k: a * (k @ H @ k), lambda a, v, H, t, w, k: t * (k @ H @ k), lambda a, v, H, t, w, k: ((H @ k) ** 2).sum()]
    return [lambda h, w, k, f=f: f(*terms(h, w, k), w, k) for f in q2], [lambda h, w, k, f=f: f(*terms(h, w, k), w, k) for f in q0]
def sym(d): x = rng.normal(size=(d + 1, d + 1)); return x + x.T
def bil(f, h, g, w, k): return (f(h + g, w, k) - f(h - g, w, k)) / 4
def solve(d, s, spin, npt=160):
    """contact term from the relabelling rule alone.  Returns coefficients, misfit, and the free directions (as functions, not as coefficient vectors)"""
    b2, b0 = basis(d); fs = b2 + b0; A, r, F = [], [], []
    for _ in range(npt):
        w, k = rng.normal(), rng.normal(size=d); h, x = sym(d), rng.normal(size=d + 1); p = np.r_[w, k]; g = np.outer(p, x) + np.outer(x, p)
        A.append([bil(f, h, g, w, k) for f in fs]); r.append(-np.einsum('ab,abcd,cd', h, particle(w, k, s, spin), g)); F.append([f(h, w, k) for f in fs])
    A, r, F = map(np.array, (A, r, F)); x = np.linalg.lstsq(A, r, rcond=1e-11)[0]; u, sv, vt = np.linalg.svd(A); null = vt[(sv > 1e-10 * sv[0]).sum():]
    val = null @ F.T; sv2 = np.linalg.svd(val, compute_uv=False) if len(null) else np.array([]); free = int((sv2 > 1e-10 * np.abs(F).max()).sum()) if len(null) else 0   # drops combinations that vanish identically
    return x, float(np.abs(A @ x - r).max() / np.abs(r).max()), null, free, fs
def J(r): q = np.sqrt(1 + 4 * r * r); return 24 * np.pi * (r * r / 4 / np.pi - r ** 4 / (2 * np.pi * q) * np.log((q + 1) / (q - 1)))
def c_pair(s, m): return 4 * m ** 4 / s ** 2 / (4 * np.pi * np.sqrt(s * (s - 4 * m * m)))                    # one free scalar, from <0|T|p q>
def moment(f, m): return quad(lambda t: f(4 * m * m / np.cos(t) ** 2) * c_pair(4 * m * m / np.cos(t) ** 2, m) * 8 * m * m * np.tan(t) / np.cos(t) ** 2, 0, np.pi / 2, epsabs=1e-13, epsrel=1e-12)[0]
def amp(p, q, m):
    """<0|T_mn|p q> of one scalar in 1+1, energies on shell (without the 1/sqrt(4 Ep Eq))"""
    P, Q = np.array([np.hypot(p, m), p]), np.array([np.hypot(q, m), q]); g = eta(1); a, b = g @ P, g @ Q; return -np.outer(a, b) - np.outer(b, a) + g * (P @ g @ Q + m * m), P + Q
def main():
    V = {}
    # K1
    worst = 0; neg = 0
    for _ in range(200):
        m, p, q = rng.uniform(.1, 3), *rng.normal(size=2) * 2; T, P = amp(p, q, m); s = P[0] ** 2 - P[1] ** 2; worst = max(worst, np.abs(T - (T[1, 1] / pi(P[0], P[1:])[1, 1]) * pi(P[0], P[1:])).max() / np.abs(T).max(), abs((T[1, 1] / pi(P[0], P[1:])[1, 1]) ** 2 * s * s / (4 * m ** 4) - 1))
    tot = [12 * np.pi * moment(lambda s: 1., m) for m in (.2, 1., 5.)]; V['K1'] = dict(form_misfit=worst, total=tot, ok=bool(worst < 1e-6 and max(abs(np.array(tot) - 1)) < 1e-6))
    # K2
    rows = []; x, mis, null, free, fs = solve(1, 1.7, 0); w, k = .7, np.array([1.3]); h = eta(1)
    for r in (.5, 1., 2., 4.):
        rows.append(dict(m_over_k=r, one_minus_J=1 - J(r), total=12 * np.pi * moment(lambda s: 1 / (s + 1), r), particle=12 * np.pi * moment(lambda s: s * s / (s + 1) - s, r)))
    con = []                                                                 # scale part of the solved contact term: expect p^2-part = -(w^2 - k^2), constant -s
    for s in (.5, 1.7, 6.):
        xs, ms, _, fr, fs = solve(1, s, 0); g = lambda w, k: sum(c * f(h, w, np.array([k])) for c, f in zip(xs, fs)); con.append([s, g(1., 0.) - g(0., 0.), g(0., 1.) - g(0., 0.), g(0., 0.), ms, fr])
    V['K2'] = dict(contact_scale_per_state=[dict(zip(('s', 'w2', 'k2', 'const', 'misfit', 'free'), c)) for c in con], rows=rows,
        ok=bool(all(c[5] == 0 and c[4] < 1e-8 and abs(c[1] + 1) < 1e-7 and abs(c[2] - 1) < 1e-7 for c in con) and all(abs(r['total'] - r['one_minus_J']) < 1e-6 and abs(r['particle'] + 1 - r['one_minus_J']) < 1e-6 for r in rows)))
    # K3, K4
    V['K3'], V['K4'] = {}, {}; ok3 = ok4 = True
    for d in (2, 3, 4):
        for spin in (0, 2):
            for s in (.5, 3.):
                x, mis, null, free, fs = solve(d, s, spin); z = np.zeros(d); S = np.zeros((d + 1, d + 1)); S[1:, 1:] = np.eye(d); H = np.zeros((d + 1, d + 1)); H[1, 1], H[2, 2] = 1, -1
                ev = lambda c, h, w, k: sum(a * f(h, w, k) for a, f in zip(c, fs)); F = np.array([[f(sym(d), rng.normal(), rng.normal(size=d)) for f in fs] for _ in range(60)]); eh = null[np.argmax(np.abs(null @ F.T).max(1))]; ratio = ev(eh, S, 1., z) / ev(eh, H, 1., z) * 1.
                # static ripple along the last axis: transverse scale vs shear; needs d >= 3
                stat = None
                if d == 3: a, b = np.zeros((4, 4)), np.zeros((4, 4)); a[1, 1] = a[2, 2] = 1; b[1, 1], b[2, 2] = 1, -1; ke = np.array([0, 0, 1.]); stat = ev(eh, a, 0., ke) / ev(eh, b, 0., ke)
                # K4: particular solution with the EH direction removed so that the total is ~ p^4 : inertia of uniform scale and shear, particle vs total
                E2 = s; full = lambda h, w: np.einsum('ab,abcd,cd', h, particle(w, z, s, spin), h) + ev(x, h, w, z); hh = 1e-2; P = lambda h: (np.einsum('ab,abcd,cd', h, particle(hh, z, s, spin) - particle(0., z, s, spin), h)) / hh ** 2
                Cs = lambda c, h: ev(c, h, 1., z) - ev(c, h, 0., z); t = -(P(H) + Cs(x, H)) / Cs(eh, H); tot = P(S) + Cs(x + t * eh, S)                                # shear inertia set to zero with the one free constant; what is left for the scale?
                V['K3'][f'd{d}_spin{spin}_s{s}'] = dict(misfit=mis, free=free, uniform_scale_over_shear=ratio, target=-d * (d - 1) / 2, static_ratio=stat); ok3 &= mis < 1e-8 and free == 1 and abs(ratio + d * (d - 1) / 2) < 1e-6 and (stat is None or abs(stat + 1) < 1e-6)
                V['K4'][f'd{d}_spin{spin}_s{s}'] = dict(particle_scale=P(S), particle_shear=P(H), total_scale_when_shear_zero=tot); ok4 &= P(S) > -1e-9 and P(H) > -1e-9 and abs(tot) < 1e-2
    V['K3']['ok'], V['K4']['ok'] = bool(ok3), bool(ok4)
    # K5: < [ int N T00 , int b T01 ] > , N = cos kx, b = sin kx, box L, pair sum over exact box momenta
    out = []
    for m in (.5, 1.):
        for L in (40., 60.):
            for j in (3, 6):
                k = 2 * np.pi * j / L; nn = np.arange(-200000, 200001); p = 2 * np.pi * nn / L; q = k - p; Ep, Eq = np.hypot(p, m), np.hypot(q, m); T00 = -2 * Ep * Eq + (Ep * Eq - p * q + m * m); T01 = Ep * q + Eq * p; G = (T00 * T01 / (4 * Ep * Eq)).sum() / L       # sum_states A00 A01
                out.append(dict(m=m, L=L, k=k, ratio=float(abs(G) / (k ** 3 / (12 * np.pi)))))
    V['K5'] = dict(rows=out, ok=bool(all(abs(r['ratio'] - 1) < 1e-4 for r in out)))
    OUT.mkdir(exist_ok=True, parents=True); (OUT / 'EX-GC198_score.json').write_text(json.dumps(V, indent=1, default=float)); print(json.dumps(V, indent=0, default=float))
if __name__ == '__main__': main()
