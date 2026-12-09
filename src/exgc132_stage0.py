"""EX-GC132 Stage 0 (paper check, seconds): the dynamic measures of the plan applied to known kernels.
Euclidean momentum p = (k, 0, 0, Q), index order (x, y, z, t); Lorentzian by u = Q/k = -i v (v = omega/k).
Kernels: EH (linearised Einstein-Hilbert, gauge invariant), Nordstrom scalar gravity (control), and EH plus a small
gauge-breaking term eps * k^2-free lapse time stiffness (defect model). Measures (definitions frozen in the plan):
  - poles of each amplitude f(u) = O . G_phys(u) . T in the u-plane and their residues (contour integrals);
  - light-cone poles u = +-i  <->  v = +-1; any other pole = extra mode (speed v = i u);
  - G ratios: TT residue vs static scalar amplitude (radiation G vs Newton G);
  - extra weight pi = sum |extra residues| / |light-cone residue| for the tidal observables.
CVM, our construction.  python src/exgc132_stage0.py
"""
import json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC132'
X, Y, Z, T = 0, 1, 2, 3


def E(i, j):
    e = np.zeros((4, 4), complex); e[i, j] = e[j, i] = 1.0; return e


def eh_form(p, h1, h2):
    """Bilinear Euclidean EH (Fierz-Pauli, massless) form x2: 1/2 p^2 h.h - (h p).(h p) + (p h p) tr h - 1/2 p^2 tr^2."""
    p2 = p @ p; t1, t2 = np.trace(h1), np.trace(h2)
    return 0.5 * p2 * np.sum(h1 * h2) - (h1 @ p) @ (h2 @ p) + 0.5 * ((p @ h1 @ p) * t2 + (p @ h2 @ p) * t1) - 0.5 * p2 * t1 * t2


def nord_form(p, h1, h2):
    """Nordstrom control: only the conformal mode phi = tr h / 4 propagates, 1/2 p^2 phi^2 (sign chosen attractive)."""
    return 0.5 * (p @ p) * np.trace(h1) * np.trace(h2) / 16


def defect_form(eps):
    """EH + eps * Q^2 h_tt^2 (a lapse time stiffness: the term the gauge identity forbids)."""
    return lambda p, h1, h2: eh_form(p, h1, h2) + eps * p[T] ** 2 * h1[T, T] * h2[T, T]


def phys_basis(u):
    """Transverse symmetric tensors (h p = 0) for p = (1,0,0,u), polynomial in u. Blocks: S (2), V (1, ty), TT (yy-zz, yz)."""
    tt = E(T, T) - u * E(X, T) + u * u * E(X, X)               # (h p)_t = -u + u = 0 ; (h p)_x = u^2 - u^2 = 0
    s = E(Y, Y) + E(Z, Z)
    vy = E(T, Y) - u * E(X, Y)
    return dict(S=[tt, s], V=[vy], P=[E(Y, Y) - E(Z, Z)], C=[E(Y, Z)])


def sources(u):
    """Conserved local Euclidean sources (p.T = 0) at p = (1,0,0,u), i.e. k^2 x transverse basis (polynomial in k, Q).
    S1: energy density (T_tt = 1, T_xt = -u, T_xx = u^2); S2: transverse pressure (T_yy + T_zz); V: momentum density
    T_ty with T_xy = -u; P, C: the two TT stresses."""
    B = phys_basis(u); return dict(S1=B['S'][0], S2=B['S'][1], V=B['V'][0], P=B['P'][0], C=B['C'][0])


def tidal(u, comp):
    """Linear Riemann R_{t i t j} contracted with h, as a tensor W so that E = sum W*h. p = (1,0,0,u)."""
    p = np.array([1, 0, 0, u], complex); W = np.zeros((4, 4), complex)
    i, j = comp
    # R_{titj} = 1/2 (p_i p_t h_tj + p_t p_j h_it - p_t p_t h_ij - p_i p_j h_tt)  (Euclidean, k-homogeneous)
    W[T, j] += 0.5 * p[i] * p[T]; W[i, T] += 0.5 * p[T] * p[j]; W[i, j] += -0.5 * p[T] ** 2; W[T, T] += -0.5 * p[i] * p[j]
    return (W + W.T) / 2


def amp(form, u, block, obs, src):
    """f(u) = O . G_phys . T restricted to one symmetry block (O, T given as tensors)."""
    if form is nord_form:                                   # control: only phi = tr h / 4 propagates, h = 2 phi delta
        I = np.eye(4); S = sources(u)[src]; return np.sum(obs * I) * np.trace(S) / (1 + u * u)
    p = np.array([1, 0, 0, u], complex); B = phys_basis(u)[block]; S = sources(u)[src]
    K = np.array([[form(p, a, b) for b in B] for a in B]); t = np.array([np.sum(S * a) for a in B])
    o = np.array([np.sum(obs * a) for a in B]); return o @ np.linalg.solve(K, t)


def det_poly(form, block, deg=16, R=1.0):
    """Coefficients of det K_phys(u) (a polynomial) by FFT on a circle, then its roots."""
    n = 4 * deg; us = R * np.exp(2j * np.pi * np.arange(n) / n); B0 = phys_basis(0.3)[block]
    d = []
    for u in us:
        p = np.array([1, 0, 0, u], complex); B = phys_basis(u)[block]
        d.append(np.linalg.det(np.array([[form(p, a, b) for b in B] for a in B])))
    c = np.fft.fft(d) / n / R ** np.arange(n); c = c[:deg + 1]; c[np.abs(c) < 1e-12 * np.abs(c).max()] = 0
    nz = np.nonzero(c)[0]; c = c[:nz.max() + 1]
    return np.roots(c[::-1]) if len(c) > 1 else np.array([])


def cluster(roots, tol=1e-3):
    cl = []
    for z in roots:
        for c in cl:
            if abs(c[0] - z) < tol: c.append(z); break
        else: cl.append([z])
    return [np.mean(c) for c in cl]


def residues(f, poles):
    """Residue of f summed over each (clustered) pole, by a trapezoid contour (exact for rational f up to round-off)."""
    out = []
    for z in poles:
        others = [abs(z - w) for w in poles if abs(z - w) > 1e-9]; r = min(min(others) / 3 if others else 0.1, 0.05, max(abs(z), 1) * 0.05)
        th = 2 * np.pi * np.arange(512) / 512; pts = z + r * np.exp(1j * th)
        out.append(np.mean([f(x) * r * np.exp(1j * t) for x, t in zip(pts, th)]))
    return out


def poly_degree(f, R=1e3):
    """Growth degree of f at large |u| (polynomial part): log-ratio of mean |f| on |u| = R and 10R."""
    a = np.mean([abs(f(R * np.exp(2j * np.pi * (k + .5) / 16))) for k in range(16)]); b = np.mean([abs(f(10 * R * np.exp(2j * np.pi * (k + .5) / 16))) for k in range(16)])
    return float(np.log10(b / a)) if a > 0 and b > 0 else 0.0


def analyse(form, name):
    res = {}
    plan = (('S', 'S1', [(X, X), (Y, Y)]), ('S', 'S2', [(X, X), (Y, Y)]), ('V', 'V', [(X, Y)]), ('P', 'P', [(Y, Y)]), ('C', 'C', [(Y, Z)]))
    for block, src, comps in plan:
        roots = np.array([1j, -1j]) if form is nord_form else det_poly(form, block); roots = cluster(roots)
        for comp in comps:
            f = lambda u, c=comp, b=block, s_=src: amp(form, u, b, tidal(u, c), s_)
            rs = residues(f, roots) if len(roots) else []
            islc = lambda z: abs(z - 1j) < 1e-3 or abs(z + 1j) < 1e-3
            lc = sum(abs(r) for z, r in zip(roots, rs) if islc(z))
            ex = [(complex(z), complex(r)) for z, r in zip(roots, rs) if not islc(z) and abs(r) > 1e-9]
            res[f'{src}_E{"xyzt"[comp[0]]}{"xyzt"[comp[1]]}'] = dict(
                det_roots=[[round(float(z.real), 6), round(float(z.imag), 6)] for z in roots], lightcone_residue=float(lc),
                extra=[dict(speed_v=[(1j * z).real, (1j * z).imag], residue=abs(r)) for z, r in ex],
                pi=float(sum(abs(r) for _, r in ex) / lc) if lc > 1e-12 else None, growth_degree=poly_degree(f))
    # G ratios: static scalar amplitude T.G.T at u = 0 (Newton) vs TT pole residue of T.G.T (radiation)
    p0 = lambda u: np.array([1, 0, 0, u], complex)
    def TGT(u, block):
        B = phys_basis(u)[block]; S = sources(u)[{'S': 'S1'}.get(block, block)]; p = p0(u)
        K = np.array([[form(p, a, b) for b in B] for a in B]); t = np.array([np.sum(S * a) for a in B]); return t @ np.linalg.solve(K, t)
    if form is nord_form: return res
    newton = TGT(0.0, 'S')                                   # EH: 16 pi G (T.T - T^2/2)/k^2 with T_tt = 1 -> 1/2 * c
    rc = residues(lambda u: TGT(u, 'C'), [1j])[0]            # EH: c * T_yz^2 * 2 /(1+u^2) -> residue at u = i: c/(i) ...
    res['G_ratio_TT_over_N'] = float(abs(rc) / abs(newton) / 2) if abs(newton) > 1e-12 else None   # =1 for EH (normalised below)
    return res


def main():
    out = {}
    # gauge identity of the EH form
    rng = np.random.default_rng(0); p = rng.normal(size=4); xi = rng.normal(size=4); g = np.outer(p, xi) + np.outer(xi, p)
    hr = rng.normal(size=(4, 4)); hr = hr + hr.T
    out['eh_gauge_identity'] = float(abs(eh_form(p, g, hr)))
    for name, form in (('EH', eh_form), ('Nordstrom', nord_form), ('EH+defect 1e-2', defect_form(1e-2)), ('EH+defect 1e-3', defect_form(1e-3)),
                       ('EH-defect 1e-2', defect_form(-1e-2))):
        try: out[name] = analyse(form, name)
        except np.linalg.LinAlgError as e: out[name] = dict(error=str(e))
    eh = out['EH']['G_ratio_TT_over_N']
    for k in out:
        if isinstance(out[k], dict) and out[k].get('G_ratio_TT_over_N') is not None: out[k]['G_ratio_norm'] = out[k]['G_ratio_TT_over_N'] / eh
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'stage0.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__' and len(__import__('sys').argv) == 1:
    main()


# ---------------- genericity: random small non-covariant O(p^2) terms with the lattice's exact symmetries ----------------
IDX = [(T, T), (T, X), (X, X), (Y, Y), (Z, Z), (Y, Z), (T, Y), (X, Y), (T, Z), (X, Z)]
TODD = np.array([(a == T) + (b == T) for a, b in IDX]) % 2
PERM = np.eye(10)[[2, 1, 0, 3, 4, 5, 7, 6, 9, 8]]           # x <-> t relabelling of the components


def comps(h): return np.array([h[a, b] for a, b in IDX])


def obasis():
    B = []
    for i in range(4):
        for j in range(i, 4):
            e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; B.append(e / np.linalg.norm(e))
    return B


def kmat(form, p):
    B = obasis(); return np.array([[form(p, a, b) for b in B] for a in B]).real


def gauge_residual(form):
    """max_mu |K(p) g_mu| / (|K(p)| |g_mu|) at p = axis t and x-t diagonal (|p| = 1): the GC118-style residual."""
    B = obasis(); r = 0.0
    for p in (np.array([0, 0, 0, 1.0]), np.array([1, 0, 0, 1.0]) / np.sqrt(2)):
        K = kmat(form, p); nK = np.linalg.norm(K, 2)
        for mu in range(4):
            xi = np.eye(4)[mu]; g = np.outer(p, xi) + np.outer(xi, p); gv = np.array([np.sum(g * b) for b in B])
            r = max(r, np.linalg.norm(K @ gv) / nK / np.linalg.norm(gv))
    return float(r)


def randform(rng):
    """Random O(p^2) bilinear term with the lattice symmetries in the x-t plane: y <-> z, y, z, t reflections, x <-> t."""
    M = [(m + m.T) / 2 for m in (rng.normal(size=(10, 10)) for _ in range(3))]
    mask = np.zeros((10, 10), bool)
    for s in ([0, 1, 2, 3, 4], [5], [6, 7], [8, 9]): mask[np.ix_(s, s)] = True
    for m in M:
        m *= mask; m[3, 3] = m[4, 4] = (m[3, 3] + m[4, 4]) / 2
        for a in (0, 1, 2): m[a, 3] = m[3, a] = m[a, 4] = m[4, a] = (m[a, 3] + m[a, 4]) / 2
        m[8:10, 8:10] = m[6:8, 6:8]
    same = TODD[:, None] == TODD[None, :]; M[0] *= same; M[1] *= same; M[2] *= ~same
    A, Bq, C = M; return [(A + PERM @ Bq @ PERM.T) / 2, (Bq + PERM @ A @ PERM.T) / 2, (C + PERM @ C @ PERM.T) / 2]


def perturbed(M, d):
    def f(p, h1, h2):
        k, Q = p[0], p[3]; Mp = M[0] * k * k + M[1] * Q * Q + M[2] * k * Q
        return eh_form(p, h1, h2) + d * comps(h1) @ Mp @ comps(h2)
    return f


def speeds(form, block):
    return [1j * z for z in cluster(det_poly(form, block)) if (1j * z).real >= -1e-9]


def genericity(n=40, seed=132):
    rng = np.random.default_rng(seed); rows = []
    for t in range(n):
        M = randform(rng)
        for d in (3e-3, 1e-2, 3e-2):
            f = perturbed(M, d); rg = gauge_residual(f); row = dict(trial=t, d=d, rho_g=rg)
            for b in ('S', 'V', 'P', 'C'):
                v = speeds(f, b); row[b] = dict(max_dev=float(max(abs(x - 1) for x in v)), max_imag=float(max(abs(x.imag) for x in v)))
            rows.append(row)
    sumry = {}
    for b in ('S', 'V', 'P', 'C'):
        c = np.array([r[b]['max_dev'] / np.sqrt(r['rho_g']) for r in rows]); ci = np.array([r[b]['max_imag'] > 1e-6 for r in rows])
        sumry[b] = dict(C_median=float(np.median(c)), C_p10=float(np.percentile(c, 10)), C_p90=float(np.percentile(c, 90)), frac_complex=float(ci.mean()))
    return dict(summary=sumry, rows=rows)


if __name__ == '__main__' and len(__import__('sys').argv) > 1 and __import__('sys').argv[1] == 'generic':
    g = genericity(); (OUT / 'stage0_genericity.json').write_text(json.dumps(g, indent=1) + '\n'); print(json.dumps(g['summary'], indent=1))


# ---------------- mode weights (which sources feel the extra modes) ----------------
def TGT(form, u, block, src):
    B = phys_basis(u)[block]; Tt = sources(u)[src]; p = np.array([1, 0, 0, u], complex)
    K = np.array([[form(p, a, b) for b in B] for a in B]); t = np.array([np.sum(Tt * a) for a in B]); return t @ np.linalg.solve(K, t)


def weights(n=6, seed=5):
    rng = np.random.default_rng(seed); rTT = abs(residues(lambda u: TGT(eh_form, u, 'C', 'C'), [1j])[0]); rows = []
    for t in range(n):
        M = randform(rng)
        for d in (1e-2, 1e-3):
            f = perturbed(M, d); rg = gauge_residual(f); row = dict(trial=t, d=d, rho_g=rg)
            for b, src in (('S', 'S1'), ('S', 'S2'), ('V', 'V')):
                z = cluster(det_poly(f, b)); rs = residues(lambda u: TGT(f, u, b, src), z)
                v = [1j * zz for zz in z]
                row[src] = dict(net_real=float(sum((r * 1j).real for x, r in zip(v, rs) if abs(x.imag) < 1e-6 and x.real > 0) / rTT),
                                sum_abs=float(sum(abs(r) for x, r in zip(v, rs) if x.real > 0) / rTT))
            rows.append(row)
    return rows


if __name__ == '__main__' and len(__import__('sys').argv) > 1 and __import__('sys').argv[1] == 'weights':
    w = weights(); (OUT / 'stage0_weights.json').write_text(json.dumps(w, indent=1) + '\n')
    for r in w: print(r['trial'], r['d'], '%.3g' % r['rho_g'], {k: {kk: round(vv / r['rho_g'], 2) for kk, vv in r[k].items()} for k in ('S1', 'S2', 'V')})
