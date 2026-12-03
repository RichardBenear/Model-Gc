"""EX-GC87: does the firing-rate stiffness survive the counted Wilson-Dirac fermion? (plan spec/EX-GC87_plan.md, Rev. 1)
Counting weights: links (hop and Wilson link part) N_x N_y, Wilson on-site N_x^2, mass N_x. Filled Dirac sea, LNO from 86.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc87.py
"""
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC87'; OUT.mkdir(parents=True, exist_ok=True)
R = 1.0; EPS = (0.01, 0.02)
KS = {16: 0.028222438910, 24: 0.028457018701, 32: 0.028556479161}        # frozen (85, massless scalar)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
AL = [np.block([[Z2, s], [s, Z2]]) for s in (s1, s2, s3)]; BE = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)


def omega(k, N, m):
    s2_ = sum(np.sin(ki) ** 2 for ki in k); W = sum(1 - np.cos(ki) for ki in k)
    return np.sqrt(N ** 4 * s2_ + (N * m + N ** 2 * R * W) ** 2)


def kgrid(L):
    p = 2 * np.pi * np.arange(L) / L; return np.meshgrid(p, p, p, indexing='ij')


def eps_f(N, L, m):                          # uniform sea energy per site
    return -2 * omega(kgrid(L), N, m).sum() / L ** 3


def eps_f2(L, m):                            # analytic second derivative at N = 1
    k = kgrid(L); s2_ = sum(np.sin(ki) ** 2 for ki in k); W = sum(1 - np.cos(ki) for ki in k)
    g = s2_ + (m + R * W) ** 2; g1 = 4 * s2_ + 2 * (m + R * W) * (m + 2 * R * W); g2 = 12 * s2_ + 2 * (m + 2 * R * W) ** 2 + 4 * R * W * (m + R * W)
    ok = g > 1e-28; w = np.sqrt(g[ok]); w2 = g2[ok] / (2 * w) - g1[ok] ** 2 / (4 * w ** 3)
    return -2 * w2.sum() / L ** 3


def transverse(L):
    out = {}
    for a in range(L):
        for b in range(L):
            key = tuple(sorted((min(a, L - a), min(b, L - b)))); out[key] = out.get(key, 0) + 1
    return [(2 * np.pi * np.array(k) / L, c) for k, c in out.items()]


def Hblock(N, m, ky, kz):
    L = len(N); H = np.zeros((4 * L, 4 * L), complex)
    on = AL[1] * np.sin(ky) + AL[2] * np.sin(kz) + BE * R * (3 - np.cos(ky) - np.cos(kz))
    link = AL[0] / 2j - BE * R / 2
    for x in range(L):
        y = (x + 1) % L; sx = slice(4 * x, 4 * x + 4); sy = slice(4 * y, 4 * y + 4)
        H[sx, sx] += on * N[x] ** 2 + BE * m * N[x]
        H[sx, sy] += link * N[x] * N[y]; H[sy, sx] += link.conj().T * N[x] * N[y]
    return H


def Esea_block(N, m, TR):
    tot = 0.0
    for (ky, kz), c in TR:
        w = np.linalg.eigvalsh(Hblock(N, m, ky, kz)); tot += c * w[w < 0].sum()
    return tot


def H3(N, m):
    L = N.shape[0]; n = L ** 3; H = np.zeros((4 * n, 4 * n), complex); idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    link = [AL[i] / 2j - BE * R / 2 for i in range(3)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s = idx(x, y, z); ss = slice(4 * s, 4 * s + 4); H[ss, ss] += BE * (3 * R * N[x, y, z] ** 2 + m * N[x, y, z])
                for i, (dx, dy, dz) in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    t = idx(x + dx, y + dy, z + dz); w = N[x, y, z] * N[(x + dx) % L, (y + dy) % L, (z + dz) % L]; st = slice(4 * t, 4 * t + 4)
                    H[ss, st] += link[i] * w; H[st, ss] += link[i].conj().T * w
    return H


def Esea3(N, m):
    w = np.linalg.eigvalsh(H3(N, m)); return w[w < 0].sum(), w


def Pi_mode(L, j, m, TR, E0):
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd2 = (c ** 2).sum() * L * L; v = []
    for e in EPS:
        v.append((Esea_block(1 + e * c, m, TR) + Esea_block(1 - e * c, m, TR) - 2 * E0) / e ** 2 / sd2)
    return (4 * v[0] - v[1]) / 3, abs(v[0] - v[1]) / max(abs(v[0]), 1e-30)


def scalar_axis(L, j):                       # exact massless scalar Pi_ren along the axis (Codex 85 sum)
    s = 4 * np.sin(np.pi * np.arange(L) / L) ** 2; w = np.sqrt(s[:, None, None] + s[None, :, None] + s[None, None, :])
    ws = np.roll(w, -j, axis=0); den = ws + w; return float(np.where(den > 0, (ws - w) ** 2 / np.where(den > 0, den, 1), 0).sum() / L ** 3)


def pert_offaxis(L, m):
    """C2 off-axis: second derivative of E_sea for N = 1 + eps cos(2pi(x+y)/L) in the flat band basis (no 3D eigensolve)."""
    xs = np.arange(L); X, Y, Zc = np.meshgrid(xs, xs, xs, indexing='ij'); c = np.cos(2 * np.pi * (X + Y) / L)
    one = np.ones((L, L, L)); A1 = H3(one + 0, 0 * m)  # placeholder to get shapes
    # derivative Hamiltonians: links weight d(NxNy) = c_x + c_y, d2 = 2 c_x c_y; onsite d(N^2) = 2c, d2 = 2c^2; mass dN = c, d2 = 0
    n = L ** 3; idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    link = [AL[i] / 2j - BE * R / 2 for i in range(3)]
    A1 = np.zeros((4 * n, 4 * n), complex); A2 = np.zeros_like(A1)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s = idx(x, y, z); ss = slice(4 * s, 4 * s + 4); cs = c[x, y, z]
                A1[ss, ss] += BE * (3 * R * 2 * cs + m * cs); A2[ss, ss] += BE * 3 * R * 2 * cs ** 2
                for i, (dx, dy, dz) in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    t = idx(x + dx, y + dy, z + dz); ct = c[(x + dx) % L, (y + dy) % L, (z + dz) % L]; st = slice(4 * t, 4 * t + 4)
                    A1[ss, st] += link[i] * (cs + ct); A1[st, ss] += link[i].conj().T * (cs + ct)
                    A2[ss, st] += link[i] * 2 * cs * ct; A2[st, ss] += link[i].conj().T * 2 * cs * ct
    # flat eigenbasis: plane waves x 4x4 eigenvectors of h(k)
    p = 2 * np.pi * xs / L; cols = []; lam = []
    for a in range(L):
        for b in range(L):
            for d in range(L):
                k = (p[a], p[b], p[d]); h = sum(AL[i] * np.sin(k[i]) for i in range(3)) + BE * (m + R * sum(1 - np.cos(ki) for ki in k))
                ev, U = np.linalg.eigh(h); ph = np.exp(1j * (k[0] * X + k[1] * Y + k[2] * Zc)).ravel() / np.sqrt(n)
                for q in range(4):
                    cols.append(np.kron(ph, U[:, q])); lam.append(ev[q])
    V = np.array(cols).T; lam = np.array(lam)
    a1 = V.conj().T @ A1 @ V; a2 = np.real(np.diag(V.conj().T @ A2 @ V))
    sg = np.sign(lam); la, lb = lam[:, None], lam[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        g = np.where(sg[:, None] * sg[None, :] < 0, 2 * np.abs(lb) / (la - lb) ** 2, 0.0)
    d2abs = (sg * a2).sum() + (np.abs(a1) ** 2 * 2 * g).sum()
    return -0.5 * d2abs / (c ** 2).sum()


def fit3(kh, P):
    c = np.polyfit(kh[:3], P[:3], 2); return dict(a=c[2], K=c[1], c4=c[0], pred4=float(np.polyval(c, kh[3])))


def fit0(kh, P):
    A = np.vstack([kh[:3], kh[:3] ** 2]).T; b, c = np.linalg.lstsq(A, P[:3], rcond=None)[0]; return dict(K=b, c4=c, pred4=float(b * kh[3] + c * kh[3] ** 2))


def main():
    t0 = time.process_time(); res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), KS=KS, r=R)
    # F1, C1, C4: uniform spectra
    L = 8; TR = transverse(L); chk = {}
    for m in (0.0, 0.2, 0.5):
        for Nu in (1.0, 1.1):
            num = np.sort(np.concatenate([np.repeat(np.linalg.eigvalsh(Hblock(np.full(L, Nu), m, ky, kz)), 1) for (ky, kz), c in TR for _ in range(c)]))
            w = omega(kgrid(L), Nu, m).ravel(); ana = np.sort(np.concatenate([w, w, -w, -w]))
            chk[f'm{m:g}_N{Nu:g}'] = float(np.abs(num - ana).max())
    res['F1_C1'] = chk; print('F1/C1', chk, flush=True)
    # F2 lapse charge per mode, uniform N finite difference
    f2 = {}
    for m in (0.0, 0.2, 0.5):
        k = kgrid(L); w = omega(k, 1, m); h = 1e-5; q = (omega(k, 1 + h, m) - omega(k, 1 - h, m)) / (2 * h)
        W = sum(1 - np.cos(ki) for ki in k); pred = 2 - m * (m + R * W) / np.where(w > 0, w, 1) ** 2; ok = w > 1e-9
        f2[f'm{m:g}'] = dict(max_rel=float(np.abs(q[ok] / w[ok] - pred[ok]).max() / np.abs(pred[ok]).min()), rest=float(q.ravel()[1] / w.ravel()[1]) if m == 0 else float(q[0, 0, 0] / w[0, 0, 0]))
    # F2 also from the real-space Hamiltonian (independent of the formula): eigenvalue derivatives at uniform N
    for m in (0.2, 0.5):
        e1 = np.sort(np.linalg.eigvalsh(H3(np.full((4, 4, 4), 1 + 1e-5), m))); e0 = np.sort(np.linalg.eigvalsh(H3(np.full((4, 4, 4), 1 - 1e-5), m)))
        ec = np.sort(np.linalg.eigvalsh(H3(np.ones((4, 4, 4)), m))); q = (e1 - e0) / 2e-5; pos = ec > 1e-9
        kk = kgrid(4); w = omega(kk, 1, m).ravel(); W = sum(1 - np.cos(ki) for ki in kk).ravel(); pr = 2 - m * (m + R * W) / w ** 2
        f2[f'realspace_m{m:g}_qE_range'] = [float((q[pos] / ec[pos]).min()), float((q[pos] / ec[pos]).max())]; f2[f'formula_m{m:g}_qE_range'] = [float(pr.min()), float(pr.max())]
    res['F2'] = f2; print('F2', f2, flush=True)
    # F0 massless bound + positivity readings, full 3D L = 8
    rng = np.random.default_rng(20261203); xs = np.arange(8); f0 = {}
    for m in (0.0, 0.2, 0.5):
        vals = []
        for i in range(10):
            d = np.zeros((8, 8, 8))
            for _ in range(6):
                kv = rng.integers(-2, 3, 3); ph = rng.uniform(0, 2 * np.pi)
                d += np.cos(2 * np.pi * (kv[0] * xs[:, None, None] + kv[1] * xs[None, :, None] + kv[2] * xs[None, None, :]) / 8 + ph)
            d *= rng.uniform(0.02, 0.2) / max(np.sqrt((d ** 2).mean()), 1e-12); N = 1 + d
            E, w = Esea3(N, m); sub = sum(eps_f(v, 8, m) for v in N.ravel()); vals.append(float(E - sub))
            if i == 0: f0[f'pm_sym_m{m:g}'] = float(np.abs(np.sort(w) + np.sort(w)[::-1]).max()) if m == 0 else None
        f0[f'm{m:g}'] = dict(min=min(vals), max=max(vals), vals=vals)
    res['F0_T2'] = f0; print('F0', {k: (v['min'], v['max']) if isinstance(v, dict) else v for k, v in f0.items()}, flush=True)
    # stiffness, L = 16, 24, 32
    st = {}
    for L in (16, 24, 32):
        TR = transverse(L); x = np.arange(L)
        for m in (0.0, 0.2, 0.5):
            E0 = Esea_block(np.ones(L), m, TR); e2 = eps_f2(L, m); js = list(range(1, (L // 2) + 1)) if L == 32 else [1, 2, 3, 4]
            rows = []
            for j in js:
                P, c3 = Pi_mode(L, j, m, TR, E0); rows.append(dict(j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi=P, Pi_ren=P - e2, C3=c3))
            kh = np.array([r['khat2'] for r in rows[:4]]); Pr = np.array([r['Pi_ren'] for r in rows[:4]])
            st[f'm{m:g}_L{L}'] = dict(eps2=e2, rows=rows, fit3=fit3(kh, Pr), fit0=fit0(kh, Pr), slope1=Pr[0] / kh[0], min_Pi_ren=min(r['Pi_ren'] for r in rows))
            print(L, m, 'eps2', e2, 'Pi_ren', [round(r['Pi_ren'], 9) for r in rows[:4]], 'K3', st[f'm{m:g}_L{L}']['fit3']['K'], 'a', st[f'm{m:g}_L{L}']['fit3']['a'], flush=True)
    res['stiff'] = st
    # scalar axis for the short-wave scan
    res['scalar_axis_L32'] = [scalar_axis(32, j) for j in range(1, 17)]
    # C2 comparators
    c2 = {}
    for L in (6, 8):
        TR = transverse(L); x = np.arange(L)
        for m in (0.0, 0.5):
            c = np.cos(2 * np.pi * x / L); sd = (c ** 2).sum() * L * L; E0b = Esea_block(np.ones(L), m, TR); E03 = Esea3(np.ones((L, L, L)), m)[0]
            vb, v3 = [], []
            for e in EPS:
                vb.append((Esea_block(1 + e * c, m, TR) + Esea_block(1 - e * c, m, TR) - 2 * E0b) / e ** 2 / sd)
                N3p = np.broadcast_to((1 + e * c)[:, None, None], (L, L, L)).copy(); N3m = np.broadcast_to((1 - e * c)[:, None, None], (L, L, L)).copy()
                v3.append((Esea3(N3p, m)[0] + Esea3(N3m, m)[0] - 2 * E03) / e ** 2 / sd)
            e2 = eps_f2(L, m); pb = (4 * vb[0] - vb[1]) / 3 - e2; p3 = (4 * v3[0] - v3[1]) / 3 - e2
            c2[f'axial_m{m:g}_L{L}'] = dict(block=pb, full=p3, absdiff=abs(pb - p3))
    for m in (0.2, 0.5):
        L = 8; xs = np.arange(L); X, Y, Zc = np.meshgrid(xs, xs, xs, indexing='ij'); c = np.cos(2 * np.pi * (X + Y) / L); sd = (c ** 2).sum()
        E03 = Esea3(np.ones((L, L, L)), m)[0]; v3 = []
        for e in EPS: v3.append((Esea3(1 + e * c, m)[0] + Esea3(1 - e * c, m)[0] - 2 * E03) / e ** 2 / sd)
        e2 = eps_f2(L, m); p3 = (4 * v3[0] - v3[1]) / 3 - e2; pp = pert_offaxis(L, m) - e2
        c2[f'offaxis110_m{m:g}_L8'] = dict(full=p3, pert=pp, absdiff=abs(p3 - pp))
    res['C2'] = c2; print('C2', c2, flush=True)
    res['cpu_s'] = time.process_time() - t0
    (OUT / 'EX-GC87_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); print('cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
