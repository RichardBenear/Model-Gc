"""EX-GC89: which Wilson weighting does the counting geometry pick? (plan spec/EX-GC89_plan.md, Revision 1)
Theta family: Wilson on-site weight (r/2) sum_y N_x^(1+th) N_y^(1-th); th = 0 (88 B), 1 (88 A), 3/2 (C).
C_S: C plus spin transport U = exp(Gamma_i) on Wilson links, Gamma_i = 1/4 sum_j [a_i, a_j] d_j f, f = -ln N.
C_L: C_S plus (r/8) beta R, R = -N^2 (4 lap f + 2 |grad f|^2).
Links N_x N_y, mass N_x, filled sea, LNO as 87/88. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc89.py            # everything (checks, scan, comparators, massless repair)
"""
import json, os, platform, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('MKL_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc87 as F
AL, BE, R, EPS, KS = F.AL, F.BE, F.R, F.EPS, F.KS
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC89'; OUT.mkdir(parents=True, exist_ok=True)
I4 = np.eye(4, dtype=complex)
VARS = [('T', 0.0), ('T', 0.5), ('T', 1.0), ('T', 1.5), ('T', 2.0), ('S', 1.5), ('L', 1.5)]
CPU_STOP = 1.8 * 3600
vname = lambda v: f'th{v[1]:g}' if v[0] == 'T' else ('C_S' if v[0] == 'S' else 'C_L')


def gam(i, grad):
    """Gamma_i = 1/4 sum_j [a_i, a_j] grad_j (corrected convention, Revision 1)."""
    return sum(0.25 * (AL[i] @ AL[j] - AL[j] @ AL[i]) * grad[j] for j in range(3))


# ---------------- block (axial profile) route ----------------
def weights(N, th):
    Np, Nm = np.roll(N, -1), np.roll(N, 1)
    return dict(lw=N * Np, t2=N ** 2, xon=0.5 * N ** (1 + th) * (Np ** (1 - th) + Nm ** (1 - th)), ms=N)


def dweights(c, th):
    """Exact first and second eps-derivatives at eps = 0 of the weights for N = 1 + eps c (Revision 1, R3)."""
    a, b = 1 + th, 1 - th; cp, cm = np.roll(c, -1), np.roll(c, 1)
    g1 = lambda cy: a * c + b * cy; g2 = lambda cy: a * (a - 1) * c ** 2 + 2 * a * b * c * cy + b * (b - 1) * cy ** 2
    d1 = dict(lw=c + cp, t2=2 * c, xon=0.5 * (g1(cp) + g1(cm)), ms=c)
    d2 = dict(lw=2 * c * cp, t2=2 * c ** 2, xon=0.5 * (g2(cp) + g2(cm)), ms=0 * c)
    return d1, d2


def build(wt, m, ky, kz, spin=None, curv=None):
    """Block Hamiltonian, linear in the weight arrays. spin: per-site (Uy, Uz) transporters on transverse Wilson links; curv: per-site R."""
    L = len(wt['t2']); H = np.zeros((4 * L, 4 * L), complex)
    hop_t = AL[1] * np.sin(ky) + AL[2] * np.sin(kz); link = AL[0] / 2j - BE * R / 2
    for x in range(L):
        y = (x + 1) % L; sx = slice(4 * x, 4 * x + 4); sy = slice(4 * y, 4 * y + 4)
        if spin is None:
            wt_t = BE * R * (2 - np.cos(ky) - np.cos(kz))
        else:
            Uy, Uz = spin[x]
            wt_t = BE * R * 2 - 0.5 * R * BE @ (Uy * np.exp(1j * ky) + Uy.conj().T * np.exp(-1j * ky) + Uz * np.exp(1j * kz) + Uz.conj().T * np.exp(-1j * kz))
        H[sx, sx] += (hop_t + wt_t) * wt['t2'][x] + BE * R * wt['xon'][x] + BE * m * wt['ms'][x]
        if curv is not None: H[sx, sx] += BE * (R / 8) * curv[x]
        H[sx, sy] += link * wt['lw'][x]; H[sy, sx] += link.conj().T * wt['lw'][x]
    return H


def spin_curv(N, kind):
    if kind == 'T': return None, None
    f = -np.log(N); df = (np.roll(f, -1) - np.roll(f, 1)) / 2; lap = np.roll(f, -1) + np.roll(f, 1) - 2 * f
    spin = [(expm(gam(1, (g, 0, 0))), expm(gam(2, (g, 0, 0)))) for g in df]
    curv = -N ** 2 * (4 * lap + 2 * df ** 2) if kind == 'L' else None
    return spin, curv


def Hblock(N, m, ky, kz, v):
    sp, cu = spin_curv(N, v[0]); return build(weights(N, v[1]), m, ky, kz, sp, cu)


def Esea(N, m, TR, v):
    sp, cu = spin_curv(N, v[0]); wt = weights(N, v[1]); t = 0.0
    for (ky, kz), c in TR:
        w = np.linalg.eigvalsh(build(wt, m, ky, kz, sp, cu)); t += c * w[w < 0].sum()
    return t


def full_transverse(L):
    p = 2 * np.pi * np.arange(L) / L; return [(np.array((a, b)), 1) for a in p for b in p]


# ---------------- route 2: exact second derivative (theta family), with zero-mode treatment for m = 0 ----------------
def Pi_pert(L, j, m, TR, th, zero=False):
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L
    w0 = weights(np.ones(L), th); d1, d2 = dweights(c, th); px = 2 * np.pi * x / L; tot = 0.0; a1zz = 0.0
    for (ky, kz), cnt in TR:
        A1 = build(d1, 0.0, ky, kz) + BE_mass(d1['ms'], m); A2 = build(d2, 0.0, ky, kz)
        cols, lam = [], []
        for a in range(L):
            k = (px[a], ky, kz); h = sum(AL[i] * np.sin(k[i]) for i in range(3)) + BE * (m + R * sum(1 - np.cos(ki) for ki in k))
            ev, U = np.linalg.eigh(h); ph = np.exp(1j * px[a] * x) / np.sqrt(L)
            for q in range(4): cols.append(np.kron(ph, U[:, q])); lam.append(ev[q])
        V = np.array(cols).T; lam = np.array(lam); a1 = V.conj().T @ A1 @ V; a2 = np.real(np.diag(V.conj().T @ A2 @ V))
        Z = np.abs(lam) < 1e-12; occ = (lam < 0) & ~Z; emp = (lam > 0) & ~Z
        e2 = a2[occ].sum()
        lo, le = lam[occ][:, None], lam[emp][None, :]
        e2 += 2 * (np.abs(a1[np.ix_(occ, emp)]) ** 2 / (lo - le)).sum()
        if Z.any():
            if not zero: raise RuntimeError('zero modes present; use zero=True')
            e2 += 2 * (np.abs(a1[np.ix_(occ, Z)]) ** 2 / lam[occ][:, None]).sum()
            nz = ~Z; a1zz = max(a1zz, np.abs(a1[np.ix_(Z, Z)]).max())
            M = 0.5 * (V.conj().T @ A2 @ V)[np.ix_(Z, Z)] + (a1[np.ix_(Z, nz)] / (-lam[nz])[None, :]) @ a1[np.ix_(nz, Z)]
            mu = np.linalg.eigvalsh(0.5 * (M + M.conj().T)); e2 += 2 * mu[mu < 0].sum()
        tot += cnt * e2
    return (tot / sd, a1zz) if zero else tot / sd


def BE_mass(ms, m):
    L = len(ms); H = np.zeros((4 * L, 4 * L), complex)
    for x in range(L): H[4 * x:4 * x + 4, 4 * x:4 * x + 4] = BE * m * ms[x]
    return H


# ---------------- full 3D real-space builders (checks) ----------------
def idx3(L):
    return lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)


def grad3(f, L):
    return [(np.roll(f, -1, ax) - np.roll(f, 1, ax)) / 2 for ax in range(3)]


def link_U3(N, kind):
    """U[(site, dir)] for links site -> site + dir; midpoint gradient: longitudinal one-sided, transverse averaged central."""
    L = N.shape[0]; f = -np.log(N); g = grad3(f, L); U = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for i, d in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    if kind == 'T': U[(x, y, z, i)] = I4; continue
                    xn = ((x + d[0]) % L, (y + d[1]) % L, (z + d[2]) % L); gm = [0.0, 0.0, 0.0]
                    for jx in range(3):
                        gm[jx] = (f[xn] - f[x, y, z]) if jx == i else 0.5 * (g[jx][x, y, z] + g[jx][xn])
                    U[(x, y, z, i)] = expm(gam(i, gm))
    return U


def H3(N, m, v, wilson_only=False, U=None):
    L = N.shape[0]; n = L ** 3; H = np.zeros((4 * n, 4 * n), complex); idx = idx3(L); th = v[1]
    if U is None: U = link_U3(N, v[0])
    f = -np.log(N); g = grad3(f, L); lap = sum(np.roll(f, -1, a) + np.roll(f, 1, a) for a in range(3)) - 6 * f
    Rc = -N ** 2 * (4 * lap + 2 * sum(gi ** 2 for gi in g))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s = idx(x, y, z); ss = slice(4 * s, 4 * s + 4); on = 0.0
                for d in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                    on += 0.5 * R * N[x, y, z] ** (1 + th) * N[(x + d[0]) % L, (y + d[1]) % L, (z + d[2]) % L] ** (1 - th)
                H[ss, ss] += BE * on
                if not wilson_only:
                    H[ss, ss] += BE * m * N[x, y, z]
                    if v[0] == 'L': H[ss, ss] += BE * (R / 8) * Rc[x, y, z]
                for i, d in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    t = idx(x + d[0], y + d[1], z + d[2]); st = slice(4 * t, 4 * t + 4)
                    w = N[x, y, z] * N[(x + d[0]) % L, (y + d[1]) % L, (z + d[2]) % L]
                    blk = -0.5 * R * BE @ U[(x, y, z, i)] * w
                    if not wilson_only: blk = blk + AL[i] / 2j * w
                    H[ss, st] += blk; H[st, ss] += blk.conj().T
    return H


def sea3(N, m, v):
    w = np.linalg.eigvalsh(H3(N, m, v)); return w[w < 0].sum()


# ---------------- checks H2-H4c ----------------
def checks():
    out = {}; rng = np.random.default_rng(89)
    TR8 = F.transverse(8); h2 = {}
    for v in VARS:
        for m in (0.0, 0.5):
            num = np.sort([e for (ky, kz), c in TR8 for _ in range(c) for e in np.linalg.eigvalsh(Hblock(np.full(8, 1.1), m, ky, kz, v))])
            w = F.omega(F.kgrid(8), 1.1, m).ravel(); h2[f'{vname(v)}_m{m:g}'] = float(np.abs(num - np.sort(np.concatenate([w, w, -w, -w]))).max())
    out['H2'] = h2; print('H2', max(h2.values()), flush=True)
    L = 8; X = np.indices((L, L, L)); r2 = sum((X[a] - L / 2) ** 2 for a in range(3)); N = 1 + 0.1 * np.exp(-r2 / (2 * 2.0 ** 2))
    h3 = {}
    for th in (0.0, 0.5, 1.0, 1.5, 2.0):
        W = H3(N, 0.0, ('T', th), wilson_only=True); spin = rng.normal(size=4) + 1j * rng.normal(size=4)
        psi = np.kron((N ** (-th)).ravel(), spin); h3[f'th{th:g}'] = float(np.abs(W @ psi).max() / np.abs(psi).max())
    out['H3'] = h3; print('H3', h3, flush=True)
    a = rng.normal(size=3); G = [gam(i, a) for i in range(3)]
    out['H4p'] = dict(identity=float(np.abs(sum(AL[i] @ G[i] for i in range(3)) - sum(AL[i] * a[i] for i in range(3))).max()),
                      antiherm=float(max(np.abs(Gi + Gi.conj().T).max() for Gi in G)))
    L = 6; X = np.indices((L, L, L)); N6 = 1 + 0.08 * np.cos(2 * np.pi * X[0] / L) * np.cos(2 * np.pi * X[1] / L) + 0.05 * np.sin(2 * np.pi * X[2] / L)
    U = link_U3(N6, 'S'); W = H3(N6, 0.0, ('S', 1.5), wilson_only=True); Hf = H3(N6, 0.3, ('L', 1.5))
    adj = 0.0                                                          # reverse transport (from the built matrix) = adjoint of forward
    out['H4a'] = dict(herm_W=float(np.abs(W - W.conj().T).max()), herm_full=float(np.abs(Hf - Hf.conj().T).max()),
                      unitary_U=float(max(np.abs(u @ u.conj().T - I4).max() for u in U.values())))
    S = [np.kron(np.eye(2), s) for s in (F.s1, F.s2, F.s3)]                  # spin rep, commutes with beta
    Gs = {}; idx = idx3(L); Gbig = np.zeros((4 * L ** 3, 4 * L ** 3), complex)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                nvec = rng.normal(size=3); g = expm(0.5j * sum(nvec[k] * S[k] for k in range(3))); Gs[(x, y, z)] = g
                s = idx(x, y, z); Gbig[4 * s:4 * s + 4, 4 * s:4 * s + 4] = g
    U2 = {}
    for (x, y, z, i), u in U.items():
        d = np.eye(3, dtype=int)[i]; U2[(x, y, z, i)] = Gs[(x, y, z)] @ u @ Gs[((x + d[0]) % L, (y + d[1]) % L, (z + d[2]) % L)].conj().T
    W2 = H3(N6, 0.0, ('S', 1.5), wilson_only=True, U=U2); ref = Gbig @ W @ Gbig.conj().T
    out['H4b'] = dict(entrywise=float(np.abs(W2 - ref).max()), eig=float(np.abs(np.linalg.eigvalsh(W2) - np.linalg.eigvalsh(W)).max()))
    print('H4', out['H4p'], out['H4a'], out['H4b'], flush=True)
    out['H4c'] = lichnerowicz(); print('H4c', out['H4c'], flush=True)
    # grouping of symmetric transverse momenta is exact for the spin variants (implementation check)
    L = 8; c = np.cos(2 * np.pi * np.arange(L) / L); grp = {}
    for v in (('S', 1.5), ('L', 1.5)):
        Nn = 1 + 0.05 * c; grp[vname(v)] = float(abs(Esea(Nn, 0.2, F.transverse(L), v) - Esea(Nn, 0.2, full_transverse(L), v)))
    out['H4d_grouping'] = grp; print('H4d', grp, flush=True)
    return out


def lichnerowicz():
    """Continuum identity -(Dslash)^2 = -D.D + R/4 on g = e^{2f} delta, spinor phi(x) e^{iqy}; 2nd-order differences, refinement."""
    Lx, q = 8.0, 0.7; res = []; rng = np.random.default_rng(7); s0 = rng.normal(size=4) + 1j * rng.normal(size=4)
    for n in (64, 128, 256):
        h = Lx / n; x = np.arange(n) * h; N = 1 + 0.2 * np.cos(2 * np.pi * x / Lx); f = -np.log(N)
        Dx = lambda u: (np.roll(u, -1, 0) - np.roll(u, 1, 0)) / (2 * h)
        fx = -(-0.2 * 2 * np.pi / Lx * np.sin(2 * np.pi * x / Lx)) / N        # analytic f'
        fxx = Dx(fx) * 0; fxx = -((-0.2 * (2 * np.pi / Lx) ** 2 * np.cos(2 * np.pi * x / Lx)) * N - (0.2 * 2 * np.pi / Lx * np.sin(2 * np.pi * x / Lx)) ** 2) / N ** 2
        Gy = np.array([gam(1, (g, 0, 0)) for g in fx]); Gz = np.array([gam(2, (g, 0, 0)) for g in fx])
        phi = ((1 + 0.3 * np.sin(2 * np.pi * x / Lx) + 0.2j * np.cos(4 * np.pi * x / Lx))[:, None] * s0[None, :])
        mv = lambda M, u: np.einsum('xab,xb->xa', M, u)
        Dyn = lambda u: 1j * q * u + mv(Gy, u); Dzn = lambda u: mv(Gz, u)
        ef = np.exp(-f)[:, None]
        dslash = lambda u: ef * (u @ AL[0].T * 0 + np.einsum('ab,xb->xa', AL[0], Dx(u)) + np.einsum('ab,xb->xa', AL[1], Dyn(u)) + np.einsum('ab,xb->xa', AL[2], Dzn(u)))
        lhs = -dslash(dslash(phi))
        e3, e1 = np.exp(-3 * f)[:, None], np.exp(f)[:, None]
        DD = e3 * (Dx(e1 * Dx(phi)) + Dyn(e1 * Dyn(phi)) + Dzn(e1 * Dzn(phi)))
        Rc = -np.exp(-2 * f) * (4 * fxx + 2 * fx ** 2)
        res.append(float(np.abs(lhs - (-DD + 0.25 * Rc[:, None] * phi)).max()))
    order = float(np.polyfit(np.log([8.0 / 64, 8.0 / 128, 8.0 / 256]), np.log(res), 1)[0])
    wrong = float(np.abs(Rc).max() * 0.5 * np.abs(phi).max())
    return dict(residual=res, order=order, scale_of_R4_term=wrong)


# ---------------- main scan ----------------
def task(args):
    v, m, L, j = args; t0 = time.process_time(); TR = F.transverse(L)
    c = np.cos(2 * np.pi * j * np.arange(L) / L); sd = (c ** 2).sum() * L * L; E0 = Esea(np.ones(L), m, TR, ('T', 1.0)); vals = []
    for e in EPS:
        vals.append((Esea(1 + e * c, m, TR, v) + Esea(1 - e * c, m, TR, v) - 2 * E0) / e ** 2 / sd)
    P = (4 * vals[0] - vals[1]) / 3
    return dict(v=vname(v), m=m, L=L, j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi_ren=P - F.eps_f2(L, m), cpu=time.process_time() - t0)


def ests(rows):
    rows = sorted(rows, key=lambda r: r['j']); kh = np.array([r['khat2'] for r in rows[:3]]); P = np.array([r['Pi_ren'] for r in rows[:3]])
    c = np.polyfit(kh, P, 2); A = np.vstack([kh, kh ** 2]).T; b = np.linalg.lstsq(A, P, rcond=None)[0]
    return dict(fit3=float(c[1]), a=float(c[2]), slope1=float(P[0] / kh[0]), fit0=float(b[0]), kh1=float(kh[0]))


def main():
    T0 = time.time(); res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), KS=KS)
    cpu = [time.process_time()]
    save = lambda: (OUT / 'EX-GC89_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    res['checks'] = checks(); save()
    jobs = []
    for v in VARS:
        full = v in (('T', 1.5), ('S', 1.5), ('L', 1.5))
        for m in (0.0, 0.2, 0.5):
            for L in (24, 32):
                js = range(1, L // 2 + 1) if (full and L == 32) else range(1, 5)
                jobs += [(v, m, L, j) for j in js]
    for m in (0.2, 0.5): jobs += [(('T', 1.5), m, 16, j) for j in range(1, 5)]                  # H5 route 1
    for th in (0.0, 1.0): jobs += [(('T', th), 0.0, 16, j) for j in range(1, 5)]               # H9 route 1
    for m in (0.2, 0.5):                                                                      # H5s block route (L = 8)
        for v in (('S', 1.5), ('L', 1.5)): jobs.append((v, m, 8, 1))
    jobs.sort(key=lambda a: -a[2])
    rows = []; child = 0.0; stopped = False
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(task, jobs):
            rows.append(r); child += r['cpu']
            if len(rows) % 20 == 0:
                print(f'{len(rows)}/{len(jobs)} cpu {child + time.process_time() - cpu[0]:.0f}s wall {time.time() - T0:.0f}s', flush=True)
                res['rows'] = rows; save()
            if child + time.process_time() - cpu[0] > CPU_STOP:
                stopped = True; pool.terminate(); break
    res['rows'] = rows; res['stopped_at_cap'] = stopped; save()
    if stopped: print('STOPPED at CPU cap'); return
    t1 = time.process_time()
    # H5: route 2 (exact vertices) at L = 16, theta = 1.5
    TR16 = F.transverse(16); h5 = {}
    for m in (0.2, 0.5):
        pp = [Pi_pert(16, j, m, TR16, 1.5) - F.eps_f2(16, m) for j in range(1, 5)]
        fd = [r['Pi_ren'] for r in sorted([r for r in rows if r['v'] == 'th1.5' and r['m'] == m and r['L'] == 16], key=lambda r: r['j'])]
        h5[f'm{m:g}'] = dict(pert=pp, fd=fd, maxabs=max(abs(a - b) for a, b in zip(pp, fd)))
    res['H5'] = h5; print('H5', {k: v['maxabs'] for k, v in h5.items()}, flush=True)
    # H9: massless repair, theta = 0 and 1
    h9 = {}
    for th in (0.0, 1.0):
        pp, z = [], 0.0
        for j in range(1, 5):
            p, a = Pi_pert(16, j, 0.0, TR16, th, zero=True); pp.append(p - F.eps_f2(16, 0.0)); z = max(z, a)
        fd = [r['Pi_ren'] for r in sorted([r for r in rows if r['v'] == f'th{th:g}' and r['m'] == 0.0 and r['L'] == 16], key=lambda r: r['j'])]
        # normalisation: finite-amplitude sea on each side of eps = 0 (j = 1, eps = 0.01)
        c = np.cos(2 * np.pi * np.arange(16) / 16); sd = (c ** 2).sum() * 256; E0 = Esea(np.ones(16), 0.0, TR16, ('T', th))
        side = [float(2 * (Esea(1 + s * 0.01 * c, 0.0, TR16, ('T', th)) - E0) / 1e-4 / sd - F.eps_f2(16, 0.0)) for s in (1, -1)]
        h9[f'th{th:g}'] = dict(pert=pp, fd=fd, maxabs=max(abs(a - b) for a, b in zip(pp, fd)), a1_ZZ=z, one_sided_j1=side)
    res['H9'] = h9; print('H9', {k: v['maxabs'] for k, v in h9.items()}, flush=True)
    # H5s: full 3D (L = 8, j = 1) vs block route for C_S and C_L
    h5s = {}; L = 8; c = np.cos(2 * np.pi * np.arange(L) / L); sd = (c ** 2).sum() * L * L
    for m in (0.2, 0.5):
        E03 = sea3(np.ones((L, L, L)), m, ('T', 1.0))
        for v in (('S', 1.5), ('L', 1.5)):
            vals = []
            for e in EPS:
                s = 0.0
                for sg in (1, -1): s += sea3(np.broadcast_to((1 + sg * e * c)[:, None, None], (L, L, L)).copy(), m, v)
                vals.append((s - 2 * E03) / e ** 2 / sd)
            p3 = (4 * vals[0] - vals[1]) / 3 - F.eps_f2(L, m); pb = [r['Pi_ren'] for r in rows if r['v'] == vname(v) and r['m'] == m and r['L'] == 8][0]
            h5s[f'{vname(v)}_m{m:g}'] = dict(block=pb, full3d=p3, absdiff=abs(pb - p3))
    res['H5s'] = h5s; print('H5s', h5s, flush=True)
    # summaries
    st = {}
    for r in rows:
        st.setdefault(f"{r['v']}_m{r['m']:g}_L{r['L']}", []).append(r)
    summ = {}
    comp = {0.2: max(h5['m0.2']['maxabs'], h5s['C_S_m0.2']['absdiff'], h5s['C_L_m0.2']['absdiff']),
            0.5: max(h5['m0.5']['maxabs'], h5s['C_S_m0.5']['absdiff'], h5s['C_L_m0.5']['absdiff']), 0.0: max(v['maxabs'] for v in h9.values())}
    pooled = max(comp.values())
    for v in VARS:
        for m in (0.0, 0.2, 0.5):
            E = {L: ests(st[f'{vname(v)}_m{m:g}_L{L}']) for L in (24, 32)}
            vals = [3 * KS[L] + E[L][k] for L in (24, 32) for k in ('fit3', 'slope1', 'fit0')]
            full_rows = st[f'{vname(v)}_m{m:g}_L32']; e2 = F.eps_f2(32, m)
            d = dict(Kf32=E[32]['fit3'], est={str(L): E[L] for L in E}, a_rel=E[32]['a'] / abs(e2), F4=abs(E[32]['fit3'] - E[24]['fit3']) / abs(E[32]['fit3']),
                     min_mode=min(r['Pi_ren'] for r in full_rows))
            for lab, err in (('same', comp[m]), ('pooled', pooled)):
                dk = err / E[32]['kh1']; lo, hi = min(vals) - dk, max(vals) + dk
                d[f'Ktot_{lab}'] = [lo, hi]; d[f'cls_{lab}'] = 'positive' if lo > 0 else ('negative (instability)' if hi < 0 else 'unresolved')
            summ[f'{vname(v)}_m{m:g}'] = d
    # quadratic in theta through 0, 1, 2; held-out 0.5, 1.5; root of K_tot
    quad = {}
    for m in (0.0, 0.2, 0.5):
        roots, held = [], []
        for L in (24, 32):
            for k in ('fit3', 'slope1', 'fit0'):
                y = [summ[f'th{t:g}_m{m:g}']['est'][str(L)][k] for t in (0.0, 1.0, 2.0)]; cq = np.polyfit([0, 1, 2], y, 2)
                held.append([float(np.polyval(cq, t) - summ[f'th{t:g}_m{m:g}']['est'][str(L)][k]) for t in (0.5, 1.5)])
                rr = np.roots(cq + np.array([0, 0, 3 * KS[L]])); rr = [float(r.real) for r in rr if abs(r.imag) < 1e-12 and 0 < r.real < 3]
                roots += rr
        quad[f'm{m:g}'] = dict(heldout_resid=held, roots=roots, bracket=[min(roots), max(roots)] if roots else None)
    res['summary'] = summ; res['quad'] = quad
    s88 = json.loads((OUT.parent / 'EX-GC88' / 'EX-GC88_results.json').read_text())['summary']
    res['H1'] = {m: dict(th0=abs(summ[f'th0_m{m}']['Kf32'] - s88[f'B_m{m}']['Kf32']) / s88[f'B_m{m}']['Kf32'],
                         th1=abs(summ[f'th1_m{m}']['Kf32'] - s88[f'A_m{m}']['Kf32']) / s88[f'A_m{m}']['Kf32']) for m in ('0.2', '0.5')}
    res['cpu_s'] = child + (time.process_time() - cpu[0]); res['wall_s'] = time.time() - T0; save()
    print(json.dumps(dict(summ={k: (v['Kf32'], v['Ktot_same'], v['cls_same'], v['min_mode']) for k, v in summ.items()}, quad=quad, H1=res['H1'], cpu=res['cpu_s']), indent=1, default=float))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'checks':
        print(json.dumps(checks(), indent=1, default=float))
    else:
        main()
