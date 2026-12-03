"""EX-GC90: counted lattice Dirac-Kahler field (plan spec/EX-GC90_plan.md, Revision 1).
Cochains on all cells of the cubic lattice; coupling k-cell c -> (k+1)-cell c' = lapse x (w_c'/w_c)^(1/2) x incidence,
Hodge weight w_c = N_c^(2k-3), lapse V_c = N_c, mass m N_c (-1)^k. Rules: 'G' geometric cell rate, symmetric lapse
sandwich (primary); 'A' arithmetic cell rate (reading); 'O' geometric rate, lapse ordering (VD+DV)/2 (reading).
Vacuum: filled sea minus one uniform energy density per vertex at the vertex rate.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc90.py           # checks, scan, comparators
  python src/exgc90.py checks    # checks only
"""
import json, os, platform, sys, time, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc87 as F
KS = F.KS; EPS = (0.01, 0.02); CPU_STOP = 1.8 * 3600
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC90'; OUT.mkdir(parents=True, exist_ok=True)
TAUS = list(itertools.product((0, 1), repeat=3)); TI = {t: i for i, t in enumerate(TAUS)}; DEG = np.array([sum(t) for t in TAUS])


def sgn(i, t):
    return (-1) ** sum(t[j] for j in range(i))


# ---------------- weights as monomials in the cell rates ----------------
def entry_monos(k, rule):
    """Coupling from a k-cell (rate Nl) to a (k+1)-cell (rate Nu): list of (coef, power of Nu, power of Nl)."""
    if rule in ('G', 'A'):
        return [(1.0, k, 2 - k)]
    return [(0.5, (2 * k - 1) / 2, (5 - 2 * k) / 2), (0.5, (2 * k + 1) / 2, (3 - 2 * k) / 2)]      # 'O': (V_l + V_u)/2 x ratio


# ---------------- block route (axial N, transverse momenta) ----------------
def incidence_block(L):
    """Entries (upper, lower, kind): kind 0 = x-direction, coefficient given; kind 1/2 = transverse y/z (factor e^{ik}-1)."""
    U, Lo, C, K, XL, XU = [], [], [], [], [], []
    for x in range(L):
        for t in TAUS:
            for i in range(3):
                if t[i]: continue
                tu = list(t); tu[i] = 1; tu = tuple(tu); s = sgn(i, t)
                if i == 0:
                    for xl, cf in ((x, -1.0), ((x + 1) % L, 1.0)):
                        U.append(8 * x + TI[tu]); Lo.append(8 * xl + TI[t]); C.append(s * cf); K.append(0); XL.append(xl); XU.append(x)
                else:
                    U.append(8 * x + TI[tu]); Lo.append(8 * x + TI[t]); C.append(s); K.append(i); XL.append(x); XU.append(x)
    return dict(U=np.array(U), Lo=np.array(Lo), C=np.array(C, complex), K=np.array(K), XL=np.array(XL), XU=np.array(XU))


def cell_rates_1d(N, rule):
    """Rate of every block cell (x, tau): N_x if tau_x = 0, else mean of N_x, N_{x+1} (geometric or arithmetic)."""
    Np = np.roll(N, -1); ext = np.sqrt(N * Np) if rule in ('G', 'O') else 0.5 * (N + Np)
    return np.array([[ext[x] if t[0] else N[x] for t in TAUS] for x in range(len(N))]).ravel()


def block_parts(L, N, m, rule, inc):
    r = cell_rates_1d(N, rule); ru, rl = r[inc['U']], r[inc['Lo']]; k = DEG[inc['Lo'] % 8]
    w = np.zeros(len(ru))
    for kk in range(3):
        sel = k == kk
        for cf, pu, pl in entry_monos(kk, rule): w[sel] += cf * ru[sel] ** pu * rl[sel] ** pl
    mass = m * r * (-1.0) ** DEG[np.arange(8 * L) % 8]
    return w, mass


def assemble(L, inc, w, mass, ky, kz):
    ph = np.where(inc['K'] == 1, np.exp(1j * ky) - 1, np.where(inc['K'] == 2, np.exp(1j * kz) - 1, 1.0))
    H = np.zeros((8 * L, 8 * L), complex); np.add.at(H, (inc['U'], inc['Lo']), inc['C'] * ph * w)
    H = H + H.conj().T; H[np.arange(8 * L), np.arange(8 * L)] += mass
    return H


def Esea(N, m, TR, rule, inc=None):
    L = len(N); inc = inc or incidence_block(L); w, mass = block_parts(L, N, m, rule, inc); t = 0.0
    for (ky, kz), c in TR:
        e = np.linalg.eigvalsh(assemble(L, inc, w, mass, ky, kz)); tol = 1e-10 * max(1.0, np.abs(e).max()); t += c * e[e < -tol].sum()
    return t


def omega(k, N, m):
    s = sum(4 * np.sin(ki / 2) ** 2 for ki in k); return N * np.sqrt(N ** 2 * s + m ** 2)


def eps2(L, m):
    k = F.kgrid(L); s = sum(4 * np.sin(ki / 2) ** 2 for ki in k); g = s + m ** 2; ok = g > 1e-28
    g1 = 4 * s + 2 * m ** 2; g2 = 12 * s + 2 * m ** 2; w = np.sqrt(g[ok]); w2 = g2[ok] / (2 * w) - g1[ok] ** 2 / (4 * w ** 3)
    return -4 * w2.sum() / L ** 3


# exact derivatives (geometric monomials): each cell rate = N_x^a N_{x+1}^b
def block_derivs(L, c, m, rule, inc):
    ex = np.array([[(0.5, 0.5) if t[0] else (1.0, 0.0) for t in TAUS] for x in range(L)]).reshape(-1, 2)
    xs = np.repeat(np.arange(L), 8); cx, cxp = c[xs], np.roll(c, -1)[xs]
    mean1 = ex[:, 0] * cx + ex[:, 1] * cxp; mean2 = ex[:, 0] * cx ** 2 + ex[:, 1] * cxp ** 2         # per-cell s1, s2 for exponent 1
    k = DEG[inc['Lo'] % 8]; u, lo = inc['U'], inc['Lo']; w1 = np.zeros(len(u)); w2 = np.zeros(len(u))
    for kk in range(3):
        sel = k == kk
        for cf, pu, pl in entry_monos(kk, rule):
            s1 = pu * mean1[u[sel]] + pl * mean1[lo[sel]]; s2 = pu * mean2[u[sel]] + pl * mean2[lo[sel]]
            w1[sel] += cf * s1; w2[sel] += cf * (s1 ** 2 - s2)
    sg = (-1.0) ** DEG[np.arange(8 * L) % 8]
    return (w1, m * sg * mean1), (w2, m * sg * (mean1 ** 2 - mean2))


def Pi_pert(L, j, m, TR, rule):
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L; inc = incidence_block(L)
    w0, m0 = block_parts(L, np.ones(L), m, rule, inc); (w1, m1), (w2, m2) = block_derivs(L, c, m, rule, inc); tot = 0.0
    for (ky, kz), cnt in TR:
        lam, V = np.linalg.eigh(assemble(L, inc, w0, m0, ky, kz))
        A1 = V.conj().T @ assemble(L, inc, w1, m1, ky, kz) @ V; A2 = np.real(np.diag(V.conj().T @ assemble(L, inc, w2, m2, ky, kz) @ V))
        occ, emp = lam < 0, lam > 0
        tot += cnt * (A2[occ].sum() + 2 * (np.abs(A1[np.ix_(occ, emp)]) ** 2 / (lam[occ][:, None] - lam[emp][None, :])).sum())
    return tot / sd


# ---------------- full 3D cell complex ----------------
def cells3(L):
    return [(n, t) for n in itertools.product(range(L), repeat=3) for t in TAUS]


def full3(N, m, rule, parts=False):
    """Full 3D Hamiltonian from a cell list (independent of the block construction). parts=True returns (d, weights...)."""
    L = N.shape[0]; cl = cells3(L); idx = {c: a for a, c in enumerate(cl)}; n = len(cl)
    def verts(nv, t):
        return [tuple((nv[a] + s[a]) % L for a in range(3)) for s in itertools.product(*[(0, 1) if t[a] else (0,) for a in range(3)])]
    def rate(nv, t):
        v = np.array([N[q] for q in verts(nv, t)]); return float(np.exp(np.log(v).mean())) if rule in ('G', 'O') else float(v.mean())
    r = np.array([rate(nv, t) for nv, t in cl]); D = np.zeros((n, n)); H = np.zeros((n, n))
    for a, (nv, t) in enumerate(cl):
        k = sum(t)
        for i in range(3):
            if t[i]: continue
            tu = list(t); tu[i] = 1; tu = tuple(tu); s = sgn(i, t)
            up = tuple(nv); dn = tuple((nv[b] - (1 if b == i else 0)) % L for b in range(3))
            for nu, cf in ((up, -1.0), (dn, 1.0)):
                b = idx[(nu, tu)]; D[b, a] += s * cf
                H[b, a] += s * cf * sum(c0 * r[b] ** pu * r[a] ** pl for c0, pu, pl in entry_monos(k, rule))
    H = H + H.T; H[np.arange(n), np.arange(n)] += m * r * (-1.0) ** np.array([sum(t) for _, t in cl])
    return (H, D, r, cl) if parts else H


def sea_full(N, m, rule):
    e = np.linalg.eigvalsh(full3(N, m, rule)); tol = 1e-10 * np.abs(e).max(); return e[e < -tol].sum()


def Pi_pert_full(N0shape, cfield, m, rule):
    """Exact second derivative of the sea, full 3D, flat eigenbasis; vertex field c (3D array); geometric monomials."""
    L = N0shape; one = np.ones((L, L, L)); H0, D, r, cl = full3(one, m, rule, parts=True); n = len(cl)
    def verts(nv, t):
        return [tuple((nv[a] + s[a]) % L for a in range(3)) for s in itertools.product(*[(0, 1) if t[a] else (0,) for a in range(3)])]
    mean1 = np.array([np.mean([cfield[q] for q in verts(nv, t)]) for nv, t in cl]); mean2 = np.array([np.mean([cfield[q] ** 2 for q in verts(nv, t)]) for nv, t in cl])
    deg = np.array([sum(t) for _, t in cl]); A1 = np.zeros((n, n)); A2 = np.zeros((n, n))
    rows, cols = np.nonzero(D)
    for b, a in zip(rows, cols):
        k = deg[a]; s1t = s2t = 0.0
        for c0, pu, pl in entry_monos(k, rule):
            s1 = pu * mean1[b] + pl * mean1[a]; s2 = pu * mean2[b] + pl * mean2[a]; s1t += c0 * s1; s2t += c0 * (s1 ** 2 - s2)
        A1[b, a] = D[b, a] * s1t; A2[b, a] = D[b, a] * s2t
    sg = (-1.0) ** deg; A1 = A1 + A1.T; A2 = A2 + A2.T; A1[np.arange(n), np.arange(n)] += m * sg * mean1; A2[np.arange(n), np.arange(n)] += m * sg * (mean1 ** 2 - mean2)
    lam, V = np.linalg.eigh(H0); a1 = V.T @ A1 @ V; a2 = np.diag(V.T @ A2 @ V); occ, emp = lam < 0, lam > 0
    return a2[occ].sum() + 2 * (a1[np.ix_(occ, emp)] ** 2 / (lam[occ][:, None] - lam[emp][None, :])).sum()


# ---------------- E4: continuum limit of the curved operator ----------------
def continuum_check():
    Lx, q, A = 8.0, 0.7, 0.2; kx = 2 * np.pi / Lx
    Nf = lambda x: 1 + A * np.cos(kx * x)
    ph = {t: 0.37 * TI[t] for t in TAUS}
    af = {t: (lambda x, t=t: (1 + 0.3 * np.sin(kx * x + ph[t]) + 0.1j * np.cos(2 * kx * x + 2 * ph[t]))) for t in TAUS}   # components (x dependence), times e^{iqy}
    # continuum operators by Fourier in x on a fine grid
    M = 2048; xg = np.arange(M) * Lx / M; kk = 2 * np.pi * np.fft.fftfreq(M, Lx / M)
    dx = lambda f: np.fft.ifft(1j * kk * np.fft.fft(f))
    Ng = Nf(xg); W = 1 / Ng; sV = np.sqrt(Ng)
    def d_op(a):            # a: dict tau -> array (x-dependence; e^{iqy} implicit; z-independent)
        out = {t: np.zeros(M, complex) for t in TAUS}
        for t in TAUS:
            for i in range(3):
                if t[i]: continue
                tu = list(t); tu[i] = 1; tu = tuple(tu); der = dx(a[t]) if i == 0 else (1j * q * a[t] if i == 1 else 0 * a[t])
                out[tu] += sgn(i, t) * der
        return out
    def dT_op(b):           # flat L2 adjoint of d
        out = {t: np.zeros(M, complex) for t in TAUS}
        for t in TAUS:
            for i in range(3):
                if t[i]: continue
                tu = list(t); tu[i] = 1; tu = tuple(tu); der = -dx(b[tu]) if i == 0 else (-1j * q * b[tu] if i == 1 else 0 * b[tu])
                out[t] += sgn(i, t) * der
        return out
    a = {t: af[t](xg) for t in TAUS}
    up_c = {t: sV * v for t, v in d_op({t: sV * a[t] for t in TAUS}).items()}
    wk = {t: W ** (3 - 2 * sum(t)) for t in TAUS}
    tmp = dT_op({t: wk[t] * sV * a[t] for t in TAUS}); dn_c = {t: sV * tmp[t] / wk[t] for t in TAUS}
    gx, gw = np.polynomial.legendre.leggauss(8)
    def interp(f, xs):
        cf = np.fft.fft(f) / M; return np.real_if_close(sum(cf[j] * np.exp(1j * kk[j] * xs) for j in range(M) if abs(kk[j]) < 2 * np.pi * 120 / Lx))
    res = {'up': [], 'down': []}; hs = (1 / 8, 1 / 16, 1 / 32)
    for h in hs:
        n = int(round(Lx / h)); xv = np.arange(n) * h; Nv = Nf(xv)
        def deRham(fun_vals_at):   # fun_vals_at(t, xs) -> values; returns cochain (n*8) at y = 0 cells
            out = np.zeros(8 * n, complex)
            for t in TAUS:
                fy = (np.exp(1j * q * h) - 1) / (1j * q) if t[1] else 1.0; fz = h if t[2] else 1.0
                if t[0]:
                    xs = xv[:, None] + h * (gx[None, :] + 1) / 2; vals = fun_vals_at(t, xs.ravel()).reshape(n, 8); fxv = (vals * gw[None, :]).sum(1) * h / 2
                else:
                    fxv = fun_vals_at(t, xv)
                out[np.arange(n) * 8 + TI[t]] = fxv * fy * fz
            return out
        ca = deRham(lambda t, xs: af[t](xs))
        inc = incidence_block(n); r = cell_rates_1d(Nv, 'G'); kdeg = DEG[np.arange(8 * n) % 8]; wl = (h / r) ** (3 - 2 * kdeg); sVl = np.sqrt(r)
        ph_ = np.where(inc['K'] == 1, np.exp(1j * q * h) - 1, np.where(inc['K'] == 2, 0.0, 1.0))
        Dm = np.zeros((8 * n, 8 * n), complex); np.add.at(Dm, (inc['U'], inc['Lo']), inc['C'] * ph_)
        up_l = sVl * (Dm @ (sVl * ca)); dn_l = sVl * (Dm.conj().T @ (wl * sVl * ca)) / wl
        for lab, lat, cont in (('up', up_l, up_c), ('down', dn_l, dn_c)):
            cc = deRham(lambda t, xs, cont=cont: interp(cont[t], xs)); scale = h ** kdeg.astype(float)
            res[lab].append(float(np.abs((lat - cc) / scale).max()))
    order = {k_: float(np.polyfit(np.log(hs), np.log(v), 1)[0]) for k_, v in res.items()}
    return dict(err=res, order=order)


# ---------------- checks ----------------
def checks():
    out = {}; rng = np.random.default_rng(90)
    TR8 = F.transverse(8); e1 = {}
    for rule in ('G', 'A', 'O'):
        for m in (0.0, 0.5):
            for Nu in (1.0, 1.1):
                inc = incidence_block(8); w, ms = block_parts(8, np.full(8, Nu), m, rule, inc)
                num = np.sort([e for (ky, kz), c in TR8 for _ in range(c) for e in np.linalg.eigvalsh(assemble(8, inc, w, ms, ky, kz))])
                om = omega(F.kgrid(8), Nu, m).ravel(); ref = np.sort(np.concatenate([om] * 4 + [-om] * 4))
                e1[f'{rule}_m{m:g}_N{Nu:g}'] = float(np.abs(num - ref).max())
    out['E1'] = e1; print('E1', max(e1.values()), flush=True)
    L = 6; X = np.indices((L, L, L)); Nflat = np.ones((L, L, L))
    Ncur = 1 + 0.08 * np.cos(2 * np.pi * X[0] / L) * np.cos(2 * np.pi * X[1] / L) + 0.05 * np.sin(2 * np.pi * X[2] / L)
    H, D, r, cl = full3(Nflat, 0.0, 'G', parts=True)
    lap = np.zeros_like(D); idx = {c: a for a, c in enumerate(cl)}
    for a, (nv, t) in enumerate(cl):
        lap[a, a] += 6
        for i in range(3):
            for sh in (1, -1):
                nn = tuple((nv[b] + (sh if b == i else 0)) % L for b in range(3)); lap[a, idx[(nn, t)]] -= 1
    Hc, Dc, rc, _ = full3(Ncur, 0.0, 'G', parts=True); deg = np.array([sum(t) for _, t in cl])
    w = rc ** (2 * deg - 3); Dt = np.sqrt(w)[:, None] * Dc / np.sqrt(w)[None, :]; Dh = Dt + Dt.T; Dsq = Dh @ Dh
    off = max(np.abs(Dsq[np.ix_(deg == a, deg == b)]).max() for a in range(4) for b in range(4) if a != b)
    G = np.diag((-1.0) ** deg)
    out['E2'] = dict(d2_flat=float(np.abs(D @ D).max()), square_flat=float(np.abs((D + D.T) @ (D + D.T) - lap).max()),
                     dt2_curved=float(np.abs(Dt @ Dt).max()), D2_offdegree_curved=float(off), herm=float(np.abs(Hc - Hc.T).max()),
                     gamma_anticomm=float(np.abs(G @ Hc + Hc @ G).max()))
    psi = np.zeros(len(cl)); sel = deg == 0; psi[sel] = np.array([Ncur[nv] ** -2.0 for nv, t in cl if sum(t) == 0])
    out['E3'] = float(np.abs(Hc @ psi).max() / np.abs(psi).max())
    ev = np.linalg.eigvalsh(Hc); tol = 1e-10 * np.abs(ev).max(); nz = np.abs(ev) < tol
    out['R7'] = dict(nullity=int(nz.sum()), gap=float(np.abs(ev[~nz]).min()), tol=float(tol), largest_null=float(np.abs(ev[nz]).max()))
    print('E2', out['E2'], 'E3', out['E3'], 'R7', out['R7'], flush=True)
    out['E4'] = continuum_check(); print('E4', out['E4'], flush=True)
    return out


# ---------------- scan ----------------
def task(args):
    rule, m, L, j = args; t0 = time.process_time(); TR = F.transverse(L); inc = incidence_block(L)
    c = np.cos(2 * np.pi * j * np.arange(L) / L); sd = (c ** 2).sum() * L * L; E0 = Esea(np.ones(L), m, TR, rule, inc); v = []
    for e in EPS: v.append((Esea(1 + e * c, m, TR, rule, inc) + Esea(1 - e * c, m, TR, rule, inc) - 2 * E0) / e ** 2 / sd)
    return dict(rule=rule, m=m, L=L, j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi_ren=(4 * v[0] - v[1]) / 3 - eps2(L, m), cpu=time.process_time() - t0)


def ests(rows):
    rows = sorted(rows, key=lambda r: r['j']); kh = np.array([r['khat2'] for r in rows[:3]]); P = np.array([r['Pi_ren'] for r in rows[:3]])
    c = np.polyfit(kh, P, 2); b = np.linalg.lstsq(np.vstack([kh, kh ** 2]).T, P, rcond=None)[0]
    c24 = np.polyfit(np.array([r['khat2'] for r in rows[1:4]]), np.array([r['Pi_ren'] for r in rows[1:4]]), 2)
    return dict(fit3=float(c[1]), a=float(c[2]), slope1=float(P[0] / kh[0]), fit0=float(b[0]), kh1=float(kh[0]), fit3_j234=float(c24[1]))


def main():
    T0 = time.time(); c0 = time.process_time()
    res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), KS=KS)
    save = lambda: (OUT / 'EX-GC90_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    res['checks'] = checks(); save()
    jobs = []
    for rule, masses in (('G', (0.0, 0.2, 0.5)), ('A', (0.2, 0.5)), ('O', (0.2, 0.5))):
        for m in masses:
            for L in (24, 32):
                js = range(1, 17) if (rule == 'G' and L == 32 and m > 0) else range(1, 5)
                jobs += [(rule, m, L, j) for j in js]
    for rule in ('G', 'O'):
        for m in (0.2, 0.5): jobs += [(rule, m, 16, j) for j in range(1, 5)]
    jobs.sort(key=lambda a: -a[2]); rows = []; child = 0.0; stopped = False
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(task, jobs):
            rows.append(r); child += r['cpu']
            if len(rows) % 20 == 0: print(f'{len(rows)}/{len(jobs)} cpu {child + time.process_time() - c0:.0f}s wall {time.time() - T0:.0f}s', flush=True); res['rows'] = rows; save()
            if child + time.process_time() - c0 > CPU_STOP: stopped = True; pool.terminate(); break
    res['rows'] = rows; res['stopped_at_cap'] = stopped; save()
    if stopped: print('STOPPED at CPU cap'); return
    # E6: exact route 2 vs route 1, L = 16
    TR16 = F.transverse(16); e6 = {}
    for rule in ('G', 'O'):
        for m in (0.2, 0.5):
            pp = [Pi_pert(16, j, m, TR16, rule) - eps2(16, m) for j in range(1, 5)]
            fd = [r['Pi_ren'] for r in sorted([r for r in rows if r['rule'] == rule and r['m'] == m and r['L'] == 16], key=lambda r: r['j'])]
            e6[f'{rule}_m{m:g}'] = dict(pert=pp, fd=fd, maxabs=max(abs(a - b) for a, b in zip(pp, fd)))
    res['E6'] = e6; print('E6', {k: v['maxabs'] for k, v in e6.items()}, flush=True); save()
    # E5: block vs full 3D (L = 6, axial j = 1), all rules; E5b: face-diagonal mode, full 3D finite amplitude vs exact perturbation
    L = 6; X = np.indices((L, L, L)); e5 = {}
    cax = np.cos(2 * np.pi * np.arange(L) / L); sd1 = (cax ** 2).sum() * L * L; TR6 = F.transverse(L)
    for m in (0.2, 0.5):
        for rule in ('G', 'A', 'O'):
            E0b = Esea(np.ones(L), m, TR6, rule); E0f = sea_full(np.ones((L, L, L)), m, rule); vb, vf = [], []
            for e in EPS:
                vb.append((Esea(1 + e * cax, m, TR6, rule) + Esea(1 - e * cax, m, TR6, rule) - 2 * E0b) / e ** 2 / sd1)
                c3 = np.broadcast_to(cax[:, None, None], (L, L, L))
                vf.append((sea_full(1 + e * c3, m, rule) + sea_full(1 - e * c3, m, rule) - 2 * E0f) / e ** 2 / sd1)
            pb = (4 * vb[0] - vb[1]) / 3 - eps2(L, m); pf = (4 * vf[0] - vf[1]) / 3 - eps2(L, m)
            e5[f'{rule}_m{m:g}'] = dict(block=pb, full3d=pf, absdiff=abs(pb - pf))
        cd = np.cos(2 * np.pi * (X[0] + X[1]) / L); sdd = (cd ** 2).sum(); E0f = sea_full(np.ones((L, L, L)), m, 'G'); vf = []
        for e in EPS: vf.append((sea_full(1 + e * cd, m, 'G') + sea_full(1 - e * cd, m, 'G') - 2 * E0f) / e ** 2 / sdd)
        pf = (4 * vf[0] - vf[1]) / 3 - eps2(L, m); pp = Pi_pert_full(L, cd, m, 'G') / sdd - eps2(L, m)
        e5[f'diag_G_m{m:g}'] = dict(fd_full=pf, pert_full=pp, absdiff=abs(pf - pp), khat2=2 * 4 * np.sin(np.pi / L) ** 2)
    res['E5'] = e5; print('E5', {k: v['absdiff'] for k, v in e5.items()}, flush=True); save()
    # summaries
    st = {}
    for r in rows: st.setdefault(f"{r['rule']}_m{r['m']:g}_L{r['L']}", []).append(r)
    summ = {}
    for rule, masses in (('G', (0.0, 0.2, 0.5)), ('A', (0.2, 0.5)), ('O', (0.2, 0.5))):
        for m in masses:
            E = {L: ests(st[f'{rule}_m{m:g}_L{L}']) for L in (24, 32)}
            err = 0.0 if m == 0 else max([e5[f'{rr}_m{m:g}']['absdiff'] for rr in ('G', 'A', 'O')] + [e5[f'diag_G_m{m:g}']['absdiff']] + [e6[f'{rr}_m{m:g}']['maxabs'] for rr in ('G', 'O')])
            dk = err / E[32]['kh1']; d = dict(KDK32=E[32]['fit3'], est={str(L): E[L] for L in E}, comp_err=err,
                                             E7=E[32]['a'] / abs(eps2(32, m)), E8=abs(E[32]['fit3'] - E[24]['fit3']) / abs(E[32]['fit3']))
            for lab, f in (('full', 1.0), ('half', 0.5)):
                vals = [3 * KS[L] + f * E[L][k] for L in (24, 32) for k in ('fit3', 'slope1', 'fit0')]; lo, hi = min(vals) - f * dk, max(vals) + f * dk
                d[f'K_{lab}'] = [lo, hi]; d[f'cls_{lab}'] = 'positive' if lo > 0 else ('negative (instability)' if hi < 0 else 'unresolved')
                d[f'G_{lab}'] = 1 / (4 * np.pi * (3 * KS[32] + f * E[32]['fit3'])) if lo > 0 else None
            kd = [3 * KS[L] * 0 + E[L][k] for L in (24, 32) for k in ('fit3', 'slope1', 'fit0')]
            d['KDK_interval'] = [min(kd) - dk, max(kd) + dk]
            rows32 = sorted(st[f'{rule}_m{m:g}_L32'], key=lambda r: r['j'])
            sc = {r['j']: F.scalar_axis(32, r['j']) for r in rows32}
            d['total_axial_full'] = [3 * sc[r['j']] + r['Pi_ren'] for r in rows32]; d['total_axial_half'] = [3 * sc[r['j']] + 0.5 * r['Pi_ren'] for r in rows32]
            d['fermion_axial'] = [r['Pi_ren'] for r in rows32]
            summ[f'{rule}_m{m:g}'] = d
    res['summary'] = summ; res['cpu_s'] = child + time.process_time() - c0; res['wall_s'] = time.time() - T0; save()
    print(json.dumps({k: (v['KDK32'], v['K_full'], v['cls_full'], v['K_half'], v['cls_half'], min(v['total_axial_full']), v['E7'], v['E8']) for k, v in summ.items()}, indent=1, default=float))
    print('cpu', res['cpu_s'])


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'checks': print(json.dumps(checks(), indent=1, default=float))
    else: main()
