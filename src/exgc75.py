"""EX-GC75 (exploratory): the EX-GC26 B = 1 Skyrme knot in the 51-74 lapse-plus-shift lattice.

Metric ds^2 = -N^2 dt^2 + N^-2 (dx + beta dt)^2. Weights: quadratic kinetic N^-4, quartic kinetic N^-2, quadratic gradient 1,
quartic gradient N^2; D_t phi = phi_t - beta.grad phi (coupling -beta.P). Lapse: 51's slowness f = -1/(2N^2),
f_t = N g, g_t = N (op(N, f)/h^2 - kappa q). Shift (site version of PN2): B_t = N gB, gB_t = N (op(N, B)/h^2 - lam kappa N^2 P).
Plan: spec/EX-GC75_plan.md. Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not
Chain Theory.

  python src/exgc75.py checks | K1 | K2rest | K2move | K2ctrl | K3pilot
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import ctypes, hashlib, json, platform, subprocess, sys, time
try:
    import resource  # noqa: F401  (Unix only)
except ImportError:      # Windows: stub, as in exgc26e1, so the inherited exgc26b2 import works
    import types
    sys.modules['resource'] = types.ModuleType('resource')
from pathlib import Path
import numpy as np
import scipy
from scipy.fft import dstn, idstn
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc26a_skyrmion as ref
import exgc26a2_qualify as a2
import exgc26b_mass as bm
import exgc26b2 as b2
import exgc26e1 as e1

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC75'
RAW = ROOT / 'local_raw/EX-GC75'
NORM = ref.NORM
L_M = 7.0                 # matter half-width (26E1)
L_F = 12.0                # field half-width
GN = 0.01; KAPPA = 4 * np.pi * GN; LAM = 4.0
PTR = a2.PTR; LIB = None


def save(tag, r):
    OUT.mkdir(parents=True, exist_ok=True); r['_meta'] = dict(platform=platform.platform(), python=platform.python_version(),
                                                              numpy=np.__version__, scipy=scipy.__version__)
    p = OUT / (tag + '.json'); q = p.with_suffix('.tmp'); q.write_text(json.dumps(r, indent=1, allow_nan=False) + '\n'); q.replace(p)


def load():
    global LIB
    RAW.mkdir(parents=True, exist_ok=True)
    src = Path(__file__).with_name('exgc75_stencil.cpp')
    if os.name == 'nt':   # PI's PC: MSVC (run from an "x64 Native Tools Command Prompt"), as for 26D-26F
        so = RAW / 'stencil75.dll'
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(['cl', '/nologo', '/O2', '/std:c++17', '/LD', '/EHsc', str(src), f'/Fe:{so}', f'/Fo:{RAW}\\'], check=True, cwd=RAW)
    else:
        so = RAW / 'stencil75.so'
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            tmp = so.with_name(f'stencil75-{os.getpid()}.so')
            subprocess.run(['c++', '-O3', '-march=native', '-shared', '-fPIC', '-std=c++17', str(src), '-o', str(tmp)], check=True)
            tmp.replace(so)
    LIB = ctypes.CDLL(str(so))
    LIB.accel75.argtypes = [ctypes.c_int, ctypes.c_double] + [PTR] * 10
    LIB.dens75.argtypes = [ctypes.c_int, ctypes.c_double] + [PTR] * 7
    LIB.accel75.restype = LIB.dens75.restype = None


cv = e1.cvec
C = np.ascontiguousarray


def weights(N, Nd=None):
    A2, A4, B4 = N ** -4, N ** -2, N ** 2
    if Nd is None:
        return A2, A4, B4
    return A2, A4, B4, -4 * N ** -5 * Nd, -2 * N ** -3 * Nd


def accel(G, p, v, N, Nd, be, bed):
    A2, A4, B4, A2d, A4d = weights(N, Nd); z = np.empty_like(cv(p))
    LIB.accel75(G.n, G.h, cv(p), cv(v), C(A2), C(A4), C(B4), C(A2d), C(A4d), cv(be), cv(bed), z)
    return np.moveaxis(z, -1, 0)


def dens(G, p, v, N=None, be=None):
    N = np.ones(p.shape[1:]) if N is None else N; be = np.zeros((3,) + p.shape[1:]) if be is None else be
    A2, A4, B4 = weights(N); out = np.empty(p.shape[1:] + (11,))
    LIB.dens75(G.n, G.h, cv(p), cv(v), C(A2), C(A4), C(B4), cv(be), out)
    o = np.moveaxis(out, -1, 0)
    return dict(H=o[0], P=o[1:4], q=o[4], e2=o[5], e4=o[6], k2=o[7], k4=o[8], Hs=o[9])


def totals(G, d):
    f = G.h ** 3 / NORM
    t = {k: float(d[k].sum() * f) for k in ('H', 'q', 'e2', 'e4', 'k2', 'k4', 'Hs')}
    t['P'] = (d['P'].sum((1, 2, 3)) * f).tolist(); return t


# ---------------------------------------------------------------- rest states
def restpath(h):
    return RAW / f'rest_B1_h{h:g}_L{L_M:g}.npy'


def rest(h):
    G = ref.Grid(h, L_M)
    if restpath(h).exists():
        return G, np.load(restpath(h)), json.loads((OUT / f'rest_h{h:g}.json').read_text())
    e1.load(); e1.H = h
    p = G.hedgehog(ref.PROF); a2.evaluate = lambda G_, q, mode=0: e1.evaluate(G_, q)
    p, info = a2.optimize(G, p, 0, 300); np.save(restpath(h), p)
    info.update(h=h, L=L_M, sha256=hashlib.sha256(restpath(h).read_bytes()).hexdigest()); save(f'rest_h{h:g}', info)
    return G, p, info


def boost(G, p, u, x0=0.):
    return bm.init_boost(G, p, u, np.array([1., 0., 0.]), t=(x0 / u if u else 0.))


# ---------------------------------------------------------------- checks
def checks():
    load(); e1.load(); res = {}
    G, p, info = rest(0.2)
    ref26 = json.loads((ROOT / 'results/EX-GC26E1/static_B1.json').read_text())
    res['C3_h0.2'] = dict(E2=info['E2'], E4=info['E4'], E=info['E'], dE2=info['E2'] - ref26['E2'], dE4=info['E4'] - ref26['E4'])
    q, v = boost(G, p, 0.2)
    one = np.ones(p.shape[1:]); z1 = np.zeros_like(one); z3 = np.zeros((3,) + one.shape)
    a_new = accel(G, q, v, one, z1, z3, z3); a_old = e1.accel(G, q, v, one, z1)
    e_old, _ = e1.evaluate(G, p); d = totals(G, dens(G, p, np.zeros_like(p)))
    Hd_old, P_old, _, _ = e1.fields(G, q, v, one); dn = dens(G, q, v)
    res['C1'] = dict(accel_maxdiff=float(abs(a_new - a_old).max()), accel_max=float(abs(a_old).max()),
                     E2_diff=d['e2'] - float(e_old[0]), E4_diff=d['e4'] - float(e_old[1]),
                     H_diff=float(abs(dn['H'] - Hd_old).max()), P_diff=float(abs(dn['P'] - P_old).max()))
    # C2: q_i = dH/dN_i at fixed canonical momentum, by finite difference at 5 sites (boosted state, beta = 0)
    rng = np.random.default_rng(75); core = np.argwhere(G.r < 1.5); sites = core[rng.choice(len(core), 5, replace=False)]
    Mbar = kinetic_metric(G, q); rows = []
    for s in sites:
        s = tuple(s); qs = float(dn['q'][s]); fd = []
        for eps in (1e-5, -1e-5):
            N = one.copy(); N[s] += eps; A2, A4, _ = weights(N)
            M0 = Mbar(s, 1., 1.); M1 = Mbar(s, A2[s], A4[s]); v2 = v.copy(); v2[:, s[0], s[1], s[2]] = np.linalg.solve(M1, M0 @ v[:, s[0], s[1], s[2]])
            fd.append(float(dens(G, q, v2, N)['H'].sum()))
        rows.append(dict(site=list(map(int, s)), q=qs, fd=(fd[0] - fd[1]) / 2e-5, rel=abs((fd[0] - fd[1]) / 2e-5 - qs) / abs(qs)))
    res['C2'] = rows
    # C4: frozen-field consistency. H = uMu + U - beta.P exactly (dens 'Hs' = -sMs + 2... term check) and energy conservation
    res['C4'] = frozen_energy(G, q, v)
    save('checks', res); print(json.dumps({k: res[k] for k in ('C1', 'C3_h0.2')}, indent=1)); print('C2', [round(r['rel'], 9) for r in rows]); print('C4', res['C4'])
    return res


def kinetic_metric(G, p):
    """Per-site 4x4 kinetic metric (A2 sum w I + A4 sum w (tr I - d d^T)) by NumPy orientation sums (check only)."""
    import itertools
    parts = []
    for s in itertools.product((-1, 1), repeat=3):
        m, d, D = b2.orient(G, p, s); parts.append((m, d))
    def M(site, A2, A4):
        out = np.zeros((4, 4))
        for m, d in parts:
            if not m[site]:
                continue
            dd = [x[(slice(None),) + site] for x in d]; tr = sum(x @ x for x in dd)
            out += ((A2 + A4 * tr) * np.eye(4) - A4 * sum(np.outer(x, x) for x in dd)) / 8
        return out
    return M


def frozen_energy(G, p, v, T=2.0):
    """C4: total energy with static non-uniform N and beta (frozen) must be conserved."""
    X = np.array(G.X); r = np.sqrt(((X - np.array([1.5, 1., 0.])[:, None, None, None]) ** 2).sum(0))
    N = 1 - 0.02 * np.exp(-r ** 2 / 8); be = np.stack([0.01 * np.exp(-r ** 2 / 8), 0.005 * np.exp(-r ** 2 / 8), 0 * r])
    z1 = np.zeros_like(N); z3 = np.zeros_like(be); dt = 0.05 * G.h; E = []
    st = (p, v)
    for k in range(int(round(T / dt)) + 1):
        if k % 20 == 0:
            E.append(float(dens(G, st[0], st[1], N, be)['H'].sum() * G.h ** 3 / NORM))
        st = rk4_matter(G, st[0], st[1], dt, lambda q, w: accel(G, q, w, N, z1, be, z3))
    E = np.array(E); return dict(E0=E[0], max_rel_drift=float(abs(E - E[0]).max() / abs(E[0])))


def rk4_matter(G, p, v, dt, a):
    k1p = v; k1v = a(p, v)
    k2p = v + dt * k1v / 2; k2v = a(G.fix(p + dt * k1p / 2), k2p)
    k3p = v + dt * k2v / 2; k3v = a(G.fix(p + dt * k2p / 2), k3p)
    k4p = v + dt * k3v; k4v = a(G.fix(p + dt * k3p), k4p)
    q = G.fix(p + dt * (k1p + 2 * k2p + 2 * k3p + k4p) / 6)
    return q, ref.tangent(q, v + dt * (k1v + 2 * k2v + 2 * k3v + k4v) / 6) * G.inner


# ---------------------------------------------------------------- K1
def K1():
    load(); res = {}
    for h in (0.2, 0.15):
        G, p, info = rest(h); r0 = totals(G, dens(G, p, np.zeros_like(p))); E = r0['H']
        row = dict(h=h, rest=r0, E=E, Q_over_E=r0['q'] / E, twoE4_over_E=2 * r0['e4'] / E, Pi=(r0['e4'] - r0['e2']) / E, boost={})
        for u in (0.1, 0.2, 0.3):
            q, v = boost(G, p, u); t = totals(G, dens(G, q, v)); g = 1 / np.sqrt(1 - u * u); J = t['P'][0]
            Qf = 4 * t['k2'] + 2 * t['k4'] + 2 * t['e4']
            eta = J * (1 + u * u) / (t['q'] * u)
            row['boost'][str(u)] = dict(u=u, **t, H_over_gE=t['H'] / (g * E), J_over_guE=J / (g * u * E), Q_over_gE=t['q'] / (g * E),
                                        Q_formula=Qf, eta=eta, lam_star=4 / eta)
            print('K1 h %.2f u %.1f H/gE %.5f J/guE %.5f Q/gE %.5f eta %.5f lam* %.4f' % (h, u, t['H'] / (g * E), J / (g * u * E), t['q'] / (g * E), eta, 4 / eta), flush=True)
        print('K1 h %.2f rest Q/E %.5f 2E4/E %.5f Pi %.5f' % (h, row['Q_over_E'], row['twoE4_over_E'], row['Pi']), flush=True)
        res[f'h{h:g}'] = row
    save('K1', res); return res


# ---------------------------------------------------------------- fields on a larger box
class Fields:
    def __init__(self, G, LF=L_F, centre=(0, 0, 0)):
        self.h = G.h; self.nf = int(round(2 * LF / G.h)) + 1; off = (self.nf - G.n) // 2
        self.sl = tuple(slice(off + c, off + c + G.n) for c in centre)
        ax = (np.arange(self.nf) - (self.nf - 1) / 2) * G.h; self.X = np.meshgrid(ax, ax, ax, indexing='ij')

    def embed(self, a):
        out = np.zeros(a.shape[:-3] + (self.nf,) * 3); out[(Ellipsis,) + self.sl] = a; return out

    def crop(self, a):
        return a[(Ellipsis,) + self.sl]


def op(N, f):
    I = (slice(1, -1),) * 3; Nx = N[I]; fx = f[I]; out = np.zeros_like(fx)
    for ax in range(3):
        for d in (-1, 1):
            sl = [slice(1, -1)] * 3; sl[ax] = slice(1 + d, N.shape[ax] - 1 + d); sl = tuple(sl)
            out += Nx * N[sl] * (f[sl] - fx)
    return out


def poisson(rhs, h, V):
    """((1 - V^2) dxx + dyy + dzz) u = rhs, zero walls, DST-I on the interior."""
    I = (slice(1, -1),) * 3; m = rhs.shape[0] - 2; k = np.pi * np.arange(1, m + 1) / (m + 1); lam1 = (2 * np.cos(k) - 2) / h ** 2
    L = (1 - V * V) * lam1[:, None, None] + lam1[None, :, None] + lam1[None, None, :]
    u = np.zeros_like(rhs); u[I] = idstn(dstn(rhs[I], type=1) / L, type=1); return u


def sources(G, p, v, N, be):
    d = dens(G, p, v, N, be); return d['q'] / NORM, N ** 2 * d['P'] / NORM, d


def initial_fields(G, F, p, v, V, kappa, lam):
    q, j, _ = sources(G, p, v, np.ones(p.shape[1:]), np.zeros((3,) + p.shape[1:]))
    phi = poisson(F.embed(kappa * q), G.h, V); f = -0.5 + phi; N = np.sqrt(-0.5 / f)
    B = np.stack([poisson(F.embed(lam * kappa * j[a]), G.h, V) for a in range(3)])
    g = np.zeros_like(f); g[1:-1] = -V * (f[2:] - f[:-2]) / (2 * G.h) / N[1:-1]
    gB = np.zeros_like(B); gB[:, 1:-1] = -V * (B[:, 2:] - B[:, :-2]) / (2 * G.h) / N[1:-1]
    return f, g, B, gB


def faces0(a):
    for ax in range(a.ndim - 3, a.ndim):
        sl = [slice(None)] * a.ndim; sl[ax] = 0; a[tuple(sl)] = 0; sl[ax] = -1; a[tuple(sl)] = 0
    return a


def rhs(G, F, st, kappa, lam):
    p, v, f, g, B, gB = st; I = (slice(1, -1),) * 3; h2 = G.h ** 2
    N = np.sqrt(-0.5 / f); Nm = F.crop(N); Ndm = F.crop(N ** 4 * g); be = F.crop(B); bed = F.crop(N * gB)
    a = accel(G, p, v, Nm, Ndm, be, bed)
    if kappa == 0:
        z = np.zeros_like(f); return v, a, z, z, np.zeros_like(B), np.zeros_like(B)
    q, j, _ = sources(G, p, v, Nm, be); Q = F.embed(q); Jf = F.embed(j)
    df = faces0(N * g); dg = np.zeros_like(g); dg[I] = N[I] * (op(N, f) / h2 - kappa * Q[I])
    dB = faces0(N * gB); dgB = np.zeros_like(gB)
    for c in range(3):
        dgB[c][I] = N[I] * (op(N, B[c]) / h2 - lam * kappa * Jf[c][I])
    return v, a, df, dg, dB, dgB


def step(G, F, st, dt, kappa, lam):
    def add(s, k, c):
        out = [x + c * y for x, y in zip(s, k)]; out[0] = G.fix(out[0]); return out
    k1 = rhs(G, F, st, kappa, lam); k2 = rhs(G, F, add(st, k1, dt / 2), kappa, lam)
    k3 = rhs(G, F, add(st, k2, dt / 2), kappa, lam); k4 = rhs(G, F, add(st, k3, dt), kappa, lam)
    new = [x + dt / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(st, k1, k2, k3, k4)]
    new[0] = G.fix(new[0]); new[1] = ref.tangent(new[0], new[1]) * G.inner; return new


def measure(G, F, st, t):
    p, v, f, g, B, gB = st; N = np.sqrt(-0.5 / f); d = dens(G, p, v, F.crop(N), F.crop(B)); fac = G.h ** 3 / NORM; Hd = d['H']
    X = G.X; m = dict(t=t, H=float(Hd.sum() * fac), P=(d['P'].sum((1, 2, 3)) * fac).tolist(), Q=float(d['q'].sum() * fac),
                      centroid=[float((Hd * x).sum() / Hd.sum()) for x in X], Nmin=float(N.min()))
    return m


def profile(F, st, axis_dirs=((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, 1))):
    p, v, f, g, B, gB = st; N = np.sqrt(-0.5 / f); c = (F.nf - 1) // 2; out = {}
    for dvec in axis_dirs:
        idx = [c + int(dd) * np.arange(0, c) for dd in dvec]
        r = np.arange(0, c) * F.h
        out[str(dvec)] = dict(r=r.tolist(), one_minus_N=(1 - N[idx[0], idx[1], idx[2]]).tolist(), Bx=B[0][idx[0], idx[1], idx[2]].tolist())
    return out


def run(tag, u, kappa, T, x0=0., init='static', every=0.1):
    load(); t0 = time.process_time(); G, p, info = rest(0.2); F = Fields(G)
    q, v = boost(G, p, u, x0) if u else (p.copy(), np.zeros_like(p))
    if init == 'static' and kappa:
        f, g, B, gB = initial_fields(G, F, q, v, u, kappa, LAM)
    else:
        f = -0.5 * np.ones((F.nf,) * 3); g = np.zeros_like(f); B = np.zeros((3,) + f.shape); gB = np.zeros_like(B)
    st = [q, v, f, g, B, gB]; dt = 0.05 * G.h; steps = int(round(T / dt)); ev = int(round(every / dt)); rows = [measure(G, F, st, 0.)]
    prof0 = profile(F, st); tw = time.time()
    for k in range(1, steps + 1):
        st = step(G, F, st, dt, kappa, LAM)
        if k % ev == 0:
            rows.append(measure(G, F, st, k * dt))
            if k % (10 * ev) == 0:
                print(tag, 't %.2f H %.6f cx %.5f Nmin %.5f wall %.0fs' % (k * dt, rows[-1]['H'], rows[-1]['centroid'][0], rows[-1]['Nmin'], time.time() - tw), flush=True)
    res = dict(tag=tag, u=u, kappa=kappa, lam=LAM, T=T, dt=dt, x0=x0, init=init, L_M=L_M, L_F=L_F, rows=rows, profile0=prof0,
               profile_end=profile(F, st), cpu_s=time.process_time() - t0, wall_s=time.time() - tw)
    save(tag, res); return res


def pilot(T=0.1):
    """K3 timing pilot: two knots at separation 9.2 across the motion (y), fields on."""
    load(); G1, p1, _ = rest(0.2); d = 9.2; LM = d / 2 + 7; out = {}
    G = ref.Grid(0.2, LM); F = Fields(G, LF=LM + 4)
    for u in (0.0, 0.2):
        ps = []; vs = []
        for yc in (-d / 2, d / 2):
            q, v = boost(G1, p1, u) if u else (p1, np.zeros_like(p1)); ps.append((q, v, yc))
        # product ansatz on the big grid: place each knot by shifting the small-grid arrays (exact lattice offsets)
        P = G.vacuum(); Vv = np.zeros_like(P); off = (G.n - G1.n) // 2; sh = int(round(d / 2 / G.h))
        for q, v, yc in ps:
            s = (slice(None), slice(off, off + G1.n), slice(off + int(np.sign(yc)) * sh, off + int(np.sign(yc)) * sh + G1.n), slice(off, off + G1.n))
            Pk = G.vacuum(); Pk[s] = q; Vk = np.zeros_like(P); Vk[s] = v
            P, Vv = quat_product(P, Pk), Vv + Vk
        P = G.fix(P); Vv = ref.tangent(P, Vv) * G.inner
        f, g, B, gB = initial_fields(G, F, P, Vv, u, KAPPA, LAM); st = [P, Vv, f, g, B, gB]; dt = 0.01; steps = int(round(T / dt))
        tw = time.time(); c0 = time.process_time()
        for _ in range(steps):
            st = step(G, F, st, dt, KAPPA, LAM)
        out[str(u)] = dict(u=u, steps=steps, n_matter=G.n, n_field=F.nf, wall_s=time.time() - tw, cpu_s=time.process_time() - c0,
                           cpu_per_time_unit=(time.process_time() - c0) / T)
        print('pilot u %.1f n %d nf %d cpu/unit %.0f s' % (u, G.n, F.nf, out[str(u)]['cpu_per_time_unit']), flush=True)
    save('K3pilot', out); return out


def quat_product(a, b):
    """Product ansatz U = U1 U2 for unit quaternions (phi0, phi1..3)."""
    a0, av = a[0], a[1:]; b0, bv = b[0], b[1:]
    c0 = a0 * b0 - (av * bv).sum(0); cv_ = a0 * bv + b0 * av + np.cross(av, bv, axis=0)
    return np.concatenate([c0[None], cv_])


if __name__ == '__main__':
    job = sys.argv[1]
    if job == 'checks':
        checks()
    elif job == 'K1':
        K1()
    elif job == 'K2rest':
        run('K2rest', 0.0, KAPPA, float(sys.argv[2]) if len(sys.argv) > 2 else 12.0, init='zero')
    elif job == 'K2move':
        run('K2move', 0.2, KAPPA, 8.0, x0=-0.8)
    elif job == 'K2ctrl':
        run('K2ctrl', 0.2, 0.0, 8.0, x0=-0.8)
    elif job == 'K3pilot':
        pilot()
