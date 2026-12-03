"""EX-GC95: two bound Skyrme knots attracting through the counted Dirac-Kahler vacuum (plan spec/EX-GC95_plan.md,
Revision 1 overrides). Static rest knots (75's), lapse only; the DK vacuum on the knot lattice (a = h) as its quadratic
response kernel; free-space Green function; t = 0 force with 78's identical-matter fields-on/off control.
The Skyrme knot is a reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc95.py calibrate      # Stage 1: kernel, Green function, charges, forecasts, checks (frozen record)
  python src/exgc95.py measure        # Stage 2: floor, baselines, pairs (reads the frozen record)
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import hashlib, json, math, platform, sys, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
from scipy.special import ive
from scipy.fft import rfftn, irfftn
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc26a_skyrmion as ref

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC95'; RAW = ROOT / 'local_raw/EX-GC95'; P94 = ROOT / 'results/EX-GC94/partial'
OUT.mkdir(parents=True, exist_ok=True); RAW.mkdir(parents=True, exist_ok=True)
CAL = OUT / 'EX-GC95_calibration.json'
KAP0 = 4 * np.pi * 0.01; K90 = 4.85851; TRUNC = 15; NB = 180; MDG = 512
REST = {0.2: 'local_raw/EX-GC75/rest_B1_h0.2_L7.npy', 0.15: 'local_raw/EX-GC75/rest_B1_h0.15_L7.npy'}
RAYS = {'axis': (0, 1, 0), 'face': (1, 1, 0)}
# pairs: (tag, h, ray, j, kappa factor); knot centres at -+ j*u (grid steps)
PAIRS = [(f'ax{j}', 0.2, 'axis', j, 1.0) for j in (15, 20, 25, 30, 40, 50)] + \
        [(f'fa{j}', 0.2, 'face', j, 1.0) for j in (15, 20, 28)] + \
        [(f'ax{j}_half', 0.2, 'axis', j, 0.5) for j in (15, 25, 40)] + [('ax33_h015', 0.15, 'axis', 33, 1.0)]
BASE = [('b_ax15', 'axis', 15, 1.0), ('b_ax15_half', 'axis', 15, 0.5), ('b_ax25', 'axis', 25, 1.0),
        ('b_ax25_half', 'axis', 25, 0.5), ('b_fa15', 'face', 15, 1.0)]
TOL_STRICT, TOL_LOOSE = 1e-12, 1e-10


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


# ------------------------------------------------------------------ Green functions
def ive_safe(n, x):
    x = np.asarray(x, float); out = np.empty_like(x); big = x > 1e8; out[~big] = ive(n, x[~big]); xb = x[big]; mu = 4.0 * n * n
    out[big] = (1 - (mu - 1) / (8 * xb) + (mu - 1) * (mu - 9) / (128 * xb ** 2)) / np.sqrt(2 * np.pi * xb); return out


def bessel_table(nmax=NB, ds=0.02, smin=-30., smax=60.):
    """Infinite-lattice Poisson Green function (-Delta_lat)^-1 at offsets (a, b, c), 0 <= a, b, c <= nmax:
    G = int_0^inf e^{-6t} I_a(2t) I_b(2t) I_c(2t) dt, t = e^s, trapezoid in s, analytic tail beyond e^smax."""
    s = np.arange(smin, smax, ds); t = np.exp(s); w = t * ds; tab = np.array([ive_safe(n, 2 * t) for n in range(nmax + 1)])
    tail = 2 * (4 * np.pi) ** -1.5 * np.exp(-smax / 2); T = np.empty((nmax + 1,) * 3)
    for a in range(nmax + 1):
        T[a] = (tab * (tab[a] * w)) @ tab.T + tail
    return T


def dk_column(L, trunc=TRUNC):
    ah = np.load(P94 / f'kernel_L{L}.npz')['ah']; a = np.real(np.fft.ifftn(ah))
    r = np.arange(-trunc, trunc + 1); col = a[np.ix_(r % L, r % L, r % L)].copy()
    col[trunc, trunc, trunc] -= col.sum()                                    # exact zero mode
    X3 = np.meshgrid(r, r, r, indexing='ij'); K = float(-(sum(x ** 2 for x in X3) * col).sum() / 6)
    return col, K


def remainder(col, K, M=MDG):
    """delta G = FT^-1[1/a_hat - 1/(K lam)] on an M^3 periodic grid (k = 0 term 0: a constant, irrelevant to forces)."""
    t = (col.shape[0] - 1) // 2; emb = np.zeros((M,) * 3); r = np.arange(-t, t + 1) % M; emb[np.ix_(r, r, r)] = col
    ahat = np.real(rfftn(emb)); del emb
    k1 = 2 * np.pi * np.arange(M) / M; s2 = 4 * np.sin(k1 / 2) ** 2; kz = s2[:M // 2 + 1]
    lam = s2[:, None, None] + s2[None, :, None] + kz[None, None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        R = 1 / ahat - 1 / (K * lam)
    R[0, 0, 0] = 0.0; assert np.isfinite(R).all() and (ahat[lam > 0] > 0).all(); del ahat, lam
    g = irfftn(R, s=(M,) * 3); del R
    return np.ascontiguousarray(g[:NB + 1, :NB + 1, :NB + 1])           # octant (delta G is cubic-symmetric)


class Green:
    """G_DK(x) = G_P(x)/K + delta G(x) at integer offsets, |x_i| <= NB."""
    def __init__(self, T, col, K, dG_on=True, M=MDG):
        self.T = T; self.K = K; self.dG = remainder(col, K, M) if dG_on else None; self.M = M; self._cache = {}

    def at(self, ox, oy, oz):
        ox, oy, oz = (np.abs(np.asarray(o)) for o in (ox, oy, oz))
        a = np.maximum(np.maximum(ox, oy), oz); c = np.minimum(np.minimum(ox, oy), oz); b = ox + oy + oz - a - c
        g = self.T[a, b, c] / self.K
        if self.dG is not None: g = g + self.dG[ox, oy, oz]
        return g

    def fft_for(self, n):
        """rfft of G on a (2n)^3 zero-padded grid for linear convolution of n^3 boxes."""
        if n not in self._cache:
            m = 2 * n; o = np.arange(m); o = np.where(o < n, o, o - m); o[n] = 0
            g = self.at(*np.meshgrid(o, o, o, indexing='ij')); g[n, :, :] = g[:, n, :] = g[:, :, n] = 0
            if len(self._cache) >= 2: self._cache.pop(next(iter(self._cache)))
            self._cache[n] = rfftn(g)
        return self._cache[n]

    def conv(self, s):
        n = s.shape[0]; out = irfftn(rfftn(s, s=(2 * n,) * 3) * self.fft_for(n), s=(2 * n,) * 3); return out[:n, :n, :n]


def solve_field(Gr, q0, eps, tol):
    """n = N - 1 on the box: (eps A + diag q0) n = -q0, i.e. n = -(1/eps) G*(q0 (1 + n)); fixed point."""
    n = -Gr.conv(q0) / eps; hist = []
    for it in range(60):
        new = -Gr.conv(q0 * (1 + n)) / eps; r = float(np.abs(new - n).max() / np.abs(new).max()); n = new; hist.append(r)
        if r <= tol: break
    return n, hist


# ------------------------------------------------------------------ knots
def rest_state(h):
    X.load(); G1 = ref.Grid(h, 7.0); p = np.load(ROOT / REST[h])
    want = json.loads((ROOT / f'results/EX-GC75/rest_h{h:g}.json').read_text())['sha256']
    assert hashlib.sha256((ROOT / REST[h]).read_bytes()).hexdigest() == want; return G1, p


def charge(G, p, N=None):
    return X.dens(G, p, np.zeros_like(p), N)['q'] * G.h ** 3 / X.NORM


def box(h, ray, j, single=False):
    """Pair (or lower knot only) product state; centres at -+ j u grid steps; cubic box of half-width j h + 7."""
    G1, p1 = rest_state(h); u = np.array(RAYS[ray]); G = ref.Grid(h, j * h + 7.0); assert G.n == G1.n + 2 * j
    P = G.vacuum()
    for sgn in ((-1,) if single else (-1, 1)):
        Pk = G.vacuum(); s = (slice(None),) + tuple(slice(j + sgn * j * u[i], j + sgn * j * u[i] + G1.n) for i in range(3))
        Pk[s] = p1; P = X.quat_product(P, Pk)
    return G, G.fix(P), G1, p1


def embed(n, q1, corner):
    out = np.zeros((n,) * 3); m = q1.shape[0]; out[tuple(slice(c, c + m) for c in corner)] = q1; return out


# ------------------------------------------------------------------ forecasts
def stencil(E, s):
    """Lower-knot force +dE/dd from E at d + k s, k = -2..2 (five-point)."""
    return (8 * (E[3] - E[1]) - (E[4] - E[0])) / (12 * s)


def forecast(Gr, qk, h, ray, j, eps):
    """E_pred(d + k s) for k = -2..2 by moving the lower knot by -k grid steps along u; returns E list, F_pred, monopole."""
    u = np.array(RAYS[ray]); m = qk.shape[0]; n = m + 2 * j + 4; up = [j + 2 + j * u[i] for i in range(3)]
    phi = Gr.conv(embed(n, qk, up)); E = []
    for k in range(-2, 3):
        lo = [j + 2 - (j + k) * u[i] for i in range(3)]; E.append(float(-(phi[tuple(slice(c, c + m) for c in lo)] * qk).sum() / eps))
    s = h * np.linalg.norm(u); Q = qk.sum()
    Em = [float(-Q * Q * Gr.at(*((2 * j + k) * u)) / eps) for k in range(-2, 3)]
    return E, stencil(E, s), Em, stencil(Em, s)


def periodic_check(qk, h, ray, j, eps, K, Ls=(384, 512, 640)):
    """Poisson part only, independent of the Bessel table: periodic L^3 FFT solves with the |x|^2/(6L^3) image term removed,
    then the remaining L^-5 and L^-7 image terms eliminated by extrapolation over three L."""
    u = np.array(RAYS[ray]); m = qk.shape[0]; r = np.arange(m); XX = np.meshgrid(r, r, r, indexing='ij')
    Q = qk.sum(); mom1 = np.array([(qk * x).sum() for x in XX]); mom2 = sum((qk * x ** 2).sum() for x in XX); Fs = []
    for L in Ls:
        k1 = 2 * np.pi * np.arange(L) / L; s2 = 4 * np.sin(k1 / 2) ** 2
        lam = s2[:, None, None] + s2[None, :, None] + s2[None, None, :L // 2 + 1]; lam[0, 0, 0] = 1.0
        up = np.zeros((L,) * 3); up[:m, :m, :m] = qk; qh = rfftn(up); del up; qh /= lam; qh[0, 0, 0] = 0; del lam
        phi = irfftn(qh, s=(L,) * 3); del qh; E = []
        for k in range(-2, 3):
            sh = -(2 * j + k) * u; idx = tuple((np.arange(m) + sh[i]) % L for i in range(3))
            e = float((phi[np.ix_(*idx)] * qk).sum())
            e -= (2 * Q * mom2 - 2 * (mom1 @ mom1) + Q * Q * float(sh @ sh)) / (6 * L ** 3)
            E.append(-e / (K * eps))
        del phi; Fs.append(stencil(E, h * np.linalg.norm(u)))
    A = np.array([[1, L ** -5, L ** -7] for L in Ls], float); sol = np.linalg.solve(A, np.array(Fs))
    return float(sol[0]), [float(x) for x in Fs]


def calibrate():
    t0 = time.time(); c0 = time.process_time(); X.load(); rec = dict(meta=meta())
    T = bessel_table(); rec['bessel'] = dict(G0=float(T[0, 0, 0]), G0_ref=0.252731009858663, G100=float(T[1, 0, 0]),
                                             far=float(T[NB, 0, 0] * 4 * np.pi * NB))
    col, K = dk_column(32); col24, K24 = dk_column(24); col11, K11 = dk_column(32, 11)
    rec['K'] = dict(K_tr=K, K90=K90, rel=abs(K / K90 - 1), K_tr_L24=K24, K_tr_t11=K11)
    Gr = Green(T, col, K)
    epsd = {h: h / (K * KAP0) for h in (0.2, 0.15)}; rec['eps'] = {str(h): e for h, e in epsd.items()}
    # S1a: charge FD check and actual-strength charges
    S1a = {}; qk = {}
    for h in (0.2, 0.15):
        G1, p1 = rest_state(h); q0 = charge(G1, p1); E0 = float(X.dens(G1, p1, np.zeros_like(p1))['H'].sum() * h ** 3 / X.NORM)
        row = dict(n=G1.n, E=E0, Q0=float(q0.sum()), Q0_over_E=float(q0.sum() / E0))
        if h == 0.2:
            c = G1.n // 2; one = np.ones(q0.shape); fd = []
            for st in [(c, c, c), (c + 3, c, c), (c + 2, c + 4, c - 1), (c + 8, c, c), (c, c + 6, c + 6), (c - 5, c + 1, c + 2),
                       (c + 12, c, c), (c + 1, c + 1, c + 1)]:
                Es = lambda N: float(X.dens(G1, p1, np.zeros_like(p1), N)['H'].sum() * h ** 3 / X.NORM)
                Np = one.copy(); Np[st] += 1e-4; Nm = one.copy(); Nm[st] -= 1e-4
                fd.append(abs((Es(Np) - Es(Nm)) / 2e-4 / q0[st] - 1))
            row['fd_max_rel'] = float(max(fd))
        for f in (1.0, 0.5):
            eps = epsd[h] / f; n, hist = solve_field(Gr, q0, eps, TOL_STRICT); q = q0 * (1 + n)
            qk[(h, f)] = q; row[f'Q_kappa_{f}'] = float(q.sum()); row[f'iters_{f}'] = len(hist); row[f'nmin_{f}'] = float(n.min())
        S1a[str(h)] = row
    rec['S1a'] = S1a
    # dense check of the field solver (toy charge, 21^3)
    m = 21; r = np.arange(m) - m // 2; XX = np.meshgrid(r, r, r, indexing='ij'); R2 = sum(x ** 2 for x in XX)
    q0t = 0.02 * np.exp(-R2 / 8.0); eps = epsd[0.2]; nfp, _ = solve_field(Gr, q0t, eps, 1e-14)
    idx = np.stack([x.ravel() for x in XX], 1); D = idx[:, None, :] - idx[None, :, :]; Gm = Gr.at(D[..., 0], D[..., 1], D[..., 2])
    qv = q0t.ravel(); nd = np.linalg.solve(np.eye(qv.size) + Gm * qv[None, :] / eps, -Gm @ qv / eps)
    rec['dense_check'] = float(np.abs(nd - nfp.ravel()).max() / np.abs(nd).max()); del Gm, D
    # unit check of the stencil on E = -C/d
    rec['unit_check'] = max(abs(stencil([-1 / (d + k * s) for k in range(-2, 3)], s) * d * d - 1)
                            for (ray, js) in (('axis', (15, 20, 25, 30, 40, 50)), ('face', (15, 20, 28)))
                            for j in js for s in [0.2 * np.linalg.norm(RAYS[ray])] for d in [2 * j * s])
    # forecasts
    altK = {'L24': (col24, K24, MDG), 't11': (col11, K11, MDG), 'M384': (col, K, 384)}
    Gpo = Green(T, col, K, dG_on=False); fc = {}
    for tag, h, ray, j, f in PAIRS:
        eps = epsd[h] / f; q = qk[(h, f)]; u = np.array(RAYS[ray]); d = 2 * j * h * np.linalg.norm(u)
        E, F, Em, Fm = forecast(Gr, q, h, ray, j, eps)
        row = dict(h=h, ray=ray, j=j, kappa_factor=f, d=d, E=E, F_pred=F, E_mono=Em, F_mono=Fm, ratio_mono=F / Fm,
                   window=bool(abs(F / Fm - 1) <= 0.01), tol_rel=0.02,
                   F_pred_weak=forecast(Gr, qk[(h, 1.0)] * 0 + charge(*rest_state(h)), h, ray, j, eps)[1])
        fc[tag] = row
    for a, (ca, Ka, Ma) in list(altK.items()) + [('poisson', (col, K, None))]:
        Ga = Gpo if a == 'poisson' else Green(T, ca, Ka, M=Ma)
        for tag, h, ray, j, f in PAIRS:
            row = fc[tag]; ea = h / (Ka * KAP0) / f
            qa = charge(*rest_state(h)); na, _ = solve_field(Ga, qa, ea, TOL_STRICT); qa = qa * (1 + na)
            row[f'dF_{a}'] = forecast(Ga, qa, h, ray, j, ea)[1] / row['F_pred'] - 1
        del Ga
    for tag, h, ray, j, f in PAIRS:
        row = fc[tag]; eps = epsd[h] / f; q = qk[(h, f)]; K = rec['K']['K_tr']
        # independent Poisson-part check: Bessel (Poisson-only Green) vs periodic L = 256, 384 extrapolated
        Fp = forecast(Gpo, q, h, ray, j, eps)[1]
        Fx, Fs = periodic_check(q, h, ray, j, eps, K)
        row['poisson_bessel'] = Fp; row['poisson_periodic_L384_512_640'] = Fs; row['poisson_periodic_extrap'] = Fx
        row['bessel_vs_periodic'] = abs(Fx / Fp - 1)
        print(tag, 'd %.3f F_pred %.6e mono %.5f win %s dDK %.2e chk %.2e' % (row['d'], row['F_pred'], row['ratio_mono'],
              row['window'], row['dF_poisson'], row['bessel_vs_periodic']), flush=True)
    rec['forecasts'] = fc
    rec['checks'] = dict(fd=S1a['0.2']['fd_max_rel'] <= 1e-6, K=rec['K']['rel'] <= 1e-3, dense=rec['dense_check'] <= 1e-10,
                         unit=rec['unit_check'] <= 1e-5, periodic=max(r['bessel_vs_periodic'] for r in fc.values()) <= 1e-4,
                         bessel_G0=abs(rec['bessel']['G0'] - 0.252731009858663) <= 1e-10)
    rec['checks'] = {k: bool(v) for k, v in rec['checks'].items()}
    rec['cpu_s'] = time.process_time() - c0; rec['wall_s'] = time.time() - t0
    np.savez_compressed(RAW / 'qkappa.npz', **{f'h{h}_f{f}': v for (h, f), v in qk.items()})
    CAL.write_text(json.dumps(rec, indent=1, default=float) + '\n'); print(json.dumps(rec['checks']), rec['cpu_s'])


# ------------------------------------------------------------------ measurement
class Flat:
    def crop(self, a): return a
    def embed(self, a): return a


def cut_weights(G, ray):
    i = np.arange(G.n) - (G.n - 1) / 2; I = np.meshgrid(i, i, i, indexing='ij')
    s = I[1] if ray == 'axis' else I[0] + I[1]
    return np.where(s < -1e-9, 1.0, np.where(np.abs(s) <= 1e-9, 0.5, 0.0))


def pu(G, p, v, N, wcut, u, rev=False):
    P = X.dens(G, p, v, N)['P']; x = (wcut * np.tensordot(u, P, 1)).ravel()
    return float((x[::-1] if rev else x).sum() * G.h ** 3 / X.NORM)


def force0(G, p, v, N, wcut, u, dt, rev=False):
    f = -0.5 / N ** 2; z = np.zeros_like(f); z3 = np.zeros((3,) + f.shape); st = [p, v, f, z, z3, z3]; Fl = Flat()
    a = X.step(G, Fl, [x.copy() for x in st], dt, 0.0, 0.0); b = X.step(G, Fl, [x.copy() for x in st], -dt, 0.0, 0.0)
    return (pu(G, a[0], a[1], N, wcut, u, rev) - pu(G, b[0], b[1], N, wcut, u, rev)) / (2 * dt)


_GR = {}


def green_from_cal(cal):
    if 'G' not in _GR:
        col, K = dk_column(32); assert abs(K - cal['K']['K_tr']) < 1e-12; _GR['G'] = Green(bessel_table(), col, K)
    return _GR['G']


def measure_job(job):
    kind, tag = job[0], job[1]; f_ = RAW / f'{tag}.json'
    if f_.exists(): return json.loads(f_.read_text())
    c0 = time.process_time(); cal = json.loads(CAL.read_text()); X.load(); Gr = green_from_cal(cal)
    if kind == 'floor':
        h, ray, j = 0.2, 'axis', 25; G, p, G1, p1 = box(h, ray, j, single=True); u = np.array(RAYS[ray], float); v = np.zeros_like(p)
        i = (np.arange(G.n) - (G.n - 1) / 2) * h; XX = np.meshgrid(i, i, i, indexing='ij'); Lb = G.n * h
        out = dict(kind=kind, tag=tag, F=[])
        for var in ('normal', 'reversed', 'translated'):
            pp = p; sh = 0
            if var == 'translated':
                pp = np.roll(p, 1, axis=1); sh = h
            N = 1 + 0.003 * np.cos(2 * np.pi * XX[1] / Lb) + 0.002 * np.sin(2 * np.pi * ((XX[0] - sh) + 2 * XX[2]) / Lb)
            w = cut_weights(G, ray); rev = var == 'reversed'
            Fon = force0(G, pp, v, N, w, u, 0.005, rev); Foff = force0(G, pp, v, np.ones_like(N), w, u, 0.005, rev)
            out['F'].append(dict(variant=var, F_on=Fon, F_off=Foff, F_grav=Fon - Foff))
        g = [x['F_grav'] for x in out['F']]; out['spread'] = max(g) - min(g)
    else:
        if kind == 'pair':
            _, tag, h, ray, j, fk = job; single = False
        else:
            _, tag, ray, j, fk = job; h = 0.2; single = True
        G, p, G1, p1 = box(h, ray, j, single); v = np.zeros_like(p); u = np.array(RAYS[ray], float); u /= np.linalg.norm(u)
        eps = cal['eps'][str(h)] / fk; w = cut_weights(G, ray); h0 = sha(p)
        q0 = charge(G, p); n12, hist12 = solve_field(Gr, q0, eps, TOL_STRICT); n10, hist10 = solve_field(Gr, q0, eps, TOL_LOOSE)
        iso = np.zeros_like(q0); qi = charge(G1, p1); ui = np.array(RAYS[ray])
        for sgn in ((-1,) if single else (-1, 1)):
            iso += embed(G.n, qi, [j + sgn * j * ui[i] for i in range(3)])
        res = {}
        for dt in (0.01, 0.005):
            res[f'on_{dt}'] = force0(G, p, v, 1 + n12, w, u, dt); res[f'off_{dt}'] = force0(G, p, v, np.ones_like(n12), w, u, dt)
        res['on10_0.005'] = force0(G, p, v, 1 + n10, w, u, 0.005)
        assert sha(p) == h0
        out = dict(kind=kind, tag=tag, h=h, ray=ray, j=j, kappa_factor=fk, n=G.n, raw=res,
                   F_grav=res['on_0.005'] - res['off_0.005'], dF_dt=(res['on_0.01'] - res['off_0.01']) - (res['on_0.005'] - res['off_0.005']),
                   dF_solve=res['on10_0.005'] - res['on_0.005'], solve_iters=[len(hist12), len(hist10)], solve_res=[hist12[-1], hist10[-1]],
                   nmin=float(n12.min()), overlap=dict(int=float((q0 - iso).sum()), max=float(np.abs(q0 - iso).max()),
                                                       rel=float(np.abs(q0 - iso).max() / np.abs(q0).max())), sha_same=True)
    out['cpu_s'] = time.process_time() - c0; out['meta'] = meta(); f_.write_text(json.dumps(out, indent=1, default=float) + '\n')
    print(tag, 'done', round(out['cpu_s']), 'cpu-s', out.get('F_grav', out.get('spread')), flush=True); return out


def measure():
    t0 = time.time(); assert CAL.exists(); stop = float(os.environ.get('EXGC95_CPU_STOP_H', 2.7)) * 3600
    jobs = [('floor', 'floor')] + [('base',) + b for b in BASE] + [('pair',) + p for p in sorted(PAIRS, key=lambda x: -x[3])]
    used = json.loads(CAL.read_text())['cpu_s']; out = []
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap(measure_job, jobs):
            out.append(r); used += r['cpu_s']; print('cpu-h so far', round(used / 3600, 3), flush=True)
            if used > stop: print('IN-RUN STOP', flush=True); pool.terminate(); break
    (OUT / 'EX-GC95_measure_index.json').write_text(json.dumps(dict(tags=[r['tag'] for r in out], cpu_h=used / 3600,
                                                                     wall_s=time.time() - t0), indent=1) + '\n')


if __name__ == '__main__':
    {'calibrate': calibrate, 'measure': measure}[sys.argv[1]]()
