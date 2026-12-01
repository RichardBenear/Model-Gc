"""EX-GC79 (exploratory): controlled refinement of the t = 0 knot-pair force. Plan: spec/EX-GC79_plan.md.

78's identical-matter measurement (fields on minus fields off, same (phi, phi_t)) on a refinement series with one
geometry: d = 9.6, rest-knot box 7.2, matter half-width d/2 + 7.2, field half-width 16.2, odd grids with the midplane
weighted 1/2 to each half; rest knots rebuilt at every h by 75's optimizer. Pair moving velocity by the product rule.
Single-knot baselines, a separation series and the 78 velocity preparation as checks.
Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc79.py <h> <job> [d] [Lm]
  jobs: rest | mov4 | mov3 (pair) ; s_rest | s_mov4 | s_mov3 (lower knot alone) ; v_mov4 | v_mov3 (pair, 78's summed velocity)
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, resource, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
import exgc77 as E
ref = E.ref

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC79_OUT', ROOT / 'results/EX-GC79')); RAW = ROOT / 'local_raw/EX-GC79'
L_R = 7.2; L_F = 16.2; D0 = 9.6; U = 0.2; DTS = (0.01, 0.005); MAXIT = 300
JOBS = {'rest': (0.0, 4.0, 2, 'prod'), 'mov4': (U, 4.0, 2, 'prod'), 'mov3': (U, 3.0, 2, 'prod'),
        's_rest': (0.0, 4.0, 1, 'prod'), 's_mov4': (U, 4.0, 1, 'prod'), 's_mov3': (U, 3.0, 1, 'prod'),
        'v_mov4': (U, 4.0, 2, 'sum'), 'v_mov3': (U, 3.0, 2, 'sum')}


def rest_knot(h):
    """75's optimizer (26A2, 300 iterations) on a 7.2 box; built once per h in the main process, SHA recorded."""
    p = RAW / f'rest_B1_h{h:g}_L{L_R:g}.npy'; meta = OUT / f'rest_h{h:g}.json'; G = ref.Grid(h, L_R)
    if p.exists() and meta.exists():
        info = json.loads(meta.read_text())
        assert hashlib.sha256(p.read_bytes()).hexdigest() == info['sha256']
        return G, np.load(p), info
    X.load(); X.e1.load(); X.e1.H = h
    q = G.hedgehog(ref.PROF); X.a2.evaluate = lambda G_, s, mode=0: X.e1.evaluate(G_, s)
    q, info = X.a2.optimize(G, q, 0, MAXIT); RAW.mkdir(parents=True, exist_ok=True); np.save(p, q)
    info.update(h=h, L=L_R, n=G.n, sha256=hashlib.sha256(p.read_bytes()).hexdigest())
    OUT.mkdir(parents=True, exist_ok=True); meta.write_text(json.dumps(info, indent=1, default=float) + '\n'); return G, q, info


def halves(a):
    """lower / upper y-halves; on the odd grid the midplane counts 1/2 to each (fixes 77/78's dropped midplane)."""
    n = a.shape[-2]; assert n % 2 == 1; m = n // 2
    lo = a[..., :, :m, :].sum((-3, -2, -1)) + 0.5 * a[..., :, m, :].sum((-2, -1))
    up = a[..., :, m + 1:, :].sum((-3, -2, -1)) + 0.5 * a[..., :, m, :].sum((-2, -1))
    return lo, up


E.halves = halves


def state(h, u, nk, vel, d, Lm):
    X.load(); G1, p1, info = rest_knot(h); G = ref.Grid(h, Lm)
    assert G.n % 2 == 1 and (G.n - G1.n) % 2 == 0
    q, v = X.boost(G1, p1, u, 0.0) if u else (p1, np.zeros_like(p1))
    off = (G.n - G1.n) // 2; sh = int(round(d / 2 / h)); assert abs(sh * h - d / 2) < 1e-9 and off - sh >= 0
    Ps, Vs = [], []
    for sgn in ((-1, 1) if nk == 2 else (-1,)):
        s = (slice(None), slice(off, off + G1.n), slice(off + sgn * sh, off + sgn * sh + G1.n), slice(off, off + G1.n))
        Pk = G.vacuum(); Pk[s] = q; Vk = np.zeros_like(Pk); Vk[s] = v; Ps.append(Pk); Vs.append(Vk)
    P = Ps[0] if nk == 1 else X.quat_product(Ps[0], Ps[1])
    if nk == 1 or vel == 'sum':
        V = sum(Vs)
    else:                                   # product rule: d(q_a q_b)/dt = q_a' q_b + q_a q_b'
        V = X.quat_product(Vs[0], Ps[1]) + X.quat_product(Ps[0], Vs[1])
    P = G.fix(P); return G, P, ref.tangent(P, V) * G.inner, sh * h, info


def pys(G, F, st):
    N = np.sqrt(-0.5 / st[2]); dd = X.dens(G, st[0], st[1], F.crop(N), F.crop(st[4])); lo, up = halves(dd['P'][1] * G.h ** 3 / X.NORM)
    return np.array([float(lo), float(up)])


def force(G, F, st, kappa, lam, dt):
    a = X.step(G, F, [x.copy() for x in st], dt, kappa, lam); b = X.step(G, F, [x.copy() for x in st], -dt, kappa, lam)
    return ((pys(G, F, a) - pys(G, F, b)) / (2 * dt)).tolist()


def force_light(G, F, st, dt):
    """Same t = 0 derivative with the fields moved linearly in time on the matter grid only (N(t) = N + t N_t,
    beta(t) = beta + t beta_t, N_t = N^4 g, beta_t = N gB as in exgc75.rhs); matter by RK4. Agrees with the full
    step to O(dt^2); needs no field-grid RK4 stages, so h = 0.1 fits in memory."""
    p, v, f, g, B, gB = st; N = np.sqrt(-0.5 / f); N0 = F.crop(N); Nd = F.crop(N ** 4 * g); b0 = F.crop(B); bd = F.crop(N * gB)
    def go(s):
        def a(q, w, t):
            return X.accel(G, q, w, N0 + t * Nd, Nd, b0 + t * bd, bd)
        q, w = p.copy(), v.copy()
        k1p = w; k1v = a(q, w, 0)
        k2p = w + s * k1v / 2; k2v = a(G.fix(q + s * k1p / 2), k2p, s / 2)
        k3p = w + s * k2v / 2; k3v = a(G.fix(q + s * k2p / 2), k3p, s / 2)
        k4p = w + s * k3v; k4v = a(G.fix(q + s * k3p), k4p, s)
        q1 = G.fix(q + s * (k1p + 2 * k2p + 2 * k3p + k4p) / 6); w1 = ref.tangent(q1, w + s * (k1v + 2 * k2v + 2 * k3v + k4v) / 6) * G.inner
        dd = X.dens(G, q1, w1, N0 + s * Nd, b0 + s * bd); lo, up = halves(dd['P'][1] * G.h ** 3 / X.NORM); return np.array([float(lo), float(up)])
    return ((go(dt) - go(-dt)) / (2 * dt)).tolist()


FULL_MAX_N = int(os.environ.get('EXGC79_FULL_MAX_N', 230))   # full-step cross-check only where the field grid fits (h >= 0.15)


def run(h, job, d=D0, Lm=None):
    Lm = Lm or d / 2 + L_R; u, lam, nk, vel = JOBS[job]; tag = f'h{h:g}_d{d:g}_L{Lm:g}_{job}'; t0 = time.process_time(); tw = time.time()
    G, p, v, yb, info = state(h, u, nk, vel, d, Lm); F = X.Fields(G, LF=L_F)
    assert F.nf % 2 == 1 and (F.nf - G.n) % 2 == 0
    FC = E.Faces(F, yb)
    if nk == 1:                             # one point source at the lower knot for the analytic faces
        ch = E.charges
        def one(G_, p_, v_, N_, B_):
            (a, b), J, q, j = ch(G_, p_, v_, N_, B_); return (a + b, 0.0), [[J[0][c] + J[1][c] for c in range(3)], [0.0] * 3], q, j
        E.charges = one
    fl, Qb, Jb, res = E.solve_fields(G, F, FC, p, v, u, X.KAPPA, lam, 0.0)
    sha = hashlib.sha256(p.tobytes() + v.tobytes()).hexdigest()
    del F.X, FC.pts                         # free three field-size arrays before the force evaluations
    on = {str(dt): force_light(G, F, [p, v] + fl, dt) for dt in DTS}
    off = {str(dt): force_light(G, F, [p, v] + E.no_fields(F), dt) for dt in DTS}
    full = None
    if F.nf <= FULL_MAX_N:                  # C5: 78's full RK4 step (fields evolved) on the same state, dt = 0.005
        full = dict(on=force(G, F, [p.copy(), v.copy()] + fl, X.KAPPA, lam, 0.005), off=force(G, F, [p.copy(), v.copy()] + E.no_fields(F), 0.0, lam, 0.005))
    assert hashlib.sha256(p.tobytes() + v.tobytes()).hexdigest() == sha
    out = dict(h=h, job=job, u=u, kappa=X.KAPPA, lam=lam, knots=nk, velocity=vel, d=2 * yb, Lm=Lm, LF=L_F, n_matter=G.n, n_field=F.nf,
               rest_sha=info['sha256'], charges=dict(Q=Qb, J=Jb), residuals=res, matter_sha=sha,
               F_on=on, F_off=off, full_step=full, F_grav={k: [on[k][i] - off[k][i] for i in range(2)] for k in on},
               cpu_s=time.process_time() - t0, wall_s=time.time() - tw, maxrss_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / f'{tag}.json').write_text(json.dumps(out, indent=1) + '\n')
    print(tag, json.dumps({k: out[k] for k in ('F_grav', 'cpu_s', 'maxrss_GB')}), flush=True); return out


if __name__ == '__main__':
    a = sys.argv[1:]; run(float(a[0]), a[1], float(a[2]) if len(a) > 2 else D0, float(a[3]) if len(a) > 3 else None)
