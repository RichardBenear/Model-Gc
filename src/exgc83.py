"""EX-GC83 (exploratory): does the lattice close the dilation balance? (plan spec/EX-GC83_plan.md, Revision 1)

For apertures V (box = movable sites; r < 4; r < 6), flat metric, 75 stencil:
  Ddot_V = sum_V x.Pdot,  S_V = sum_V T_ii,  F_V = sum_V x.f with f = Pdot + div T (face-averaged centred divergence),
  B_face,V = sum over faces crossing dV of sigma x_c(inside) t_jc h^2,  K_V = sum_{faces inside V} t_jj h^3 - S_V,
  balance Ddot_V = S_V + K_V - B_face,V + F_V.
Pdot by a centred directional difference along the flow (eps = 1e-4). T from exgc26b2.fields (same stencil).
Reference matter model (Skyrme), not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc83.py snap H          # t = 0 snapshot stage: checks C1-C4, sign test, timing
  python src/exgc83.py run H STATE     # STATE in c, d, r; T = 2
"""
import os
os.environ.setdefault('EXGC82_LM', '9.6')
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc82 as Z
import exgc26b2 as B2
X = Z.X
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC83'
Z.OUT = OUT
T_END = 2.0; SNAP = float(os.environ.get('EXGC83_SNAP', 0.1)); EPS = 1e-4; RADII = (4.0, 6.0)


def acc(G, p, v):
    o = np.ones(G.r.shape); z = np.zeros(G.r.shape); z3 = np.zeros((3,) + G.r.shape)
    return X.accel(G, p, v, o, z, z3, z3)


def P_of(G, p, v):
    return X.dens(G, p, v)['P']


def pdot(G, p, v, a, eps=EPS):
    return (P_of(G, G.fix(p + eps * v), v + eps * a) - P_of(G, G.fix(p - eps * v), v - eps * a)) / (2 * eps)


def apertures(G):
    return {'box': G.inner.copy(), **{f'r{R:g}': (G.r < R) & G.inner for R in RADII}}


def faces(T):
    """t[j][c] on faces x + e_j/2 (shape n-1 along axis j)."""
    out = []
    for j in range(3):
        a = [slice(None)] * 3; b = [slice(None)] * 3; a[j] = slice(0, -1); b[j] = slice(1, None)
        out.append(0.5 * (T[j][(slice(None),) + tuple(a)] + T[j][(slice(None),) + tuple(b)]))
    return out


def divergence(G, t):
    n = G.n; div = np.zeros((3, n, n, n))
    for j in range(3):
        lo = [slice(None)] * 3; hi = [slice(None)] * 3; lo[j] = slice(1, -1); hi[j] = slice(1, -1)
        # site x (interior along j): t(x + 1/2) is t index x, t(x - 1/2) is t index x - 1
        up = [slice(None)] * 3; dn = [slice(None)] * 3; up[j] = slice(1, None); dn[j] = slice(0, -1)
        d = np.zeros((3, n, n, n)); d[(slice(None),) + tuple(lo)] = (t[j][(slice(None),) + tuple(up)] - t[j][(slice(None),) + tuple(dn)]) / G.h
        div += d
    return div * G.inner


def surface_and_inside(G, t, V):
    """B_face = sum over faces crossing dV of sigma x_c(inside) t_jc h^2; inside = sum_{faces inside V} t_jj h^3."""
    Bf = 0.; ins = 0.
    for j in range(3):
        a = [slice(None)] * 3; b = [slice(None)] * 3; a[j] = slice(0, -1); b[j] = slice(1, None); a = tuple(a); b = tuple(b)
        va, vb = V[a], V[b]; tj = t[j]
        out_a = va & ~vb; out_b = vb & ~va
        for c in range(3):
            Bf += (G.X[c][a] * tj[c] * out_a).sum() * G.h ** 2 - (G.X[c][b] * tj[c] * out_b).sum() * G.h ** 2
        ins += (tj[j] * (va & vb)).sum() * G.h ** 3
    return Bf, ins


def snapshot(G, p, v, a=None, eps=EPS):
    a = acc(G, p, v) if a is None else a
    d = X.dens(G, p, v); Pd = pdot(G, p, v, a, eps)
    _, _, S = B2.fields(G, p, v); T = [S[j] for j in range(3)]  # T[j][c]
    t = faces(T); div = divergence(G, t); f = Pd + div
    nrm = 1 / X.NORM; h3 = G.h ** 3; out = dict(E=float(d['H'].sum() * h3 * nrm), Q=float(d['q'].sum() * h3 * nrm),
                                               Ptot=(d['P'].sum((1, 2, 3)) * h3 * nrm).tolist())
    trT = S[0, 0] + S[1, 1] + S[2, 2]
    for name, V in apertures(G).items():
        xP = lambda A: float(sum((G.X[c] * A[c] * V).sum() for c in range(3)) * h3 * nrm)
        Bf, ins = surface_and_inside(G, t, V)
        SV = float((trT * V).sum() * h3 * nrm); Bf *= nrm; ins *= nrm
        vol_form = xP(div)
        out[name] = dict(E=float((d['H'] * V).sum() * h3 * nrm), Q=float((d['q'] * V).sum() * h3 * nrm),
                         D=xP(d['P']), Ddot=xP(Pd), S=SV, K=ins - SV, B=Bf, F=xP(f),
                         C1=float(((d['q'] - d['H'] - trT) * V).sum() * h3 * nrm), C2=vol_form - (Bf - ins),
                         fnorm=float(np.sqrt((f ** 2 * V).sum()) / (np.sqrt((Pd ** 2 * V).sum()) + np.sqrt((div ** 2 * V).sum()))))
    return out


def sign_test(G):
    """C2 sign test: T_jc = a_c x_j^2 + b_jc x_c (not symmetric under reflection), exact centred divergence
    div_c = 2 a_c (x + y + z) + b_cc; check it and the summation-by-parts formula on each aperture."""
    a = np.array([0.3, -0.2, 0.5]); b = np.arange(9.).reshape(3, 3) * 0.01 + 0.05
    T = [np.stack([a[c] * G.X[j] ** 2 + b[j, c] * G.X[c] for c in range(3)]) for j in range(3)]
    t = faces(T); div = divergence(G, t); res = {}
    for name, V in apertures(G).items():
        Bf, ins = surface_and_inside(G, t, V); vol = sum((G.X[c] * div[c] * V).sum() for c in range(3)) * G.h ** 3
        ex = np.stack([2 * a[c] * (G.X[0] + G.X[1] + G.X[2]) + b[c, c] for c in range(3)]); exact_div = float(np.abs((div - ex)[:, V]).max())
        res[name] = dict(vol=float(vol), surf_minus_inside=float(Bf - ins), diff=float(vol - (Bf - ins)), div_err=exact_div)
    return res


def snap_stage(h):
    X.load(); t0 = time.process_time(); G, p0, info = Z.states(h); res = dict(h=h, info=info, sign=sign_test(G))
    tf = time.process_time(); B2.fields(G, p0, np.zeros_like(p0)); res['t_fields'] = time.process_time() - tf
    ta = time.process_time(); acc(G, p0, np.zeros_like(p0)); res['t_accel'] = time.process_time() - ta
    for w, s in (('c', info['s_c']), ('d', info['s_d']), ('r', 1.0)):
        p = Z.scaled(G, p0, s); v = np.zeros_like(p); a = acc(G, p, v)
        sn = snapshot(G, p, v, a); sn2 = snapshot(G, p, v, a, eps=2 * EPS)
        C4 = float(np.abs(pdot(G, p, v, a) - P_of(G, p, a)).max() * G.h ** 3 / X.NORM)
        res[w] = dict(s=s, snap=sn, C3=abs(sn['box']['Ddot'] - sn2['box']['Ddot']), C4_max_site=C4)
    res['cpu_s'] = time.process_time() - t0
    Z.save(f'snap_h{h:g}', res); return res


def run(h, which):
    X.load(); t0 = time.process_time(); tw = time.time(); G, p0, info = Z.states(h)
    s = dict(c=info['s_c'], d=info['s_d'], r=1.0)[which]
    p = Z.scaled(G, p0, s); v = np.zeros_like(p); dt = 0.05 * G.h; steps = int(round(T_END / dt))
    snaps = sorted({int(round(m * SNAP / dt)) for m in range(int(round(T_END / SNAP)) + 1)})
    rows = []; fine = []; every = max(1, int(round(0.05 / dt)))
    f = lambda q, w: acc(G, q, w)
    for k in range(0, steps + 1):
        if k > 0:
            p, v = X.rk4_matter(G, p, v, dt, f)
        if k in snaps:
            sn = snapshot(G, p, v); sn['t'] = k * dt; rows.append(sn)
            if k == snaps[len(snaps) // 2]:
                sn2 = snapshot(G, p, v, eps=2 * EPS); rows[-1]['C3'] = abs(sn['box']['Ddot'] - sn2['box']['Ddot'])
            print(f'h{h:g} {which} t {k*dt:.3f} Ddot {sn["box"]["Ddot"]:.5f} S {sn["box"]["S"]:.5f} F {sn["box"]["F"]:.5f} '
                  f'B {sn["box"]["B"]:.2e} wall {time.time()-tw:.0f}s', flush=True)
    res = dict(h=h, state=which, s=s, T=T_END, dt=dt, snap=SNAP, L_M=Z.L_M, info=info, snaps=rows, fine=fine,
               cpu_s=time.process_time() - t0, wall_s=time.time() - tw)
    Z.save(f'run_h{h:g}_{which}', res); return res


if __name__ == '__main__':
    if sys.argv[1] == 'snap':
        r = snap_stage(float(sys.argv[2])); print(json.dumps({k: r[k] for k in ('sign', 't_fields', 't_accel', 'cpu_s')}, indent=1))
        for w in 'cdr':
            print(w, json.dumps(r[w], indent=0)[:1500])
    elif sys.argv[1] == 'run':
        run(float(sys.argv[2]), sys.argv[3])
