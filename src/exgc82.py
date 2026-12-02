"""EX-GC82 (exploratory): does internal stress gravitate, and does binding cancel it?

Equal-energy knots with opposite stress (scaled s_c = 0.90 and s_d by bisection) and the relaxed knot, released from rest in
flat evolution (75's kernel at N = 1, beta = 0). Reads the lapse source Q = sum dH/dN, energy, the dilation charge
D = sum x.P, inside and outside r = 4, and checks the exterior lapse field by a static solve.
Plan: spec/EX-GC82_plan.md. Reference matter model (Skyrme), not Model Gc. Our construction; not LaViolette's Model G
and not Chain Theory.

  python src/exgc82.py states H          # build states, print energies
  python src/exgc82.py run H STATE T     # STATE in c, d, r
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC82_OUT', ROOT / 'results/EX-GC82'))
KNOTS = ROOT / 'local_raw/EX-GC80'
L_R, L_F = 7.2, 16.2
L_M = float(os.environ.get('EXGC82_LM', 14.4))   # trimmed run (PI 2026-12-02): 9.6 for h = 0.2 dynamics
S_C = 0.90; R_IN = 4.0; EVERY = 0.05
G_FIELD = 0.0025; KAPPA = 4 * np.pi * G_FIELD


def save(name, r):
    OUT.mkdir(parents=True, exist_ok=True); X.OUT = OUT; X.save(name, r)


def base(h):
    """80's stage-2 knot, embedded in the 14.4 box (vacuum outside)."""
    meta = json.loads((ROOT / f'results/EX-GC80/knot_h{h:g}_s2.json').read_text())
    path = KNOTS / f'rest_B1_h{h:g}_L{L_R:g}_s2.npy'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == meta['sha256']
    p1 = np.load(path); G = X.ref.Grid(h, L_M); n1 = p1.shape[1]; off = (G.n - n1) // 2
    assert (G.n - n1) % 2 == 0
    p = G.vacuum(); p[:, off:off + n1, off:off + n1, off:off + n1] = p1
    return G, G.fix(p), meta


def scaled(G, p, s):
    if s == 1:
        return p.copy()
    c = (G.n - 1) / 2; idx = np.array([x / s / G.h + c for x in G.X])
    q = np.stack([map_coordinates(p[a], idx, order=3, mode='constant', cval=(1. if a == 0 else 0.)) for a in range(4)])
    return G.fix(q)


def energy(G, p):
    return X.totals(G, X.dens(G, p, np.zeros_like(p)))['H']


def states(h):
    X.load(); G, p0, meta = base(h); cache = OUT / f'states_h{h:g}_L{L_M:g}.json'
    if cache.exists():
        return G, p0, json.loads(cache.read_text())
    E0 = energy(G, p0)
    pc = scaled(G, p0, S_C); Ec = energy(G, pc)
    lo, hi = 1.0, 1.5
    while True:
        Eh = energy(G, scaled(G, p0, hi))
        if Eh > Ec:
            break
        hi += 0.25
    lo = 1.0 + 1e-9  # E(1) < Ec; E grows with s beyond the minimum
    for _ in range(60):
        m = 0.5 * (lo + hi); Em = energy(G, scaled(G, p0, m))
        lo, hi = (m, hi) if Em < Ec else (lo, m)
        if abs(Em - Ec) / Ec < 1e-8:
            break
    sd = m
    info = dict(h=h, E_base_7p2=meta['E'], E_base_padded=E0, s_c=S_C, s_d=sd, E_c=Ec, E_d=energy(G, scaled(G, p0, sd)),
                sha_knot=meta['sha256'])
    info['L_M'] = L_M; save(f'states_h{h:g}_L{L_M:g}', info); return G, p0, info


def readout(G, p, v, t):
    d = X.dens(G, p, v); f = G.h ** 3 / X.NORM; inn = G.r < R_IN
    row = dict(t=t)
    for k in ('H', 'q', 'k2', 'k4', 'e2', 'e4'):
        row[k] = float(d[k].sum() * f); row[k + '_in'] = float(d[k][inn].sum() * f)
    row['D'] = float(sum((G.X[i] * d['P'][i]).sum() for i in range(3)) * f)
    row['P'] = (d['P'].sum((1, 2, 3)) * f).tolist()
    return row, d


def exterior(G, d):
    """Static weak-field lapse of the snapshot's source (75's poisson on the 16.2 field box); Q_ext from r(1-N) over r 5-10."""
    F = X.Fields(G, LF=L_F); q = d['q'] / X.NORM
    phi = X.poisson(F.embed(KAPPA * q), G.h, 0.0); N = np.sqrt(-0.5 / (-0.5 + phi))
    r = np.sqrt(sum(x * x for x in F.X)); sel = (r >= 5) & (r <= 10)
    Qext = 4 * np.pi * r[sel] * (1 - N[sel]) / KAPPA
    return dict(Q_ext_mean=float(Qext.mean()), Q_ext_min=float(Qext.min()), Q_ext_max=float(Qext.max()))


def run(h, which, T):
    t0 = time.process_time(); tw = time.time()
    G, p0, info = states(h)
    s = dict(c=info['s_c'], d=info['s_d'], r=1.0)[which]
    p = scaled(G, p0, s); v = np.zeros_like(p); dt = 0.05 * G.h; steps = int(round(T / dt)); ev = int(round(EVERY / dt))
    r0, d0 = readout(G, p, v, 0.); rows = [r0]; ext = {'0': exterior(G, d0)}
    acc = lambda q, w: X.accel(G, q, w, np.ones(G.r.shape), np.zeros(G.r.shape), np.zeros((3,) + G.r.shape), np.zeros((3,) + G.r.shape))
    for k in range(1, steps + 1):
        p, v = X.rk4_matter(G, p, v, dt, acc)
        if k % ev == 0:
            row, d = readout(G, p, v, k * dt); rows.append(row)
            if abs(k * dt - 6.0) < dt / 2:
                ext['6'] = exterior(G, d)
            if k % (20 * ev) == 0:
                print(f'h{h:g} {which} t {k*dt:.2f} H {row["H"]:.7f} Q {row["q"]:.5f} Qin {row["q_in"]:.5f} D {row["D"]:.5f} '
                      f'wall {time.time()-tw:.0f}s', flush=True)
    res = dict(h=h, state=which, s=s, T=T, dt=dt, L_M=L_M, R_in=R_IN, info=info, rows=rows, exterior=ext,
               cpu_s=time.process_time() - t0, wall_s=time.time() - tw)
    save(f'run_h{h:g}_L{L_M:g}_{which}_T{T:g}', res); return res


if __name__ == '__main__':
    if sys.argv[1] == 'states':
        print(json.dumps(states(float(sys.argv[2]))[2], indent=1))
    elif sys.argv[1] == 'static':      # t = 0 readout and exterior field only (P1-P3), all three states
        h = float(sys.argv[2]); X.load(); G, p0, info = states(h); out = dict(h=h, L_M=L_M, info=info)
        for w, s in (('c', info['s_c']), ('d', info['s_d']), ('r', 1.0)):
            p = scaled(G, p0, s); row, d = readout(G, p, np.zeros_like(p), 0.); out[w] = dict(s=s, row=row, exterior=exterior(G, d))
        save(f'static_h{h:g}_L{L_M:g}', out)
    elif sys.argv[1] == 'run':
        run(float(sys.argv[2]), sys.argv[3], float(sys.argv[4]))
