"""EX-GC84 Stage A (exploratory): does a bound knot's stress excess average out over its breathing? (plan
spec/EX-GC84_plan.md, Revision 1). h = 0.2, matter box 12.0, absorbing layer r > 9 (a -> a - gamma v, gamma = 2((r-9)/3)^2).

  python src/exgc84.py setup            # A0: knot re-optimised on the 12.0 box, equal-energy states, timing benchmark
  python src/exgc84.py pulse            # A1: outgoing pulse, absorber test, T = 16
  python src/exgc84.py run STATE T      # A2 (STATE r, T 4) and A3 (STATE c or d, T 16)

Reference matter model (Skyrme), not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.
"""
import os
os.environ.setdefault('EXGC82_LM', os.environ.get('EXGC84_LM', '12.0'))
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc83 as A
Z = A.Z; X = A.X
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC84_OUT', ROOT / 'results/EX-GC84')); RAW = ROOT / 'local_raw/EX-GC84'
H = float(os.environ.get('EXGC84_H', 0.2)); R_ABS, W_ABS, G_ABS = 9.0, 3.0, 2.0
MAXIT = int(os.environ.get('EXGC84_MAXIT', 3000)); SNAP = 0.1
A.OUT = Z.OUT = OUT; A.RADII = (4.0, 6.0, 7.5, 9.0)


def save(name, r):
    OUT.mkdir(parents=True, exist_ok=True); X.OUT = OUT; X.save(name, r)


def gamma(G):
    return G_ABS * np.clip((G.r - R_ABS) / W_ABS, 0, None) ** 2


# ---------------------------------------------------------------- A0: control knot on the run box
def knot_paths():
    return RAW / f'knot_h{H:g}_L{Z.L_M:g}.npy', OUT / f'knot_h{H:g}_L{Z.L_M:g}.json'


def knot():
    p, m = knot_paths()
    if p.exists() and m.exists():
        info = json.loads(m.read_text()); assert hashlib.sha256(p.read_bytes()).hexdigest() == info['sha256']
        return Z.X.ref.Grid(H, Z.L_M), np.load(p), info
    G, q, meta80 = Z.base(H)                    # 80's stage-2 knot padded to the run box (SHA-checked there)
    X.load(); X.e1.load(); X.e1.H = H; X.a2.evaluate = lambda G_, s, mode=0: X.e1.evaluate(G_, s)
    q, info = X.a2.optimize(G, q, 0, MAXIT); RAW.mkdir(parents=True, exist_ok=True); np.save(p, q)
    info.update(h=H, L=Z.L_M, from_sha=meta80['sha256'], sha256=hashlib.sha256(p.read_bytes()).hexdigest(), maxiter=MAXIT)
    OUT.mkdir(parents=True, exist_ok=True); m.write_text(json.dumps(info, indent=1, default=float) + '\n'); return G, q, info


def use_control_knot():
    """Make exgc82's state builder start from the box-relaxed control instead of the padded 80 knot."""
    G, q, info = knot(); Z.base = lambda h: (G, q, dict(E=info['E'], sha256=info['sha256']))


def setup():
    t0 = time.process_time(); X.load(); G, q, info = knot(); use_control_knot(); _, _, st = Z.states(H)
    v = np.zeros_like(q); ta = time.process_time(); A.acc(G, q, v); ta = time.process_time() - ta
    ts = time.process_time(); A.snapshot(G, q, v); ts = time.process_time() - ts
    dt = 0.05 * H; steps16 = 16 / dt; steps4 = 4 / dt
    proj = (3 * 4 * ta * steps16 + 4 * ta * steps4 + 2 * 160 * ts + 40 * ts) / 3600   # pulse + 2 stressed + control
    res = dict(knot=info, states=st, t_accel=ta, t_snapshot=ts, projected_core_h=proj, setup_cpu_s=time.process_time() - t0)
    save('setup', res); return res


# ---------------------------------------------------------------- evolution with the absorber
def evolve(G, p, v, T, snap_fn):
    g = gamma(G); f = lambda q, w: A.acc(G, q, w) - g * w
    dt = 0.05 * G.h; steps = int(round(T / dt)); snaps = sorted({int(round(m * SNAP / dt)) for m in range(int(round(T / SNAP)) + 1)})
    damp = 0.; P_prev = damping_power(G, p, v, g); rows = []
    for k in range(steps + 1):
        if k > 0:
            p, v = X.rk4_matter(G, p, v, dt, f); P_now = damping_power(G, p, v, g); damp += 0.5 * (P_prev + P_now) * dt; P_prev = P_now
        if k in snaps:
            r = snap_fn(G, p, v); r['t'] = k * dt; r['damping_work'] = damp; rows.append(r)
    return rows


def damping_power(G, p, v, g):
    """Rate of energy removal by -gamma v: kinetic density k2 + k4 is quadratic in the site velocity, so dK_i/dt = -2 gamma_i K_i."""
    d = X.dens(G, p, v); return float((2 * g * (d['k2'] + d['k4'])).sum() * G.h ** 3 / X.NORM)


def energies(G, p, v):
    d = X.dens(G, p, v); f = G.h ** 3 / X.NORM
    out = {f'E_r{R:g}': float((d['H'] * (G.r < R)).sum() * f) for R in (4.0, 6.0, 7.5, 9.0)}
    out['E_box'] = float(d['H'].sum() * f); out['E_out9'] = out['E_box'] - out['E_r9']; return out


def snap_full(G, p, v):
    s = A.snapshot(G, p, v); s.update(energies(G, p, v)); return s


def pulse(T=16.0, amp=0.01):
    X.load(); t0 = time.process_time(); G = Z.X.ref.Grid(H, Z.L_M); r = G.r
    th = amp * np.exp(-(r - 3.0) ** 2 / 0.5); dth = -2 * (r - 3.0) / 0.5 * th
    tht = -dth - th / np.maximum(r, 1e-9)                      # outgoing: (r theta)_t = -(r theta)_r
    xh = [x / np.maximum(r, 1e-12) for x in G.X]
    p = np.stack([np.cos(th)] + [np.sin(th) * xh[i] for i in range(3)]); p = G.fix(p)
    v = np.stack([-np.sin(th) * tht] + [np.cos(th) * xh[i] * tht for i in range(3)]) * G.inner
    v = Z.X.ref.tangent(p, v) * G.inner
    rows = evolve(G, p, v, T, energies)
    res = dict(h=H, L_M=Z.L_M, amp=amp, T=T, rows=rows, cpu_s=time.process_time() - t0); save('pulse', res); return res


def run(which, T):
    X.load(); t0 = time.process_time(); use_control_knot(); G, p0, info = Z.states(H)
    s = dict(c=info['s_c'], d=info['s_d'], r=1.0)[which]
    p = Z.scaled(G, p0, s); v = np.zeros_like(p)
    tw = time.time(); rows = []
    def snap(G_, q, w):
        r = snap_full(G_, q, w); print(f'{which} t~ E_r6 {r["E_r6"]:.6f} Q_r6 {r["r6"]["Q"]:.5f} wall {time.time()-tw:.0f}s', flush=True)
        return r
    rows = evolve(G, p, v, T, snap)
    res = dict(h=H, L_M=Z.L_M, state=which, s=s, T=T, info=info, rows=rows, cpu_s=time.process_time() - t0)
    save(f'run_{which}_T{T:g}', res); return res


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'setup':
        r = setup(); print(json.dumps({k: r[k] for k in ('t_accel', 't_snapshot', 'projected_core_h', 'setup_cpu_s')}, indent=1))
        print(json.dumps(r['knot'], default=float)[:600]); print(json.dumps(r['states'], default=float)[:600])
    elif c == 'pulse':
        pulse(float(sys.argv[2]) if len(sys.argv) > 2 else 16.0)
    elif c == 'run':
        run(sys.argv[2], float(sys.argv[3]))
