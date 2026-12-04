"""EX-GC96 (exploratory): equivalence principle for bound knots. Active charge (sum dH/dN), passive charge (response to an
imposed uniform lapse gradient) and inertial mass (boost momentum) at t = 0, for relaxed, squeezed and stretched B = 1 knots
at h = 0.2, 0.15, 0.12, 0.1; free-fall cross-check; third-law pair (squeezed lower, stretched upper) in the DK-induced field
with a forecast frozen from the single-body records. Plan: spec/EX-GC96_plan.md.
Reference matter model (Skyrme), not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc96.py single      # 12 single-body records (+ free fall)
  python src/exgc96.py forecast    # freeze the pair forecast from the single-body records
  python src/exgc96.py pair        # third-law pairs at h = 0.2, 0.15
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC96'; REC = OUT / 'records'
os.environ['EXGC82_OUT'] = str(OUT / 'states'); os.environ['EXGC82_LM'] = '9.6'
import json, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X, exgc82 as S, exgc95 as Z

HS = (0.2, 0.15, 0.12, 0.1); BODIES = ('r', 'c', 'd')   # relaxed, squeezed (s_c = 0.90), stretched (equal energy)
GS = (1e-4, 5e-5); DTS = (0.005, 0.0025); US = (0.05, 0.1)
PAIR_J = {0.2: 25, 0.15: 33}                              # half-separation in grid steps: d = 10.0 and 9.9
STOP_H = float(os.environ.get('EXGC96_CPU_STOP_H', 1.8))
Y = np.array([0., 1., 0.]); DN = 1e-3            # H is quadratic in a site's N at rest, so central FD is exact up to round-off


def body(h, which):
    G, p0, info = S.states(h); s = dict(r=1.0, c=info['s_c'], d=info['s_d'])[which]
    return G, S.scaled(G, p0, s), info, s


def coord(G, a):
    i = (np.arange(G.n) - (G.n - 1) / 2) * G.h; return np.meshgrid(i, i, i, indexing='ij')[a]


def tot(G, x):
    return float(x.sum() * G.h ** 3 / X.NORM)


def fd_check(G, p, q, rng):
    """q = dH/dN at 8 sites (4 largest |q|, 4 random inner) vs central FD of the static energy in N at that site."""
    flat = np.argsort(np.abs(q).ravel())[-4:].tolist(); inner = np.flatnonzero(G.inner.ravel() & (np.abs(q).ravel() > 1e-3 * np.abs(q).max()))
    flat += rng.choice(inner, 4, replace=False).tolist(); out = []; v = np.zeros_like(p)
    for f in flat:
        idx = np.unravel_index(f, q.shape); E = []
        for dn in (DN, -DN):
            N = np.ones(q.shape); N[idx] += dn; win = tuple(slice(max(i - 2, 0), i + 3) for i in idx)
            E.append(X.dens(G, p, v, N)['H'][win].sum())        # H depends on N only locally; window sum limits round-off
        fd = (E[0] - E[1]) / (2 * DN); out.append(abs(fd - q[idx]) / abs(q[idx]))
    return float(max(out))


def rate(G, p, v, N, ws, u, dt):
    """t = 0 rate of sum w (u.P) for each weight w, by +-dt RK4 steps (75's kernel, kappa = 0, static N)."""
    f = -0.5 / N ** 2; z = np.zeros_like(f); z3 = np.zeros((3,) + f.shape); st = [p, v, f, z, z3, z3]; Fl = Z.Flat()
    a = X.step(G, Fl, [x.copy() for x in st], dt, 0.0, 0.0); b = X.step(G, Fl, [x.copy() for x in st], -dt, 0.0, 0.0)
    Pa = np.tensordot(u, X.dens(G, a[0], a[1], N)['P'], 1); Pb = np.tensordot(u, X.dens(G, b[0], b[1], N)['P'], 1)
    return [((w * Pa).sum() - (w * Pb).sum()) * G.h ** 3 / X.NORM / (2 * dt) for w in ws]


def save(tag, r):
    REC.mkdir(parents=True, exist_ok=True); r['meta'] = Z.meta(); (REC / f'{tag}.json').write_text(json.dumps(r, indent=1, default=float) + '\n')


def single_job(job):
    h, which = job; tag = f'single_h{h:g}_{which}'
    if (REC / f'{tag}.json').exists(): return json.loads((REC / f'{tag}.json').read_text())
    c0 = time.process_time(); X.load(); G, p, info, s = body(h, which); v = np.zeros_like(p); h0 = Z.sha(p)
    d = X.dens(G, p, v); q = d['q']; one = np.ones(q.shape); Yc = coord(G, 1)
    r = dict(tag=tag, h=h, body=which, s=s, n=G.n, E=tot(G, d['H']), Q_a=tot(G, q), E2=tot(G, d['e2']), E4=tot(G, d['e4']),
             P0=X.totals(G, d)['P'], sha_knot=info['sha_knot'])
    r['Q_a_fd_max_rel'] = fd_check(G, p, q, np.random.default_rng(96))
    F = {}
    for g, dts in ((GS[0], DTS), (GS[1], DTS[:1])):
        for sg in (1, -1):
            for dt in dts:
                F[f'{sg * g:g}_{dt:g}'] = rate(G, p, v, one + sg * g * Yc, [one], Y, dt)[0]
    r['F'] = F
    Qp = lambda g, dt: -(F[f'{g:g}_{dt:g}'] - F[f'{-g:g}_{dt:g}']) / (2 * g)
    r['Q_p'] = Qp(GS[0], DTS[0]); r['Q_p_dt2'] = Qp(GS[0], DTS[1]); r['Q_p_g2'] = Qp(GS[1], DTS[0])
    r['lin_rel'] = abs(r['Q_p_g2'] / r['Q_p'] - 1); r['dt_rel'] = abs(r['Q_p_dt2'] / r['Q_p'] - 1)
    r['F_even'] = (F[f'{GS[0]:g}_{DTS[0]:g}'] + F[f'{-GS[0]:g}_{DTS[0]:g}']) / 2
    M = {}
    for u in US:
        qb, vb = X.boost(G, p, u); db = X.dens(G, qb, vb); gam = 1 / np.sqrt(1 - u * u)
        M[f'{u:g}'] = dict(P_x=tot(G, db['P'][0]), H=tot(G, db['H']), M=tot(G, db['P'][0]) / (gam * u), P_yz=[tot(G, db['P'][1]), tot(G, db['P'][2])])
    r['boost'] = M; m1, m2 = M[f'{US[0]:g}']['M'], M[f'{US[1]:g}']['M']; r['M_i'] = (4 * m1 - m2) / 3; r['M_i_u2_term'] = m1 - r['M_i']
    r['laue'] = r['E'] + (r['Q_a'] - r['E']) / 3
    assert Z.sha(p) == h0; r['cpu_s'] = time.process_time() - c0; save(tag, r)
    print(tag, 'done', round(r['cpu_s']), 'cpu-s', 'Qp/Qa %.6f M/Laue %.6f lin %.1e dt %.1e fd %.1e' %
          (r['Q_p'] / r['Q_a'], r['M_i'] / r['laue'], r['lin_rel'], r['dt_rel'], r['Q_a_fd_max_rel']), flush=True)
    return r


def freefall_job(job):
    h, which, g, T, dt = job; tag = f'fall_h{h:g}_{which}_g{g:g}'
    if (REC / f'{tag}.json').exists(): return json.loads((REC / f'{tag}.json').read_text())
    c0 = time.process_time(); X.load(); G, p, info, s = body(h, which); v = np.zeros_like(p); Yc = coord(G, 1)
    N = 1 + g * Yc; f = -0.5 / N ** 2; z = np.zeros_like(f); z3 = np.zeros((3,) + f.shape); st = [p, v, f, z, z3, z3]; Fl = Z.Flat()
    rows = []
    for k in range(int(round(T / dt)) + 1):
        if k % 10 == 0:
            d = X.dens(G, st[0], st[1]); H = d['H']; rows.append(dict(t=k * dt, yc=float((H * Yc).sum() / H.sum()),
                                                                     P_y=tot(G, X.dens(G, st[0], st[1], N)['P'][1]), H=tot(G, H)))
        if k < int(round(T / dt)): st = X.step(G, Fl, st, dt, 0.0, 0.0)
    r = dict(tag=tag, h=h, body=which, g=g, T=T, dt=dt, rows=rows, cpu_s=time.process_time() - c0); save(tag, r)
    print(tag, 'done', round(r['cpu_s']), 'cpu-s', flush=True); return r


def run_pool(fn, jobs, used):
    out = []; stop = STOP_H * 3600
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(fn, jobs):
            out.append(r); used += r['cpu_s']; print('cpu-h so far', round(used / 3600, 3), flush=True)
            if used > stop: print('IN-RUN STOP', flush=True); pool.terminate(); break
    return out, used


def used_so_far():
    return sum(json.loads(p.read_text()).get('cpu_s', 0) for p in REC.glob('*.json')) if REC.exists() else 0.0


def single():
    X.load()
    for h in HS: S.states(h)      # equal-energy bisection in the main process (cached JSON), so workers don't race
    jobs = [(h, b) for h in sorted(HS) for b in BODIES]                       # cheap first; h = 0.1 last
    out, used = run_pool(single_job, jobs, used_so_far())
    if used < STOP_H * 3600:
        run_pool(freefall_job, [(0.2, 'r', 1e-3, 1.0, 0.005), (0.2, 'r', -1e-3, 1.0, 0.005)], used)


def forecast():
    rec = {(r['h'], r['body']): r for r in (json.loads(p.read_text()) for p in REC.glob('single_*.json'))}
    fc = {}
    for h in PAIR_J:
        c, d = rec[(h, 'c')], rec[(h, 'd')]
        fc[str(h)] = dict(j=PAIR_J[h], d=2 * PAIR_J[h] * h, ratio_pred=(c['Q_p'] * d['Q_a']) / (d['Q_p'] * c['Q_a']),
                          Qp_over_Qa_lower_c=c['Q_p'] / c['Q_a'], Qp_over_Qa_upper_d=d['Q_p'] / d['Q_a'])
    (OUT / 'EX-GC96_forecast.json').write_text(json.dumps(dict(frozen_utc=time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime()),
                                                                formula='F_l/F_u = Q_p(c) Q_a(d) / [Q_p(d) Q_a(c)]', forecasts=fc), indent=1) + '\n')
    print(json.dumps(fc, indent=1))


def knot_box(h, which):
    """Body in its 9.6 box (n1 sites) for embedding in the pair box."""
    G1, p1, info, s = body(h, which); return G1, p1


def green200(cal):
    """GC95's Green function with the offset table extended from 180 to 200 (the h = 0.15 pair box has n = 195); entries at
    offsets <= 180 are the same numbers as GC95's."""
    Z.NB = 200; col, K = Z.dk_column(32); assert abs(K - cal['K']['K_tr']) < 1e-12
    return Z.Green(Z.bessel_table(200), col, K)


def pair_job(h):
    tag = f'pair_h{h:g}'
    if (REC / f'{tag}.json').exists(): return json.loads((REC / f'{tag}.json').read_text())
    c0 = time.process_time(); X.load(); cal = json.loads(Z.CAL.read_text()); Gr = green200(cal); eps = cal['eps'][str(h)]
    j = PAIR_J[h]; G1, pc = knot_box(h, 'c'); _, pd = knot_box(h, 'd'); G = X.ref.Grid(h, j * h + 9.6); assert G.n == G1.n + 2 * j
    P = G.vacuum(); corner = {}
    for sgn, pk in ((-1, pc), (1, pd)):
        Pk = G.vacuum(); cn = [j, j + sgn * j, j]; corner[sgn] = cn
        Pk[(slice(None),) + tuple(slice(c, c + G1.n) for c in cn)] = pk; P = X.quat_product(P, Pk)
    p = G.fix(P); v = np.zeros_like(p); h0 = Z.sha(p)
    q0 = Z.charge(G, p); n12, hist12 = Z.solve_field(Gr, q0, eps, Z.TOL_STRICT); n10, hist10 = Z.solve_field(Gr, q0, eps, Z.TOL_LOOSE)
    qc, qd = Z.charge(G1, pc), Z.charge(G1, pd); iso = Z.embed(G.n, qc, corner[-1]) + Z.embed(G.n, qd, corner[1])
    wl = Z.cut_weights(G, 'axis'); wu = wl[:, ::-1, :].copy(); one = np.ones_like(n12); res = {}
    for dt in (0.01, 0.005):
        res[f'on_{dt}'] = rate(G, p, v, 1 + n12, [wl, wu], Y, dt); res[f'off_{dt}'] = rate(G, p, v, one, [wl, wu], Y, dt)
    res['on10_0.005'] = rate(G, p, v, 1 + n10, [wl, wu], Y, 0.005)
    grav = lambda a, b: [a[0] - b[0], -(a[1] - b[1])]      # F_l toward the upper knot (+y), F_u toward the lower knot (-y)
    Fl, Fu = grav(res['on_0.005'], res['off_0.005']); Fl1, Fu1 = grav(res['on_0.01'], res['off_0.01']); Fl10, Fu10 = grav(res['on10_0.005'], res['off_0.005'])
    # readings: isolated actual-strength charges and the active-active forecast with GC95's machinery
    Qk = {}
    for k, qq in (('c', qc), ('d', qd)):
        nn, _ = Z.solve_field(Gr, qq, eps, Z.TOL_STRICT); Qk[k] = qq * (1 + nn)
    m = G1.n; nb = m + 2 * j + 4; up = [j + 2, j + 2 + j, j + 2]; phi = Gr.conv(Z.embed(nb, Qk['d'], up)); E = []
    for k in range(-2, 3):
        lo = [j + 2, j + 2 - (j + k), j + 2]; E.append(float(-(phi[tuple(slice(c, c + m) for c in lo)] * Qk['c']).sum() / eps))
    F_aa = Z.stencil(E, h)
    assert Z.sha(p) == h0
    r = dict(tag=tag, h=h, j=j, d=2 * j * h, n=G.n, raw={k: list(map(float, x)) for k, x in res.items()},
             F_l=Fl, F_u=Fu, ratio=Fl / Fu, ratio_dt01=Fl1 / Fu1, ratio_loose=Fl10 / Fu10, dF_dt=[Fl1 - Fl, Fu1 - Fu], dF_solve=[Fl10 - Fl, Fu10 - Fu],
             solve_iters=[len(hist12), len(hist10)], solve_res=[hist12[-1], hist10[-1]], nmin=float(n12.min()),
             overlap=dict(int=float((q0 - iso).sum()), rel=float(np.abs(q0 - iso).max() / np.abs(q0).max())),
             Q_kappa=dict(c=float(Qk['c'].sum()), d=float(Qk['d'].sum())), F_active_active=F_aa, sha_same=True, cpu_s=time.process_time() - c0)
    save(tag, r); print(tag, 'done', round(r['cpu_s']), 'cpu-s', 'F_l %.6e F_u %.6e ratio %.6f' % (Fl, Fu, Fl / Fu), flush=True); return r


def pair():
    assert (OUT / 'EX-GC96_forecast.json').exists(); used = used_so_far()
    run_pool(pair_job, [0.15, 0.2], used)


if __name__ == '__main__':
    {'single': single, 'forecast': forecast, 'pair': pair}[sys.argv[1]]()
