"""EX-GC123 (exploratory): prospective absolute-amplitude test. A relaxed B = 1 knot pair at a new spacing h = 0.12 in the
DK-induced lapse field; forecast F_pred = (Q_p/Q_a) F_aa frozen from single-knot quantities before the pair runs.
Plan: spec/EX-GC123_plan.md. Reference matter model (Skyrme), not Model Gc. CVM, our construction.

  python src/exgc123.py stage0     # charges in the 7.2 box, P0 checks, write the forecast (commit it before stage1)
  python src/exgc123.py stage1     # pair runs j = 42 (primary) then j = 33, one at a time
  python src/exgc123.py score      # scored summary

Development: EXGC123_H=0.2 EXGC123_OUT=<scratch> runs the same code at h = 0.2 (j = 25) as a smoke test.
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('EXGC123_OUT', ROOT / 'results/EX-GC123')); REC = OUT / 'records'
os.environ['EXGC82_OUT'] = str(OUT / 'states'); os.environ['EXGC82_LM'] = '7.2'   # knot in its own 7.2 box (plan)
import json, sys, time
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X, exgc82 as S, exgc95 as Z, exgc96 as W

H = float(os.environ.get('EXGC123_H', 0.12))
JS = {0.12: (42, 33), 0.2: (25,)}[H]                       # primary first
TOL = 0.0075; STOP_H = 0.9; MEM_STOP_GB = 12.0
Y = W.Y; GS = W.GS; DTS = W.DTS
assert S.L_M == 7.2


def rss_gb():
    try:
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2      # Linux: kB
    except ImportError:
        return float('nan')


def save(tag, r):
    REC.mkdir(parents=True, exist_ok=True); r['meta'] = Z.meta(); r['peak_rss_gb'] = rss_gb()
    (REC / f'{tag}.json').write_text(json.dumps(r, indent=1, default=float) + '\n')


def used():
    return sum(json.loads(p.read_text()).get('cpu_s', 0) for p in REC.glob('*.json')) if REC.exists() else 0.0


def knot():
    G, p, meta = S.base(H); assert G.n == int(round(2 * 7.2 / H)) + 1; return G, p, meta


def green(nmax):
    cal = json.loads(Z.CAL.read_text()); Z.NB = nmax; col, K = Z.dk_column(32); assert abs(K - cal['K']['K_tr']) < 1e-12
    return Z.Green(Z.bessel_table(nmax), col, K), K, H / (K * Z.KAP0)


def stage0():
    tag = f'stage0_h{H:g}'; c0 = time.process_time(); X.load(); G, p, meta = knot(); v = np.zeros_like(p); h0 = Z.sha(p)
    d = X.dens(G, p, v); q = d['q']; one = np.ones(q.shape); Yc = W.coord(G, 1)
    r = dict(tag=tag, h=H, n=G.n, sha_knot=meta['sha256'], E=W.tot(G, d['H']), Q_a=W.tot(G, q))
    r['Q_a_fd_max_rel'] = W.fd_check(G, p, q, np.random.default_rng(123))
    F = {}
    for g, dts in ((GS[0], DTS), (GS[1], DTS[:1])):
        for sg in (1, -1):
            for dt in dts:
                F[f'{sg * g:g}_{dt:g}'] = W.rate(G, p, v, one + sg * g * Yc, [one], Y, dt)[0]
    Qp = lambda g, dt: -(F[f'{g:g}_{dt:g}'] - F[f'{-g:g}_{dt:g}']) / (2 * g)
    r['F'] = F; r['Q_p'] = Qp(GS[0], DTS[0]); r['Q_p_dt2'] = Qp(GS[0], DTS[1]); r['Q_p_g2'] = Qp(GS[1], DTS[0])
    r['lin_rel'] = abs(r['Q_p_g2'] / r['Q_p'] - 1); r['dt_rel'] = abs(r['Q_p_dt2'] / r['Q_p'] - 1); r['ratio'] = r['Q_p'] / r['Q_a']
    ref = json.loads((ROOT / f'results/EX-GC96/records/single_h{H:g}_r.json').read_text())
    r['gc96_9p6'] = dict(Q_a=ref['Q_a'], Q_p=ref['Q_p'], ratio=ref['Q_p'] / ref['Q_a'])
    r['dQ_a_rel'] = abs(r['Q_a'] / ref['Q_a'] - 1); r['dratio_rel'] = abs(r['ratio'] / r['gc96_9p6']['ratio'] - 1)
    r['P0'] = bool(r['Q_a_fd_max_rel'] <= 1e-6 and r['lin_rel'] <= 1e-6 and r['dt_rel'] <= 1e-5 and r['dQ_a_rel'] <= 1e-4
                   and r['dratio_rel'] <= 1e-4)
    # active-active forecast with GC95's machinery (isolated actual-strength charge, free-space DK Green function)
    m = G.n; nmax = m + 2 * max(JS) + 6; Gr, K, eps = green(nmax)
    q1 = Z.charge(G, p); nn, hist = Z.solve_field(Gr, q1, eps, Z.TOL_STRICT); Qk = q1 * (1 + nn)
    r.update(K_tr=K, eps=eps, nb_table=nmax, iso_solve=[len(hist), hist[-1]], Q_kappa=float(Qk.sum()), Q_bare=float(q1.sum()))
    fc = {}
    for j in JS:
        nb = m + 2 * j + 4; up = [j + 2, j + 2 + j, j + 2]; phi = Gr.conv(Z.embed(nb, Qk, up)); E = []
        for k in range(-2, 3):
            lo = [j + 2, j + 2 - (j + k), j + 2]; E.append(float(-(phi[tuple(slice(c, c + m) for c in lo)] * Qk).sum() / eps))
        Faa = Z.stencil(E, H); fc[str(j)] = dict(j=j, d=2 * j * H, E=E, F_aa=Faa, F_pred=r['ratio'] * Faa,
                                                  band=[r['ratio'] * Faa * (1 - TOL), r['ratio'] * Faa * (1 + TOL)])
    r['forecast'] = fc; assert Z.sha(p) == h0; r['cpu_s'] = time.process_time() - c0; save(tag, r)
    out = dict(frozen_utc=time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime()), h=H, formula='F_pred = (Q_p/Q_a) F_aa',
               Q_p_over_Q_a=r['ratio'], P0=r['P0'], tolerance=TOL, primary_j=JS[0], forecasts=fc,
               unresolved_if='F/F_aa within TOL of both 1 and Q_p/Q_a')
    (OUT / 'EX-GC123_forecast.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps({k: r[k] for k in ('Q_a', 'Q_p', 'ratio', 'gc96_9p6', 'dQ_a_rel', 'dratio_rel', 'lin_rel', 'dt_rel',
                                        'Q_a_fd_max_rel', 'P0', 'eps', 'Q_kappa', 'cpu_s')}, indent=1))
    print(json.dumps(fc, indent=1))


def pair_job(j, Gr, eps):
    tag = f'pair_h{H:g}_j{j}'
    if (REC / f'{tag}.json').exists(): return json.loads((REC / f'{tag}.json').read_text())
    c0 = time.process_time(); G1, p1, _ = knot(); G = X.ref.Grid(H, j * H + 7.2); assert G.n == G1.n + 2 * j
    P = G.vacuum(); corner = {}
    for sgn in (-1, 1):
        Pk = G.vacuum(); cn = [j, j + sgn * j, j]; corner[sgn] = cn
        Pk[(slice(None),) + tuple(slice(c, c + G1.n) for c in cn)] = p1; P = X.quat_product(P, Pk)
    p = G.fix(P); del P, Pk; v = np.zeros_like(p); h0 = Z.sha(p)
    q0 = Z.charge(G, p); n12, hist12 = Z.solve_field(Gr, q0, eps, Z.TOL_STRICT); n10, hist10 = Z.solve_field(Gr, q0, eps, Z.TOL_LOOSE)
    q1 = Z.charge(G1, p1); iso = Z.embed(G.n, q1, corner[-1]) + Z.embed(G.n, q1, corner[1])
    if rss_gb() > MEM_STOP_GB: raise SystemExit(f'MEMORY STOP {rss_gb():.1f} GB')
    wl = Z.cut_weights(G, 'axis'); wu = wl[:, ::-1, :].copy(); one = np.ones_like(n12); res = {}
    for dt in (0.01, 0.005):
        res[f'on_{dt}'] = W.rate(G, p, v, 1 + n12, [wl, wu], Y, dt); res[f'off_{dt}'] = W.rate(G, p, v, one, [wl, wu], Y, dt)
    res['on10_0.005'] = W.rate(G, p, v, 1 + n10, [wl, wu], Y, 0.005)
    grav = lambda a, b: [a[0] - b[0], -(a[1] - b[1])]      # F_l toward the upper knot (+y), F_u toward the lower knot (-y)
    Fl, Fu = grav(res['on_0.005'], res['off_0.005']); Fl1, Fu1 = grav(res['on_0.01'], res['off_0.01'])
    Fl10, Fu10 = grav(res['on10_0.005'], res['off_0.005'])
    assert Z.sha(p) == h0
    r = dict(tag=tag, h=H, j=j, d=2 * j * H, n=G.n, raw={k: list(map(float, x)) for k, x in res.items()}, F_l=Fl, F_u=Fu,
             dF_dt_rel=[abs(Fl1 / Fl - 1), abs(Fu1 / Fu - 1)], dF_solve_rel=[abs(Fl10 / Fl - 1), abs(Fu10 / Fu - 1)],
             solve_iters=[len(hist12), len(hist10)], solve_res=[hist12[-1], hist10[-1]], nmin=float(n12.min()),
             overlap=dict(int=float((q0 - iso).sum()), rel=float(np.abs(q0 - iso).max() / np.abs(q0).max())),
             sha_same=True, cpu_s=time.process_time() - c0)
    save(tag, r); print(tag, 'done', round(r['cpu_s']), 'cpu-s', 'F_l %.8e F_u %.8e' % (Fl, Fu), 'peak %.1f GB' % rss_gb(), flush=True)
    return r


def stage1():
    fc = json.loads((OUT / 'EX-GC123_forecast.json').read_text()); assert fc['P0'], 'P0 failed: stop (plan)'
    X.load(); m = int(round(2 * 7.2 / H)) + 1; Gr, K, eps = green(m + 2 * max(JS) + 6)
    for j in JS:
        if used() > STOP_H * 3600: print('IN-RUN STOP', flush=True); break
        pair_job(j, Gr, eps); print('cpu-h so far', round(used() / 3600, 3), flush=True)


def score():
    fc = json.loads((OUT / 'EX-GC123_forecast.json').read_text()); rat = fc['Q_p_over_Q_a']; rows = {}
    for j in JS:
        f = REC / f'pair_h{H:g}_j{j}.json'
        if not f.exists(): continue
        r = json.loads(f.read_text()); c = fc['forecasts'][str(j)]; F = 0.5 * (r['F_l'] + r['F_u'])
        x = F / c['F_aa']; rows[j] = dict(d=r['d'], F=F, F_l=r['F_l'], F_u=r['F_u'], F_pred=c['F_pred'], F_aa=c['F_aa'],
                                           F_over_pred=F / c['F_pred'], F_over_aa=x, resid_pred=F / c['F_pred'] - 1,
                                           pass_pred=abs(F / c['F_pred'] - 1) <= TOL, active_only_miss=abs(x - 1) > TOL,
                                           unresolved=abs(x - 1) <= TOL and abs(x / rat - 1) <= TOL,
                                           P4=max(r['dF_dt_rel'] + r['dF_solve_rel']) <= 5e-4, checks=dict(dt=r['dF_dt_rel'], solve=r['dF_solve_rel'], overlap=r['overlap']))
    j0 = JS[0]; P = {}
    if j0 in rows: P['P1'] = rows[j0]['pass_pred']; P['P2'] = rows[j0]['active_only_miss']
    if len(JS) > 1 and JS[1] in rows: P['P3'] = rows[JS[1]]['pass_pred']
    P['P4'] = all(r['P4'] for r in rows.values()); P['P0'] = fc['P0']
    if len(rows) == 2:
        a, b = (rows[j] for j in JS); rows['slope'] = float(np.log(a['F'] / b['F']) / np.log(a['d'] / b['d']))
    out = dict(h=H, Q_p_over_Q_a=rat, rows={str(k): v for k, v in rows.items()}, scores=P, cpu_h=used() / 3600)
    (OUT / 'EX-GC123_scored.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    {'stage0': stage0, 'stage1': stage1, 'score': score}[sys.argv[1]]()
