"""EX-GC93: compact (point) sources in the full 3D counted Dirac-Kahler sea (plan spec/EX-GC93_plan.md).
Calibration (3D response column, charges, floor, forecasts) is frozen before any pair job.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc93.py
"""
import json, math, os, platform, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc93_sea as S

M0 = 0.2; GTOL = 1e-10; CPU_STOP = float(os.environ.get('EXGC93_CPU_STOP_H', 1.8)) * 3600; K90 = 4.85851
SETS = [(10, 0.1), (8, 0.1), (8, 0.05)]
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC93'; OUT.mkdir(parents=True, exist_ok=True)
CAL = OUT / 'EX-GC93_calibration.json'; RES = OUT / 'EX-GC93_results.json'
_SEA = {}


def sea(L):
    if L not in _SEA: _SEA[L] = S.Sea(L, M0)
    return _SEA[L]


def vid(L, r):
    return ((r[0] % L) * L + r[1] % L) * L + r[2] % L


def configs(L):
    c = {}
    for s in range(1, L // 2 + 1): c[f'ax{s}'] = (s, 0, 0)
    for s in (1, 2, 3): c[f'fa{s}'] = (s, s, 0)
    for s in (1, 2): c[f'bo{s}'] = (s, s, s)
    c['exch'] = (L - 3, 0, 0)
    if L == 8: c['rot'] = (0, 3, 0)
    return c


def scoredE(L):
    return [k for k, r in configs(L).items() if k not in ('exch', 'rot') and math.sqrt(sum(x * x for x in r)) >= 2]


def forces(L):
    f = [(f'ax{s}', f'ax{s + 1}') for s in range(2, L // 2)]
    return f + [('fa1', 'fa2'), ('fa2', 'fa3'), ('bo1', 'bo2')]


def energy_sum(L, N, defects, order):
    s = sea(L); H, r, w, mc = s.hamiltonian(N, defects); ev = np.linalg.eigvalsh(H); e_l, _ = s.lno(N)
    if order == 'fwd': return math.fsum(ev[ev < 0]) - math.fsum(e_l)
    return float(sum(ev[ev < 0][::-1]) - sum(e_l[::-1]))


def grad_task(args):
    L, N, defects, tag = args; t0 = time.process_time()
    E, g = sea(L).energy(np.array(N), defects)
    return dict(tag=tag, L=L, E=E, g=g.ravel().tolist(), cpu=time.process_time() - t0)


def syn_task(args):
    L, r, t = args; t0 = time.process_time(); x, y, z = np.meshgrid(*[np.arange(L)] * 3, indexing='ij')
    Ns = 1 + 0.003 * np.cos(2 * np.pi * x / L) + 0.002 * np.sin(2 * np.pi * (y + 2 * z) / L); Ns = np.roll(Ns, t, axis=(0, 1, 2))
    dfx = [(vid(L, t), 0.05), (vid(L, tuple(t[i] + r[i] for i in range(3))), 0.05)]; one = np.ones((L, L, L))
    out = {o: energy_sum(L, Ns, dfx, o) - energy_sum(L, one, dfx, o) for o in ('fwd', 'rev')}
    return dict(L=L, r=list(r), t=list(t), **out, cpu=time.process_time() - t0)


def kinv(ahat):
    m = ahat.copy(); m[0, 0, 0] = np.inf
    return lambda v: np.real(np.fft.ifftn(np.fft.fftn(v) / m))


def minimise(L, defects, ahat, N0=None, maxit=40):
    s = sea(L); Ainv = kinv(np.array(ahat)); N = np.ones((L, L, L)) if N0 is None else np.array(N0, float); N += 1 - N.mean(); hist = []
    for it in range(maxit):
        E, g = s.energy(N, defects); gp = g - g.mean(); hist.append(float(np.abs(gp).max()))
        if hist[-1] < GTOL: break
        N = N - Ainv(gp); N += 1 - N.mean()
    return E, N, dict(gmax=hist[-1], iters=it + 1, hist=hist, mean_dev=float(abs(N.mean() - 1)), dNmax=float(np.abs(N - 1).max()))


def pair_task(args):
    L, dl, tag, r, ahat, N0 = args; t0 = time.process_time()
    defects = [(0, dl)] if r is None else [(0, dl), (vid(L, r), dl)]
    Er, N, info = minimise(L, defects, ahat, N0)
    Erf = sea(L).energy(N, defects, grad=False); Ef = sea(L).energy(np.ones((L, L, L)), defects, grad=False)
    info.update(L=L, delta=dl, tag=tag, r=r, E_relaxed=Erf, E_fixed=Ef, Delta=Erf - Ef, cpu=time.process_time() - t0)
    return info


def predict(q, ahat, r):
    L = q.shape[0]; m = np.array(ahat).copy(); m[0, 0, 0] = np.inf
    phi = np.real(np.fft.ifftn(np.fft.fftn(q) / m)); return float(-np.sum(np.roll(q, r, axis=(0, 1, 2)) * phi))


def calibrate(pool):
    c0 = time.process_time(); child = 0.0
    cal = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), boxes={})
    jobs = []
    for L in (10, 8):
        one = np.ones((L, L, L))
        for eps in (1e-4, 5e-5):
            for sg in (1, -1):
                N = one.copy(); N[0, 0, 0] += sg * eps; jobs.append((L, N.tolist(), [], f'col{eps}{"+" if sg > 0 else "-"}'))
        for dl in sorted({d for LL, d in SETS if LL == L}): jobs.append((L, one.tolist(), [(0, dl)], f'q{dl}'))
    res = {(x['L'], x['tag']): x for x in pool.map(grad_task, jobs)}; child += sum(x['cpu'] for x in res.values())
    syn = pool.map(syn_task, [(L, r, t) for L in (10, 8) for r in ((2, 0, 0), (3, 0, 0)) for t in ((0, 0, 0), (3, 1, 0), (1, 4, 2))]); child += sum(x['cpu'] for x in syn)
    for L in (10, 8):
        g = lambda tag: np.array(res[(L, tag)]['g']).reshape(L, L, L)
        D1 = (g('col0.0001+') - g('col0.0001-')) / 2e-4; D2 = (g('col5e-05+') - g('col5e-05-')) / 1e-4
        a = (4 * D2 - D1) / 3; ahat = np.real(np.fft.fftn(a)); scale = np.abs(a).max()
        sym = max(np.abs(a - a.transpose(p)).max() for p in ((1, 0, 2), (0, 2, 1), (2, 1, 0)))
        sym = max(sym, max(np.abs(a - np.roll(np.flip(a, ax), 1, axis=ax)).max() for ax in range(3))) / scale
        fdagree = np.abs(D1 - D2).max() / scale
        p = 2 * np.pi * np.arange(L) / L; s2 = 4 * np.sin(p / 2) ** 2; lam = s2[:, None, None] + s2[None, :, None] + s2[None, None, :]
        nonzero = lam > 0; amin = float(ahat[nonzero].min())
        Kbox = float(ahat[1, 0, 0] / lam[1, 0, 0])
        weak = float(-4 * np.mean(M0 ** 3 / (lam + M0 ** 2) ** 1.5))
        sp = [x for x in syn if x['L'] == L]; spreadD = 0.0
        for r in ((2, 0, 0), (3, 0, 0)):
            v = [x[o] for x in sp if tuple(x['r']) == r for o in ('fwd', 'rev')]; spreadD = max(spreadD, max(v) - min(v))
        epsD = 1e-13 if spreadD == 0 else 3 * spreadD
        box = dict(a=a.ravel().tolist(), ahat=ahat.tolist(), P1=dict(sym=float(sym), fd_agree=float(fdagree), pass_=bool(sym <= 1e-8 and fdagree <= 1e-6)),
                   ahat_min_nonzero=amin, stable=bool(amin > 0), K_box=Kbox, weak_Q_per_delta=weak,
                   C3=dict(spread_Delta=spreadD, eps_Delta=epsD, eps_F=2 * epsD, eps_E=3 * epsD, P2_pass=bool(2 * epsD <= 1e-11), raw=sp), sets={})
        cfg = configs(L)
        for dl in sorted({d for LL, d in SETS if LL == L}):
            q = g(f'q{dl}'); Ep = {k: predict(q, ahat, r) for k, r in cfg.items()}
            Fp = {f'{a_}>{b_}': Ep[b_] - Ep[a_] for a_, b_ in forces(L)}
            mE = max(abs(Ep[k]) for k in scoredE(L)); mF = max(abs(v) for v in Fp.values())
            tolE = {k: 0.02 * abs(Ep[k]) + 0.003 * mE + box['C3']['eps_E'] for k in Ep}
            tolF = {k: 0.03 * abs(v) + 0.005 * mF + box['C3']['eps_F'] for k, v in Fp.items()}
            # readings: periodic lattice Poisson with K90 and with this box's small-k slope (same charge profiles), point-charge 1/r
            lw = {}
            for nm, K in (('K90', K90), ('Kbox', Kbox)):
                aP = K * lam; lw[nm] = {k: predict(q, aP, r) for k, r in cfg.items()}
            Q = float(q.sum())
            box['sets'][str(dl)] = dict(q=q.ravel().tolist(), Q=Q, Q_per_delta=Q / dl, E_pred=Ep, F_pred=Fp, tolE=tolE, tolF=tolF,
                                         allowE={k: tolE[k] / abs(Ep[k]) for k in Ep}, allowF={k: tolF[k] / abs(Fp[k]) for k in Fp},
                                         excludedF=[k for k, v in Fp.items() if abs(v) < 3 * box['C3']['eps_F']], longwave=lw,
                                         inv_r={k: -Q * Q / (4 * np.pi * K90 * math.sqrt(sum(x * x for x in r))) for k, r in cfg.items()})
        cal['boxes'][str(L)] = box
        print('L', L, 'P1', box['P1'], 'amin', amin, 'Kbox', Kbox, 'epsF', box['C3']['eps_F'], flush=True)
    cal['cpu_s'] = child + time.process_time() - c0
    CAL.write_text(json.dumps(cal, default=float) + '\n'); print('calibration frozen, cpu', cal['cpu_s'], flush=True)
    return cal


def main():
    T0 = time.time(); c0 = time.process_time()
    pool = Pool(int(os.environ.get('MODELG_WORKERS', 4)), maxtasksperchild=4)
    if CAL.exists():
        cal = json.loads(CAL.read_text()); print('re-read frozen calibration', flush=True)
    else:
        cal = calibrate(pool)
    if os.environ.get('EXGC93_CAL_ONLY'): return
    child = cal['cpu_s']
    if not all(cal['boxes'][b]['stable'] for b in cal['boxes']):
        print('STOP: a nonzero 3D mode has non-positive stiffness; pair runs not started'); return
    jobs = []
    for L, dl in SETS:
        ah = cal['boxes'][str(L)]['ahat']
        jobs.append((L, dl, 'single', None, ah, None))
        for k, r in configs(L).items(): jobs.append((L, dl, k, r, ah, None))
    x = np.arange(8)[:, None, None] * np.ones((1, 8, 8))
    jobs.append((8, 0.1, 'restart_ax2', (2, 0, 0), cal['boxes']['8']['ahat'], (1 + 0.002 * np.cos(2 * np.pi * x / 8)).tolist()))
    res = dict(meta=cal['meta']); save = lambda: RES.write_text(json.dumps(res, default=float) + '\n')
    out = {}; stopped = False
    if RES.exists():                                   # resume: keep completed runs, count their CPU
        prev = json.loads(RES.read_text()).get('runs', {}); out.update(prev); child += sum(v['cpu'] for v in prev.values())
        res['resumed_from'] = sorted(prev); print('resuming with', len(prev), 'completed runs', flush=True)
    jobs = [j for j in jobs if f'{j[0]}:{j[1]}:{j[2]}' not in out]
    jobs.sort(key=lambda j: j[0])                      # L = 8 first
    for r in pool.imap_unordered(pair_task, jobs):
        out[f"{r['L']}:{r['delta']}:{r['tag']}"] = r; child += r['cpu']
        print(f'{len(out)}/37 cpu {child + time.process_time() - c0:.0f}s wall {time.time() - T0:.0f}s', flush=True); res['runs'] = out; save()
        if child + time.process_time() - c0 > CPU_STOP: stopped = True; pool.terminate(); break
    pool.close(); res['runs'] = out; res['stopped_at_cap'] = stopped; save()
    if stopped: print('STOPPED at CPU cap'); return
    an = {}
    for L, dl in SETS:
        B = cal['boxes'][str(L)]; P = B['sets'][str(dl)]; C3 = B['C3']; epsE, epsF = C3['eps_E'], C3['eps_F']
        run = lambda t: out[f'{L}:{dl}:{t}']; Ds = run('single')['Delta']
        EN = {k: run(k)['Delta'] - 2 * Ds for k in configs(L)}
        Edir = {k: run(k)['E_fixed'] - 2 * run('single')['E_fixed'] for k in configs(L)}
        F = {f'{a_}>{b_}': run(b_)['Delta'] - run(a_)['Delta'] for a_, b_ in forces(L)}
        runs = [v for k, v in out.items() if k.startswith(f'{L}:{dl}:') and 'restart' not in k]
        P3 = dict(gmax=max(v['gmax'] for v in runs), mean=max(v['mean_dev'] for v in runs), iters=max(v['iters'] for v in runs), dNmax=max(v['dNmax'] for v in runs))
        P3['pass_'] = bool(P3['gmax'] <= 1e-10 and P3['mean'] <= 1e-13)
        P7 = dict(exch=abs(EN['exch'] - EN['ax3']), rot=abs(EN['rot'] - EN['ax3']) if 'rot' in EN else None)
        P7['pass_'] = bool(P7['exch'] <= epsE and (P7['rot'] is None or P7['rot'] <= epsE))
        P4 = {k: dict(meas=EN[k], pred=P['E_pred'][k], rel=EN[k] / P['E_pred'][k] - 1, tol=P['tolE'][k], ok=bool(abs(EN[k] - P['E_pred'][k]) <= P['tolE'][k])) for k in scoredE(L)}
        P5 = {k: dict(meas=F[k], pred=P['F_pred'][k], rel=F[k] / P['F_pred'][k] - 1, tol=P['tolF'][k], allow=P['allowF'][k], scored=k not in P['excludedF'],
                      ok=bool(abs(F[k] - P['F_pred'][k]) <= P['tolF'][k])) for k in F}
        lab = {k: ('attractive' if F[k] > 3 * epsF else 'reversal' if F[k] < -3 * epsF else 'unresolved') for k in F}
        P6 = dict(labels=lab, pass_=bool(not any(v == 'reversal' for v in lab.values()) and all(lab[k] == 'attractive' for k in F if abs(P['F_pred'][k]) >= 3 * epsF)))
        an[f'{L}:{dl}'] = dict(P3=P3, P7=P7, P4=dict(rows=P4, pass_=all(v['ok'] for v in P4.values())),
                               P5=dict(rows=P5, pass_=all(v['ok'] for v in P5.values() if v['scored'])), P6=P6, EN=EN, E_dir=Edir,
                               readings=dict(longwave_rel={nm: {k: EN[k] / v[k] - 1 for k in scoredE(L)} for nm, v in P['longwave'].items()},
                                             inv_r_rel={k: EN[k] / P['inv_r'][k] - 1 for k in scoredE(L)}))
    # P8
    r1 = an['8:0.1']['P4']['rows']['ax3']; r2 = an['8:0.05']['P4']['rows']['ax3']; eE = cal['boxes']['8']['C3']['eps_E']
    res1 = r1['meas'] - r1['pred']; res2 = r2['meas'] - r2['pred']
    resolved = abs(res1) > 10 * eE and abs(res2) > 10 * eE and np.sign(res1) == np.sign(res2)
    ratio = r2['rel'] / r1['rel'] if resolved else None
    an['P8'] = dict(resid={'0.1': res1, '0.05': res2}, rho={'0.1': r1['rel'], '0.05': r2['rel']}, resolved=bool(resolved), ratio=ratio,
                    verdict=('pass' if 0.3 <= ratio <= 0.7 else 'fail') if resolved else 'inconclusive')
    # P9 box dependence at delta = 0.1
    p9 = {}
    for k in ('ax2', 'ax3', 'ax4', 'fa2', 'fa3', 'bo2'):
        a10 = an['10:0.1']['P4']['rows'][k]; a8 = an['8:0.1']['P4']['rows'][k]
        md = a10['meas'] - a8['meas']; pd = a10['pred'] - a8['pred']; tol = a10['tol'] + a8['tol']
        p9[k] = dict(meas=md, pred=pd, tol=tol, ok=bool(abs(md - pd) <= tol))
    an['P9'] = dict(rows=p9, pass_=all(v['ok'] for v in p9.values()))
    rs = out['8:0.1:restart_ax2']; bs = out['8:0.1:ax2']; eD = cal['boxes']['8']['C3']['eps_Delta']
    an['restart'] = dict(diff=abs(rs['Delta'] - bs['Delta']), eps=eD, pass_=bool(abs(rs['Delta'] - bs['Delta']) <= eD), gmax=rs['gmax'])
    res['analysis'] = an; res['cpu_s'] = child + time.process_time() - c0; res['wall_s'] = time.time() - T0; save()
    print(json.dumps({k: {p: an[k][p]['pass_'] for p in ('P3', 'P4', 'P5', 'P6', 'P7')} for k in an if ':' in k}, indent=1))
    print('P8', an['P8']['verdict'], 'P9', an['P9']['pass_'], 'restart', an['restart']['pass_'], 'cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
