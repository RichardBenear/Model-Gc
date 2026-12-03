"""EX-GC92: prospective, held-out planar source-probe force test in the counted Dirac-Kahler sea
(plan spec/EX-GC92_plan.md, Revision 1). Equal source/probe strengths; calibration frozen before any pair job.
Reuses exgc91's energy / minimiser / predict unchanged. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc92.py
"""
import json, math, os, platform, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc91 as X
D = X.D
L, LT, M0 = X.L, X.LT, X.M0
DELTAS = (0.03, 0.02, 0.01); DS = tuple(range(4, 17)) + (20, 22); HS = (1e-3, 5e-4, 2.5e-4)
Q1_EXACT_CHECK = -5.55906; CPU_STOP = 1.8 * 3600; GTOL = X.GTOL
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC92'; OUT.mkdir(parents=True, exist_ok=True)
CAL = OUT / 'EX-GC92_calibration.json'; RES = OUT / 'EX-GC92_results.json'
xs = np.arange(L)


def q1_exact():
    p = 2 * np.pi * xs / L; s = 4 * np.sin(p / 2) ** 2; lam = s[:, None, None] + s[None, :, None] + s[None, None, :]
    return float(-4 * LT ** 2 * np.mean(M0 ** 3 / (lam + M0 ** 2) ** 1.5))


def blocks(N, rule, defects):
    """Per-transverse-class sea contributions (weighted) and per-x LNO terms; no gradient."""
    w, mass, _ = X.weights(N, rule, defects); out = np.zeros(len(X.TR))
    for i, ((ky, kz), c) in enumerate(X.TR):
        e = np.linalg.eigvalsh(D.assemble(L, X.INC, w, mass, ky, kz)); out[i] = c * math.fsum(e[e < 0])
    el, _ = X.eps_lno(N)
    return out, -LT ** 2 * el


def delta(Nr, rule, defects, order='fwd'):
    """Delta = E(N_r) - E(N = 1) for the same defects, differenced class by class (fwd: fsum; rev: plain reversed sum)."""
    b1, l1 = blocks(Nr, rule, defects); b0, l0 = blocks(np.ones(L), rule, defects)
    db = b1 - b0; dl = l1 - l0
    if order == 'fwd': return math.fsum(db) + math.fsum(dl), float(b1.sum() + l1.sum()), float(b0.sum() + l0.sum())
    return float(sum(db[::-1]) + sum(dl[::-1])), None, None


def minimise_from(rule, defects, Pi, N0, maxit=60):
    """exgc91.minimise with an explicit initial profile (same update)."""
    Ainv = X.kernel_inv(Pi); N = np.array(N0, float); N += 1 - N.mean(); hist = []
    for it in range(maxit):
        E, g = X.energy(N, rule, defects); gp = g - g.mean(); hist.append(float(np.abs(gp).max()))
        if hist[-1] < GTOL: break
        N = N - Ainv(gp); N += 1 - N.mean()
    return dict(E=E, N=N.tolist(), gmax=hist[-1], iters=it + 1, hist=hist, mean_dev=float(abs(N.mean() - 1)))


def charge(rule, defects):
    return X.energy(np.ones(L), rule, defects)[1]


def q1_task(args):
    rule, h = args; t0 = time.process_time()
    d = (charge(rule, [(0, h)]) - charge(rule, [(0, -h)])) / (2 * h)
    return dict(rule=rule, h=h, D=d.tolist(), cpu=time.process_time() - t0)


def qd_task(args):
    rule, dl = args; t0 = time.process_time()
    return dict(rule=rule, delta=dl, q=charge(rule, [(0, dl)]).tolist(), cpu=time.process_time() - t0)


NSYN = 1 + 0.01 * np.cos(2 * np.pi * xs / L) + 0.003 * np.sin(6 * np.pi * xs / L)


def syn_task(args):
    rule, d, s = args; t0 = time.process_time(); dfx = [(s % L, 0.01), ((s + d) % L, 0.01)]; Nr = np.roll(NSYN, s)
    f = delta(Nr, rule, dfx, 'fwd')[0]; r = delta(Nr, rule, dfx, 'rev')[0]
    single = [X.energy(np.roll(NSYN, s), rule, [(s % L, 0.01)], False)]
    return dict(rule=rule, d=d, s=s, fwd=f, rev=r, single=single[0], cpu=time.process_time() - t0)


def pair_task(args):
    rule, tag, defects, Pi, N0 = args; t0 = time.process_time()
    m = minimise_from(rule, defects, Pi, np.ones(L) if N0 is None else N0)
    dl, Er, Ef = delta(np.array(m['N']), rule, defects)
    m.update(rule=rule, tag=tag, defects=defects, Delta=dl, E_relaxed_tot=Er, E_fixed_tot=Ef, cpu=time.process_time() - t0)
    return m


def calibrate(pool, PiG, PiA):
    c0 = time.process_time(); child = 0.0; cal = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__))
    Pis = {'G': PiG, 'A': PiA}; cal['PiG'] = PiG; cal['PiA'] = PiA
    # C1 weak-limit charge profile (symmetric +-h, Richardson)
    r1 = pool.map(q1_task, [(r, h) for r in 'GA' for h in HS]); child += sum(x['cpu'] for x in r1)
    c1 = {}
    for rule in 'GA':
        Dh = {x['h']: np.array(x['D']) for x in r1 if x['rule'] == rule}
        R1 = (4 * Dh[HS[1]] - Dh[HS[0]]) / 3; R2 = (4 * Dh[HS[2]] - Dh[HS[1]]) / 3
        c1[rule] = dict(q1=R2.tolist(), plane_sum=float(R2.sum()), profile_conv=float(np.abs(R1 - R2).max() / np.abs(R2).max()))
    ex = q1_exact()
    cal['C1'] = c1; cal['q1_exact'] = ex
    cal['P1'] = {r: dict(sum_rel=abs(c1[r]['plane_sum'] / ex - 1), sum_rel_vs_frozen=abs(c1[r]['plane_sum'] / Q1_EXACT_CHECK - 1), conv=c1[r]['profile_conv'],
                         pass_=bool(abs(c1[r]['plane_sum'] / Q1_EXACT_CHECK - 1) <= 1e-5 and c1[r]['profile_conv'] <= 1e-6)) for r in 'GA'}
    print('C1', {r: (c1[r]['plane_sum'], c1[r]['profile_conv']) for r in 'GA'}, 'exact', ex, flush=True)
    # C2 actual-strength charges
    r2 = pool.map(qd_task, [(r, dl) for r in 'GA' for dl in DELTAS]); child += sum(x['cpu'] for x in r2)
    qd = {r: {str(x['delta']): x['q'] for x in r2 if x['rule'] == r} for r in 'GA'}; cal['C2'] = qd
    # C3/R2 precision control: synthetic two-defect configurations, translations and summation orders
    r3 = pool.map(syn_task, [(r, d, s) for r in 'GA' for d in (8, 9, 15, 16) for s in (0, 7, 13)]); child += sum(x['cpu'] for x in r3)
    spreadD = 0.0; spreadF = 0.0; single_spread = 0.0
    for rule in 'GA':
        for d in (8, 9, 15, 16):
            v = [x[o] for x in r3 if x['rule'] == rule and x['d'] == d for o in ('fwd', 'rev')]; spreadD = max(spreadD, max(v) - min(v))
        for d in (8, 15):
            fv = []
            for s in (0, 7, 13):
                for o in ('fwd', 'rev'):
                    a = [x[o] for x in r3 if x['rule'] == rule and x['d'] == d + 1 and x['s'] == s][0]; b = [x[o] for x in r3 if x['rule'] == rule and x['d'] == d and x['s'] == s][0]
                    fv.append(a - b)
            spreadF = max(spreadF, max(fv) - min(fv))
        sv = [x['single'] for x in r3 if x['rule'] == rule]; single_spread = max(single_spread, max(sv) - min(sv))
    epsD = 1e-12 if spreadD == 0 else 3 * spreadD; epsF = 2 * epsD; epsE = 3 * epsD
    cal['C3'] = dict(spread_Delta=spreadD, spread_F_syn=spreadF, single_energy_spread_diag=single_spread, eps_Delta=epsD, eps_F=epsF, eps_E=epsE,
                     P2_pass=bool(epsF <= 2e-9), raw=r3)
    print('C3', cal['C3']['spread_Delta'], spreadF, single_spread, 'epsF', epsF, flush=True)
    # predictions, tolerances, exclusion mask
    pred = {}
    lw = {j: 4.85851 * 4 * np.sin(np.pi * j / L) ** 2 for j in range(1, 17)}
    for rule in 'GA':
        Pi = Pis[rule]; q1 = np.array(c1[rule]['q1']); pred[rule] = {}
        for dl in DELTAS:
            q = np.array(qd[rule][str(dl)])
            Ep = {d: X.predict(q, np.roll(q, d), Pi) for d in range(4, 17)}; Ep.update({d: X.predict(q, np.roll(q, d), Pi) for d in (20, 22)})
            Fp = {d: Ep[d + 1] - Ep[d] for d in range(4, 16)}
            mE = max(abs(Ep[d]) for d in range(4, 17)); mF = max(abs(v) for v in Fp.values())
            tolE = {d: 0.01 * abs(Ep[d]) + 0.002 * mE + epsE for d in range(4, 17)}
            tolF = {d: 0.015 * abs(Fp[d]) + 0.003 * mF + epsF for d in Fp}
            pred[rule][str(dl)] = dict(
                Q_per_delta=float(q.sum() / dl), E_pred={str(d): v for d, v in Ep.items()}, F_pred={str(d): v for d, v in Fp.items()},
                tolE={str(d): v for d, v in tolE.items()}, tolF={str(d): v for d, v in tolF.items()},
                allowE={str(d): tolE[d] / abs(Ep[d]) for d in tolE}, allowF={str(d): tolF[d] / abs(Fp[d]) for d in tolF},
                excludedF=[d for d in Fp if abs(Fp[d]) < 3 * epsF],
                weak_limit={str(d): dl ** 2 * X.predict(q1, np.roll(q1, d), Pi) for d in Ep},
                longwave={str(d): X.predict(q, np.roll(q, d), lw) for d in Ep} if rule == 'G' else None)
    cal['pred'] = pred; cal['cpu_s'] = child + time.process_time() - c0
    CAL.write_text(json.dumps(cal, indent=1, default=float) + '\n')
    print('calibration frozen', CAL, 'cpu', cal['cpu_s'], flush=True)
    return cal


def main():
    T0 = time.time(); c0 = time.process_time()
    d91 = json.loads((OUT.parent / 'EX-GC91' / 'EX-GC91_results.json').read_text())
    PiG = {int(k): v for k, v in d91['PiG'].items()}; PiA = {int(k): v for k, v in d91['PiA'].items()}
    pool = Pool(int(os.environ.get('MODELG_WORKERS', 4)))
    if CAL.exists():
        cal = json.loads(CAL.read_text()); print('re-read frozen calibration', flush=True)
    else:
        cal = calibrate(pool, PiG, PiA)
    child = cal['cpu_s']
    assert CAL.exists()
    Pis = {'G': PiG, 'A': PiA}
    jobs = []
    for rule in 'GA':
        for dl in DELTAS:
            jobs.append((rule, f'single{dl}', [(0, dl)], Pis[rule], None))
            for d in DS:
                jobs.append((rule, f'pair{dl}_{d}', [(0, dl), (d, dl)], Pis[rule], None))
    jobs.append(('G', 'restart0.03_8', [(0, 0.03), (8, 0.03)], PiG, (1 + 0.005 * np.sin(4 * np.pi * xs / L)).tolist()))
    res = dict(meta=cal['meta']); save = lambda: RES.write_text(json.dumps(res, indent=1, default=float) + '\n')
    out = {}; stopped = False
    for r in pool.imap_unordered(pair_task, jobs):
        out[f"{r['rule']}:{r['tag']}"] = r; child += r['cpu']
        if len(out) % 10 == 0:
            print(f'{len(out)}/{len(jobs)} cpu {child + time.process_time() - c0:.0f}s wall {time.time() - T0:.0f}s', flush=True); res['runs'] = out; save()
        if child + time.process_time() - c0 > CPU_STOP: stopped = True; pool.terminate(); break
    pool.close(); res['runs'] = out; res['stopped_at_cap'] = stopped; save()
    if stopped: print('STOPPED at CPU cap'); return
    epsD, epsF, epsE = cal['C3']['eps_Delta'], cal['C3']['eps_F'], cal['C3']['eps_E']
    an = {}
    for rule in 'GA':
        an[rule] = {}
        for dl in DELTAS:
            P = cal['pred'][rule][str(dl)]; Dl = lambda t: out[f'{rule}:{t}']['Delta']
            runs = [v for k, v in out.items() if k.startswith(f'{rule}:') and (f'{dl}_' in k or k.endswith(f'single{dl}')) and 'restart' not in k]
            EN = {d: Dl(f'pair{dl}_{d}') - 2 * Dl(f'single{dl}') for d in DS}
            # accounting check: connected energies from totals
            tot = lambda t, key: out[f'{rule}:{t}'][key]
            ENacc = {d: (tot(f'pair{dl}_{d}', 'E_relaxed_tot') - 2 * tot(f'single{dl}', 'E_relaxed_tot')) - (tot(f'pair{dl}_{d}', 'E_fixed_tot') - 2 * tot(f'single{dl}', 'E_fixed_tot')) for d in DS}
            F = {d: Dl(f'pair{dl}_{d + 1}') - Dl(f'pair{dl}_{d}') for d in range(4, 16)}
            Facc = {d: ENacc[d + 1] - ENacc[d] for d in F}
            Ep = {int(k): v for k, v in P['E_pred'].items()}; Fp = {int(k): v for k, v in P['F_pred'].items()}
            tolE = {int(k): v for k, v in P['tolE'].items()}; tolF = {int(k): v for k, v in P['tolF'].items()}
            P3 = dict(gmax=max(v['gmax'] for v in runs), mean=max(v['mean_dev'] for v in runs), iters=max(v['iters'] for v in runs))
            P3['pass_'] = bool(P3['gmax'] <= 1e-10 and P3['mean'] <= 1e-13)
            P7 = dict(d12_20=abs(EN[12] - EN[20]), d10_22=abs(EN[10] - EN[22])); P7['pass_'] = bool(max(P7['d12_20'], P7['d10_22']) <= epsE)
            excl = set(P['excludedF'])
            P4 = {d: dict(meas=EN[d], pred=Ep[d], diff=EN[d] - Ep[d], tol=tolE[d], rel=EN[d] / Ep[d] - 1, ok=bool(abs(EN[d] - Ep[d]) <= tolE[d])) for d in range(4, 17)}
            P5 = {d: dict(meas=F[d], pred=Fp[d], diff=F[d] - Fp[d], tol=tolF[d], rel=F[d] / Fp[d] - 1, allow=P['allowF'][str(d)], ok=bool(abs(F[d] - Fp[d]) <= tolF[d]),
                          scored=d not in excl, acc=abs(F[d] - Facc[d])) for d in F}
            lab = {d: ('attractive' if F[d] > 3 * epsF else 'reversal' if F[d] < -3 * epsF else 'unresolved') for d in F}
            P6 = dict(labels=lab, pass_=bool(not any(v == 'reversal' for v in lab.values()) and all(lab[d] == 'attractive' for d in F if abs(Fp[d]) >= 3 * epsF)))
            an[rule][str(dl)] = dict(P3=P3, P7=P7, P4=dict(rows=P4, pass_=all(v['ok'] for v in P4.values())),
                                     P5=dict(rows=P5, pass_=all(v['ok'] for v in P5.values() if v['scored']), acc_max=max(v['acc'] for v in P5.values())),
                                     P6=P6, direct={d: tot(f'pair{dl}_{d}', 'E_fixed_tot') - 2 * tot(f'single{dl}', 'E_fixed_tot') for d in DS},
                                     weak_limit_rel={d: EN[d] / P['weak_limit'][str(d)] - 1 for d in range(4, 17)}, resid16=EN[16] - Ep[16])
    # P8 and P9
    p8 = {}
    for rule in 'GA':
        r = {dl: an[rule][str(dl)]['resid16'] for dl in DELTAS}; Ep16 = {dl: cal['pred'][rule][str(dl)]['E_pred']['16'] for dl in DELTAS}
        rho = {dl: r[dl] / Ep16[dl] for dl in DELTAS}
        resolved = all(abs(r[dl]) > 10 * epsE for dl in (0.01, 0.03)) and np.sign(r[0.01]) == np.sign(r[0.03])
        ratio = rho[0.01] / rho[0.03] if resolved else None
        p8[rule] = dict(resid={str(k): v for k, v in r.items()}, rho={str(k): v for k, v in rho.items()}, eps_E=epsE, resolved=bool(resolved), ratio=ratio,
                        verdict=('pass' if resolved and 0.2 <= ratio <= 0.5 else 'fail') if resolved else 'inconclusive')
    p9 = {}
    for dl in DELTAS:
        rows = {}
        for d in range(8, 17):
            mA = an['A'][str(dl)]['P4']['rows'][d]['meas']; mG = an['G'][str(dl)]['P4']['rows'][d]['meas']
            pA = cal['pred']['A'][str(dl)]['E_pred'][str(d)]; pG = cal['pred']['G'][str(dl)]['E_pred'][str(d)]
            prop = epsE / abs(mA) + epsE / abs(mG); rel = (mA / mG) / (pA / pG) - 1
            rows[d] = dict(meas=mA / mG, pred=pA / pG, rel=rel, prop=prop, ok=bool(abs(rel) <= 0.01 + prop))
        p9[str(dl)] = dict(rows=rows, pass_=all(v['ok'] for v in rows.values()))
    rs = out['G:restart0.03_8']; base = out['G:pair0.03_8']
    an['restart'] = dict(Delta_restart=rs['Delta'], Delta_base=base['Delta'], diff=abs(rs['Delta'] - base['Delta']), pass_=bool(abs(rs['Delta'] - base['Delta']) <= epsD),
                         gmax=rs['gmax'], iters=rs['iters'])
    an['P8'] = p8; an['P9'] = p9
    res['analysis'] = an; res['cpu_s'] = child + time.process_time() - c0; res['wall_s'] = time.time() - T0; save()
    summ = {r: {str(dl): dict(P3=an[r][str(dl)]['P3']['pass_'], P4=an[r][str(dl)]['P4']['pass_'], P5=an[r][str(dl)]['P5']['pass_'], P6=an[r][str(dl)]['P6']['pass_'],
                              P7=an[r][str(dl)]['P7']['pass_']) for dl in DELTAS} for r in 'GA'}
    print(json.dumps(summ, indent=1)); print('restart', an['restart']['pass_'], 'P8', {r: p8[r]['verdict'] for r in 'GA'}, 'P9', {k: v['pass_'] for k, v in p9.items()},
                                           'P1', cal['P1'], 'P2', cal['C3']['P2_pass'], 'cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
