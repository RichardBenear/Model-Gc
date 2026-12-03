"""EX-GC91: source-probe test in the counted Dirac-Kahler sea (plan spec/EX-GC91_plan.md).
Planar static mass defects (delta_m N_c (-1)^k on cells anchored at x0); N = N(x), mean fixed at 1.
Charges by Hellmann-Feynman; prediction from 90's kernel; measurement by exact minimisation of E_ren[N].
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc91.py
"""
import json, os, platform, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc87 as F, exgc90 as D
L = 32; LT = 32; M0 = 0.2; DMS = (0.4, 0.2, 0.1, 0.05); DMP = 0.05; DS = (4, 6, 8, 10, 12, 14, 16); GTOL = 1e-10; CPU_STOP = 1.8 * 3600
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC91'; OUT.mkdir(parents=True, exist_ok=True)
INC = D.incidence_block(L); TR = F.transverse(LT); KG = F.kgrid(L)
SP = sum(4 * np.sin(k / 2) ** 2 for k in KG)
ANCH = np.repeat(np.arange(L), 8); SGN = (-1.0) ** D.DEG[np.arange(8 * L) % 8]; TX = np.array([t[0] for t in D.TAUS] * L)


def rates(N, rule):
    """Cell rates r_c and their derivatives dr_c/dN_v for v = anchor (dra) and v = anchor+1 (drb)."""
    Np = np.roll(N, -1)[ANCH]; Na = N[ANCH]
    if rule == 'G':
        ext = np.sqrt(Na * Np); r = np.where(TX == 1, ext, Na); dra = np.where(TX == 1, 0.5 * ext / Na, 1.0); drb = np.where(TX == 1, 0.5 * ext / Np, 0.0)
    else:
        r = np.where(TX == 1, 0.5 * (Na + Np), Na); dra = np.where(TX == 1, 0.5, 1.0); drb = np.where(TX == 1, 0.5, 0.0)
    return r, dra, drb


def weights(N, rule, defects):
    r, dra, drb = rates(N, rule); u, lo = INC['U'], INC['Lo']; k = D.DEG[lo % 8]
    w = np.zeros(len(u)); dwu = np.zeros(len(u)); dwl = np.zeros(len(u))       # dw/dr_u, dw/dr_l
    for kk in range(3):
        s = k == kk
        for cf, pu, pl in D.entry_monos(kk, 'G'):
            t = cf * r[u[s]] ** pu * r[lo[s]] ** pl; w[s] += t; dwu[s] += t * pu / r[u[s]]; dwl[s] += t * pl / r[lo[s]]
    mc = M0 + sum(dm * (ANCH == x0) for x0, dm in defects)
    return w, mc * r * SGN, (r, dra, drb, dwu, dwl, mc)


def eps_lno(N):
    g = N[:, None] ** 4 * SP.ravel()[None, :] + N[:, None] ** 2 * M0 ** 2; om = np.sqrt(g)
    e = -4 * om.sum(1) / L ** 3
    dom = np.where(om > 0, (4 * N[:, None] ** 3 * SP.ravel()[None, :] + 2 * N[:, None] * M0 ** 2) / (2 * np.where(om > 0, om, 1)), 0)
    return e, -4 * dom.sum(1) / L ** 3


def energy(N, rule, defects, grad=True):
    w, mass, aux = weights(N, rule, defects); E = 0.0; S = np.zeros(len(w)); Dg = np.zeros(8 * L)
    u, lo = INC['U'], INC['Lo']
    for (ky, kz), c in TR:
        H = D.assemble(L, INC, w, mass, ky, kz)
        if not grad:
            e = np.linalg.eigvalsh(H); E += c * e[e < 0].sum(); continue
        e, V = np.linalg.eigh(H); Vo = V[:, e < 0]; E += c * e[e < 0].sum(); P = Vo @ Vo.conj().T
        ph = np.where(INC['K'] == 1, np.exp(1j * ky) - 1, np.where(INC['K'] == 2, np.exp(1j * kz) - 1, 1.0))
        S += c * 2 * np.real(INC['C'] * ph * P[lo, u]); Dg += c * np.real(np.diag(P))
    el, del_ = eps_lno(N); E -= LT ** 2 * el.sum()
    if not grad: return E
    r, dra, drb, dwu, dwl, mc = aux; g = np.zeros(L)
    for cells, dw in ((u, dwu), (lo, dwl)):                      # d/dr of entry weights -> d/dN via cell-rate derivatives
        np.add.at(g, ANCH[cells], S * dw * dra[cells]); np.add.at(g, (ANCH[cells] + 1) % L, S * dw * drb[cells])
    dm = mc * SGN * Dg; np.add.at(g, ANCH, dm * dra); np.add.at(g, (ANCH + 1) % L, dm * drb)
    g -= LT ** 2 * del_
    return E, g


def kernel_inv(Pi):
    """A^{-1} applied to vectors (zero mode removed): A = LT^2 circulant with eigenvalues Pi(k)."""
    lam = np.zeros(L); lam[1:] = [Pi[min(j, L - j)] for j in range(1, L)]
    return lambda v: np.real(np.fft.ifft(np.where(lam > 0, np.fft.fft(v) / np.where(lam > 0, LT ** 2 * lam, 1), 0)))


def minimise(rule, defects, Pi, maxit=60):
    Ainv = kernel_inv(Pi); N = np.ones(L); hist = []
    for it in range(maxit):
        E, g = energy(N, rule, defects); gp = g - g.mean(); hist.append(float(np.abs(gp).max()))
        if hist[-1] < GTOL: break
        N = N - Ainv(gp); N += 1 - N.mean()
    return dict(E=E, N=N.tolist(), gmax=hist[-1], iters=it + 1, hist=hist, mean_dev=float(abs(N.mean() - 1)))


def job(args):
    rule, tag, defects, Pi = args; t0 = time.process_time()
    if tag.startswith('fix'):
        out = dict(E=energy(np.ones(L), rule, defects, grad=False))
    else:
        out = minimise(rule, defects, Pi)
    out.update(rule=rule, tag=tag, defects=defects, cpu=time.process_time() - t0); return out


def predict(qs, qp, Pi):
    lam = np.array([Pi[min(j, L - j)] for j in range(1, L)]); a = np.fft.fft(qs)[1:]; b = np.fft.fft(qp)[1:]
    return float(-np.sum(np.real(np.conj(a) * b) / lam) / (L * LT ** 2))


def main():
    T0 = time.time(); c0 = time.process_time(); child = 0.0
    res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__))
    save = lambda: (OUT / 'EX-GC91_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    d90 = json.loads((OUT.parent / 'EX-GC90' / 'EX-GC90_results.json').read_text())
    PiG = {r['j']: r['Pi_ren'] for r in d90['rows'] if r['rule'] == 'G' and r['m'] == M0 and r['L'] == L}
    assert sorted(PiG) == list(range(1, 17))
    pool = Pool(int(os.environ.get('MODELG_WORKERS', 4)))
    # arithmetic-rule kernel, all axial modes, computed before any interaction
    rowsA = pool.map(D.task, [('A', M0, L, j) for j in range(1, 17)]); child += sum(r['cpu'] for r in rowsA)
    PiA = {r['j']: r['Pi_ren'] for r in rowsA}; res['PiA'] = PiA; res['PiG'] = PiG
    # check: the analytic gradient against finite differences (one profile, one defect)
    Nt = 1 + 0.01 * np.cos(2 * np.pi * np.arange(L) / L) + 0.004 * np.sin(6 * np.pi * np.arange(L) / L)
    E, g = energy(Nt, 'G', [(0, 0.1)]); h = 1e-5; fd = []
    for v in (0, 1, 7):
        e1 = np.zeros(L); e1[v] = h; fd.append((energy(Nt + e1, 'G', [(0, 0.1)], False) - energy(Nt - e1, 'G', [(0, 0.1)], False)) / (2 * h))
    res['grad_check'] = dict(analytic=[float(g[v]) for v in (0, 1, 7)], fd=fd); print('grad check', res['grad_check'], flush=True)
    # charges (Hellmann-Feynman at N = 1) and predictions, both rules
    pred = {}
    for rule, Pi in (('G', PiG), ('A', PiA)):
        qs = {dm: energy(np.ones(L), rule, [(0, dm)])[1] for dm in DMS}; qp = energy(np.ones(L), rule, [(0, DMP)])[1]
        q0 = energy(np.ones(L), rule, [])[1]
        lin = np.polyfit(DMS, np.array([qs[dm] / dm for dm in DMS]), 1)[1]                  # q_s / dm, linear limit (per x)
        p = {}
        for d in DS + (20,):
            qpd = np.roll(qp, d); p[d] = dict(full=predict(lin, qpd, Pi), longwave=predict(lin, qpd, {j: 4.85851 * 4 * np.sin(np.pi * j / L) ** 2 for j in range(1, 17)}) if rule == 'G' else None)
        pred[rule] = dict(q_lin_per_dm=lin.tolist(), qp=qp.tolist(), q_none_max=float(np.abs(q0).max()),
                          Qs_lin=float(lin.sum()), Qp=float(qp.sum()), S4=float(np.abs(qs[0.05] / 0.05 - lin).max() / np.abs(lin).max()),
                          qs={str(k): v.tolist() for k, v in qs.items()}, pred_per_dms=p)
        print(rule, 'Q_lin', lin.sum(), 'Qp', qp.sum(), 'S4', pred[rule]['S4'], 'q_none', pred[rule]['q_none_max'], flush=True)
    res['prediction'] = pred; save()
    # interaction runs
    jobs = []
    for rule, Pi in (('G', PiG), ('A', PiA)):
        jobs.append((rule, 'none', [], Pi)); jobs.append((rule, 'fix_none', [], Pi))
        for dset in ([(0, DMP)],):
            jobs.append((rule, 'probe', dset, Pi)); jobs.append((rule, 'fix_probe', dset, Pi))
        for dm in DMS:
            jobs.append((rule, f'src{dm}', [(0, dm)], Pi)); jobs.append((rule, f'fix_src{dm}', [(0, dm)], Pi))
            for d in DS + (20,):
                jobs.append((rule, f'both{dm}_{d}', [(0, dm), (d, DMP)], Pi)); jobs.append((rule, f'fix_both{dm}_{d}', [(0, dm), (d, DMP)], Pi))
    # probe moved one site for the force: d+1 for d = 4..15 needs E at all d in 4..16 (have even d); add odd d
    for rule, Pi in (('G', PiG), ('A', PiA)):
        for dm in DMS:
            for d in (5, 7, 9, 11, 13, 15):
                jobs.append((rule, f'both{dm}_{d}', [(0, dm), (d, DMP)], Pi)); jobs.append((rule, f'fix_both{dm}_{d}', [(0, dm), (d, DMP)], Pi))
    out = {}; stopped = False
    for r in pool.imap_unordered(job, jobs):
        out[f"{r['rule']}:{r['tag']}"] = r; child += r['cpu']
        if len(out) % 20 == 0:
            print(f'{len(out)}/{len(jobs)} cpu {child + time.process_time() - c0:.0f}s wall {time.time() - T0:.0f}s', flush=True); res['runs'] = out; save()
        if child + time.process_time() - c0 > CPU_STOP: stopped = True; pool.terminate(); break
    pool.close(); res['runs'] = out; res['stopped_at_cap'] = stopped; save()
    if stopped: print('STOPPED at CPU cap'); return
    # analysis
    an = {}
    for rule in ('G', 'A'):
        E = lambda t: out[f'{rule}:{t}']['E']
        dd = sorted(set(DS + (20, 5, 7, 9, 11, 13, 15)))
        EN = {}; ED = {}
        for dm in DMS:
            for d in dd:
                Ei = E(f'both{dm}_{d}') - E(f'src{dm}') - E('probe') + E('none')
                Ed = E(f'fix_both{dm}_{d}') - E(f'fix_src{dm}') - E('fix_probe') + E('fix_none')
                EN[(dm, d)] = Ei - Ed; ED[(dm, d)] = Ed
        rows = {}
        for d in dd:
            y = np.array([EN[(dm, d)] / dm for dm in DMS]); c1 = np.polyfit(DMS, y, 1)
            pr = pred[rule]['pred_per_dms'].get(d, {}).get('full') if d in pred[rule]['pred_per_dms'] else predict(np.array(pred[rule]['q_lin_per_dm']), np.roll(np.array(pred[rule]['qp']), d), PiG if rule == 'G' else PiA)
            rows[d] = dict(EN_per_dms={str(dm): EN[(dm, d)] / dm for dm in DMS}, direct_per_dms={str(dm): ED[(dm, d)] / dm for dm in DMS},
                           intercept=float(c1[1]), pred=pr, rel=float(c1[1] / pr - 1), lw=pred[rule]['pred_per_dms'].get(d, {}).get('longwave'))
        force = {d: dict(meas=rows[d + 1]['intercept'] - rows[d]['intercept'], pred=rows[d + 1]['pred'] - rows[d]['pred']) for d in range(4, 16)}
        for d in force: force[d]['rel'] = force[d]['meas'] / force[d]['pred'] - 1
        an[rule] = dict(rows={str(k): v for k, v in rows.items()}, force={str(k): v for k, v in force.items()},
                        S5=max(abs(rows[d]['rel']) for d in DS), S6=all(rows[d]['intercept'] < 0 for d in DS) and all(force[d]['meas'] > 0 for d in range(4, 16)),
                        S7=max(abs(force[d]['rel']) for d in range(4, 16)), S3=abs(rows[20]['intercept'] / rows[12]['intercept'] - 1),
                        S1=max(v['gmax'] for k, v in out.items() if k.startswith(rule + ':') and 'gmax' in v),
                        S2=max(v['mean_dev'] for k, v in out.items() if k.startswith(rule + ':') and 'mean_dev' in v),
                        iters=max(v['iters'] for k, v in out.items() if k.startswith(rule + ':') and 'iters' in v))
    # S8: ratio at matched normalised charge
    s8 = {}
    for d in DS:
        nm = {r: an[r]['rows'][str(d)]['intercept'] / (pred[r]['Qs_lin'] * pred[r]['Qp']) for r in ('G', 'A')}
        npd = {r: an[r]['rows'][str(d)]['pred'] / (pred[r]['Qs_lin'] * pred[r]['Qp']) for r in ('G', 'A')}
        s8[d] = dict(meas=nm['A'] / nm['G'], pred=npd['A'] / npd['G'], rel=(nm['A'] / nm['G']) / (npd['A'] / npd['G']) - 1)
    an['S8'] = {str(k): v for k, v in s8.items()}; an['S8max'] = max(abs(v['rel']) for v in s8.values())
    res['analysis'] = an; res['cpu_s'] = child + time.process_time() - c0; res['wall_s'] = time.time() - T0; save()
    print(json.dumps({r: {k: an[r][k] for k in ('S1', 'S2', 'S3', 'S5', 'S6', 'S7', 'iters')} for r in ('G', 'A')}, indent=1, default=float))
    print('S8', an['S8max'], 'cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
