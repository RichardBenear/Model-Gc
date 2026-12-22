"""EX-GC167 driver. python src/exgc167_run.py 1 [n]   (free-profile optima for rho in RHOS, N = 8 and 4)
                    python src/exgc167_run.py 2 [n]   (exact slab with the rho = 1 optimum's shape, Lx 240 / 320)
                    python src/exgc167_run.py 3       (kernel geometry factor, rho_eff, final optimum, stability, gates)
Outputs results/EX-GC167/exgc167_s{1,2,3}_n{n}.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc167 as P

D = P.D
RHOS = (1.0, 0.95, 0.90, 0.85)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)


def fermi_start(b, N, rho):
    best = None
    for w in (6, 8, 10, 12, 14, 16):
        for thp in (0.0625, 0.125, 0.25, 0.375, 0.5):
            for R in (8, 12, 16, 20, 24, 28, 32):
                v = P.fermi_nodes(R, w, thp * np.pi)
                e = b.energy(v, N, rho) / (N * b.minf)
                if best is None or e < best[0]:
                    best = (e, R, w, thp, v)
    return best


def stage1(n):
    t0 = time.process_time()
    b = P.Bag(n)
    out = meta(); out.update(n=n, m_inf=b.minf, RK=P.RK.tolist(), rows=[])
    for rho in RHOS:
        for N in (8, 4):
            e, R, w, thp, v = fermi_start(b, N, rho)
            o = b.optimize(v, N, rho)
            o.update(rho=rho, N=N, fermi_start=dict(ratio=e, R=R, w=w, theta_c_over_pi=thp), shape=P.shape_info(o['vals']))
            out['rows'].append(o)
            print(n, rho, N, round(e, 6), '->', round(o['ratio'], 6), o['shape'], o['nit'], flush=True)
    out['cpu_s'] = time.process_time() - t0
    (D / f'exgc167_s1_n{n}.json').write_text(json.dumps(out, indent=1))


def stage2(n):
    t0 = time.process_time()
    s1 = json.loads((D / f'exgc167_s1_n{n}.json').read_text())
    v = next(r['vals'] for r in s1['rows'] if r['rho'] == 1.0 and r['N'] == 8)
    out = meta(); out.update(n=n, shape='rho=1 N=8 optimum')
    out['Lx240'] = P.slab_rho(n, v, 240)
    print(out['Lx240'], flush=True)
    if n == 16:
        out['Lx320'] = P.slab_rho(n, v, 320)
        print(out['Lx320'], flush=True)
    out['cpu_s'] = time.process_time() - t0
    (D / f'exgc167_s2_n{n}.json').write_text(json.dumps(out, indent=1))


def thinwall_checks():
    """G1: GC166 baseline from records, and the desk spherical-potential correction re-optimized with w <= 6."""
    import exgc166_bag as C
    from scipy.interpolate import CubicSpline, RegularGridInterpolator
    from scipy.optimize import minimize
    n, N = 16, 8
    minf = P.minf_of(n); F = N * minf
    rec = next(r for r in C.json.loads((C.D / 'exgc166_C.json').read_text())['rows']
               if r['n'] == 16 and r['N'] == 8 and r['kind'] == 'exact')
    Zs, Vs = C.tables(n)
    WS, THIN = C.WS, C.THIN
    sx = np.zeros((len(WS), len(THIN))); dV = np.zeros(len(THIN))
    for r in C.Bj['rows']:
        if r['n'] != n: continue
        i, j = WS.index(r['w']), int(np.argmin(abs(THIN - r['theta_in']))); sx[i, j], dV[j] = r['sigma'], r['dV']
    lnth = np.log(THIN); itp = RegularGridInterpolator((WS, lnth), sx); dVs = CubicSpline(lnth, dV)
    def corrV(R, w, th):
        x = np.linspace(-R, 30 * w, 100001); r = R + x
        f = 1 / (1 + np.exp(np.clip(x / w, -60, 60))); t = np.pi - (np.pi - th) * f
        dVin = float(Vs(th))
        xx = np.linspace(-40 * w, 40 * w, 200001); ff = 1 / (1 + np.exp(xx / w)); tt = np.pi - (np.pi - th) * ff
        planV = np.trapezoid(Vs(tt) - np.where(xx < 0, dVin, 0), xx)
        return n * (4 * np.pi * np.trapezoid(r ** 2 * Vs(t), x) - 4 * np.pi / 3 * R ** 3 * dVin - 4 * np.pi * R ** 2 * planV)
    def E(p, corr):
        R, w, lt = np.exp(p[0]), p[1], p[2]
        if not (1 <= w <= 6 and lnth[0] <= lt <= lnth[-1] and 1.5 < R < 80): return 10 * F
        th = np.exp(lt)
        e = N * C.eps0(n, R, w, th) + n * (4 * np.pi * R * R * float(itp([w, lt])[0]) + 4 * np.pi / 3 * R ** 3 * float(dVs(lt)))
        return e + (corrV(R, w, th) if corr else 0.0)
    base = E([np.log(rec['R']), rec['w'], np.log(rec['theta_in'])], False) / F
    c166 = corrV(rec['R'], rec['w'], rec['theta_in']) / F
    best = min(((E([np.log(R), w, np.log(th)], True), R, w, th) for w in WS for th in THIN for R in (12, 16, 20, 24, 30)))
    res = minimize(E, [np.log(best[1]), best[2], np.log(best[3])], args=(True,), method='Nelder-Mead',
                   options=dict(xatol=1e-3, fatol=1e-9))
    return dict(record_ratio=rec['ratio'], recomputed_ratio=base, spherical_V_correction=c166,
                reoptimized_w_le_6=float(res.fun / F), at=dict(R=float(np.exp(res.x[0])), w=float(res.x[1]),
                theta_in_over_pi=float(np.exp(res.x[2]) / np.pi)))


def stage3():
    t0 = time.process_time()
    out = meta()
    out['G1'] = thinwall_checks(); print('G1', out['G1'], flush=True)
    s1 = json.loads((D / 'exgc167_s1_n16.json').read_text())
    s2 = json.loads((D / 'exgc167_s2_n16.json').read_text())
    K = json.loads((D / 'exgc167_kernel.json').read_text())
    b = P.Bag(16)
    row1 = next(r for r in s1['rows'] if r['rho'] == 1.0 and r['N'] == 8)
    v1 = np.array(row1['vals'])
    geo = [P.geometry(v1, run, float(b.Zs(run['theta0']))) for run in K['runs']]
    out['geometry'] = geo; print('geo', geo, flush=True)
    g31 = [x['g'] for x in geo if x['k'] == 31]
    gm = float(np.mean(g31))
    rho_pl = s2['Lx240']['rho_pl']
    rho_eff = rho_pl * gm
    out.update(rho_pl=rho_pl, g_mean=gm, g_min=min(g31), g_max=max(g31), rho_eff=rho_eff)
    def B_at(rho, N=8):
        start = min((r for r in s1['rows'] if r['N'] == N), key=lambda r: abs(r['rho'] - rho))['vals']
        o = b.optimize(start, N, rho)
        return 1 - o['ratio'], o
    Beff, oeff = B_at(rho_eff)
    veff = np.array(oeff['vals'])
    out['main'] = dict(B=Beff, ratio=oeff['ratio'], shape=P.shape_info(veff), vals=oeff['vals'], nit=oeff['nit'])
    print('main', out['main'], flush=True)
    Bhi, _ = B_at(rho_pl * max(g31)); Blo, _ = B_at(rho_pl * min(g31))
    # rho_pl of the rho_eff shape (exact slab, Lx 240, cached uniform table)
    # cost deviation: 12-point uniform table (not 23); checked by re-evaluating the rho = 1 shape with it
    sl = P.slab_rho(16, veff, 240, Vtab=np.pi * np.linspace(1 / 64, 1, 12))
    chk = P.slab_rho(16, v1, 240, Vtab=sl['Vtab'])
    out['table12_check'] = dict(rho_pl_23=rho_pl, rho_pl_12=chk['rho_pl'], Wslab_23=s2['Lx240']['Wslab'],
                                Wslab_12run=chk['Wslab'])
    print('table check', out['table12_check'], flush=True)
    Bsh, _ = B_at(sl['rho_pl'] * gm)
    out['slab_rho_eff_shape'] = {k: v for k, v in sl.items() if k != 'Vtab'}
    out['Vtab240'] = sl['Vtab']
    print('slab eff', out['slab_rho_eff_shape'], flush=True)
    # gates
    F = 8 * b.minf
    e_fd = b.parts(veff)[0]; e_sh = b.parts(veff, solver='shoot')[0]
    b2 = P.Bag(16, nr=2400)
    E1, E2 = b.energy(veff, 8, rho_eff) / F, b2.energy(veff, 8, rho_eff) / F
    G3 = abs(s2['Lx240']['rho_pl'] - s2['Lx320']['rho_pl']) / s2['Lx320']['rho_pl']
    gpi31 = next(x for x in geo if x['k'] == 31 and abs(x['theta0'] - np.pi) < 1e-12)
    gpi21 = next(x for x in geo if x['k'] == 21)
    G4 = max(abs(gpi31['r_sph'] - gpi21['r_sph']) / gpi31['r_sph'], abs(gpi31['r_pl'] - gpi21['r_pl']) / gpi31['r_pl'])
    G7 = [dict(theta0=run['theta0'], Pi0=run['Pi0'], V2=float(b.Vs(run['theta0'], 2)),
               rel=abs(run['Pi0'] - float(b.Vs(run['theta0'], 2))) / abs(float(b.Vs(run['theta0'], 2)))) for run in K['runs'] if run['k'] == 31]
    out['gates'] = dict(G3=G3, G4=G4, G4_tail=max(max(x['tail'].values()) for x in geo), G5=abs(e_fd - e_sh) / e_sh,
                        G6=abs(E1 - E2), G7=G7)
    u_g = abs(Bhi - Blo) / 2
    u_shape = abs(Bsh - Beff)
    u_num = abs(E1 - E2)                     # G6 spread; G3 enters through rho: dB/drho * rho_eff * G3
    dBdrho = (Bhi - Blo) / (rho_pl * (max(g31) - min(g31))) if max(g31) != min(g31) else 0.0
    u_num += abs(dBdrho) * rho_eff * G3
    u = u_g + u_shape + u_num
    out['u'] = dict(u=u, geometry=u_g, shape=u_shape, numerical=u_num, B_hi=Bhi, B_lo=Blo, B_shape=Bsh, dBdrho=dBdrho)
    print('u', out['u'], flush=True)
    # stability: Hessian over active nodes, one-sided checks for pinned nodes; scaling
    h = 2e-3
    act = [k for k in range(P.NFREE) if veff[k] < np.pi - 0.02 and veff[k] > P.TH_MIN + 0.02]
    f = lambda v: b.energy(v, 8, rho_eff) / F
    f0 = f(veff)
    H = np.zeros((len(act), len(act)))
    for a, i in enumerate(act):
        for c, j in enumerate(act[a:], start=a):
            def fv(si, sj):
                v = veff.copy(); v[i] += si * h; v[j] += sj * h; return f(v)
            H[a, c] = H[c, a] = (fv(1, 1) - fv(1, -1) - fv(-1, 1) + fv(-1, -1)) / (4 * h * h)
    ev = np.linalg.eigvalsh(H)
    pinned = []
    for k in range(P.NFREE):
        if k in act: continue
        v = veff.copy(); v[k] += -h if veff[k] >= np.pi - 0.02 else h
        pinned.append(dict(node=k, theta=float(veff[k]), dE_inward=float(f(v) - f0)))
    sc = {str(s): float(b.energy(veff, 8, rho_eff, scale=s) / F - f0) for s in (0.8, 0.98, 1.02, 1.25)}
    out['stability'] = dict(active=act, hess_eigs=ev.tolist(), pinned=pinned, scaling=sc,
                            d2E_dlambda2=(sc['0.98'] + sc['1.02']) / 0.02 ** 2)
    print('stab', out['stability'], flush=True)
    # fission at rho_eff
    B4, o4 = B_at(rho_eff, 4)
    out['fission'] = dict(E8=oeff['ratio'] * 8 * b.minf, E4=o4['ratio'] * 4 * b.minf, ratio4=o4['ratio'])
    # B(rho) table
    out['B_of_rho'] = {str(r['rho']): 1 - r['ratio'] for r in s1['rows'] if r['N'] == 8}
    out['cpu_s'] = time.process_time() - t0
    (D / 'exgc167_s3_n16.json').write_text(json.dumps(out, indent=1))
    print('done', out['cpu_s'])


if __name__ == '__main__':
    st = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    stage3() if st == '3' else {'1': stage1, '2': stage2}[st](n)
