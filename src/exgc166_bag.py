"""EX-GC166 Stage C: thin-wall bag energies with exact (determinant) and gradient-expansion wall tensions.
Reads exgc166_A.json, exgc166_B.json. Our construction. -> results/EX-GC166/exgc166_C.json"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline, RegularGridInterpolator
from scipy.optimize import minimize
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC166'
A = json.loads((D / 'exgc166_A.json').read_text())
Bj = json.loads((D / 'exgc166_B.json').read_text())
T = A['t']
NF = (1, 2, 4, 8)
RG = np.geomspace(1.5, 80, 60)
WS, THIN, RP, LX = Bj['ws'], np.array(Bj['theta_in']), Bj['Rp'], Bj['Lx']


def tables(n):
    rows = sorted([r for r in A['Z'] if r['n'] == n], key=lambda r: r['theta'])
    return CubicSpline([r['theta'] for r in rows], [r['Z'] for r in rows]), CubicSpline(A['thetaV'], A['V'][str(n)])


def sigma_GE(n, w, th_in, Zs, Vs):
    x = np.arange(LX) - (LX - 1) / 2
    f = 1 / (1 + np.exp(np.clip((np.abs(x) - RP) / w, -60, 60)))
    th = np.pi - (np.pi - th_in) * f
    dth = (np.pi - th_in) * f * (1 - f) / w
    tot = np.sum(0.5 * Zs(th) * dth ** 2 + Vs(th))
    return 0.5 * (tot - 2 * RP * float(Vs(th_in)))


def eps0(n, R, w, th_in, solver='fd'):
    minf = 2 * T * np.sin(np.pi / (2 * n))
    rmax = R + 12 * w + 25 / minf
    r = np.linspace(rmax / 1200, rmax, 1200)
    th, _ = B5.profile(r, R, w, th_in)
    m = 2 * T * np.sin(th / (2 * n))
    if solver == 'fd':
        try:
            return B5.fd_e0(r, m, minf)
        except Exception:          # ARPACK non-convergence: fall back to shooting (counted in out['fallbacks'])
            FALLBACK.append((n, R, w, th_in))
    return B5.dirac_e0(r, m, minf)


FALLBACK = []


def main():
    t0 = time.process_time()
    out = dict(rows=[], tension=[])
    for n in (4, 8, 16):
        Zs, Vs = tables(n)
        minf = 2 * T * np.sin(np.pi / (2 * n))
        sx = np.zeros((len(WS), len(THIN))); sg = np.zeros_like(sx); dV = np.zeros(len(THIN))
        for r in Bj['rows']:
            if r['n'] != n: continue
            i, j = WS.index(r['w']), int(np.argmin(abs(THIN - r['theta_in'])))
            sx[i, j], dV[j] = r['sigma'], r['dV']
        for i, w in enumerate(WS):
            for j, th in enumerate(THIN):
                sg[i, j] = sigma_GE(n, w, th, Zs, Vs)
                out['tension'].append(dict(n=n, w=w, theta_in=float(th), sigma_exact=sx[i, j], sigma_GE=sg[i, j],
                                           dV_det=dV[j], dV_closed=float(Vs(th))))
        e0 = np.array([[[eps0(n, R, w, th) for R in RG] for th in THIN] for w in WS])
        lnth = np.log(THIN)
        for kind, sig in (('exact', sx), ('GE', sg)):
            itp = RegularGridInterpolator((WS, lnth), sig)
            dVs = CubicSpline(lnth, dV)
            for N in NF:
                best = None
                for i, w in enumerate(WS):
                    for j, th in enumerate(THIN):
                        E = N * e0[i, j] + n * (4 * np.pi * RG ** 2 * sig[i, j] + 4 * np.pi / 3 * RG ** 3 * dV[j])
                        k = int(np.argmin(E))
                        if best is None or E[k] < best[0]:
                            best = (E[k], RG[k], w, th)
                if best[1] >= RG[-1] * 0.999:      # runaway (interior twist lowers vacuum energy): no refinement
                    row = dict(n=n, N=N, kind=kind, m_inf=minf, E=float(best[0]), ratio=float(best[0]) / (N * minf),
                               R=float(best[1]), w=best[2], theta_in=float(best[3]), eps0=None,
                               node=dict(E=float(best[0]), R=float(best[1]), w=best[2], theta_in=float(best[3])),
                               R_at_grid_edge=True)
                    out['rows'].append(row); print(n, N, kind, 'runaway', row['ratio'], flush=True)
                    continue
                def Ef(p):
                    if not (np.log(RG[0]) <= p[0] <= np.log(RG[-1])):
                        return 1e3 * N * minf
                    R, w, lt = np.exp(p[0]), np.clip(p[1], WS[0], WS[-1]), np.clip(p[2], lnth[0], lnth[-1])
                    pen = 1e3 * minf * ((p[1] - w) ** 2 + (p[2] - lt) ** 2)
                    s_ = float(itp([w, lt])[0])
                    return N * eps0(n, R, w, np.exp(lt)) + n * (4 * np.pi * R * R * s_ + 4 * np.pi / 3 * R ** 3 * float(dVs(lt))) + pen
                res = minimize(Ef, [np.log(best[1]), best[2], np.log(best[3])], method='Nelder-Mead',
                               options=dict(xatol=1e-3, fatol=1e-8 * N * minf, maxiter=300))
                R, w, lt = np.exp(res.x[0]), float(np.clip(res.x[1], WS[0], WS[-1])), float(np.clip(res.x[2], lnth[0], lnth[-1]))
                row = dict(n=n, N=N, kind=kind, m_inf=minf, E=float(res.fun), ratio=float(res.fun) / (N * minf),
                           R=R, w=w, theta_in=float(np.exp(lt)), eps0=eps0(n, R, w, np.exp(lt)),
                           node=dict(E=float(best[0]), R=float(best[1]), w=best[2], theta_in=float(best[3])),
                           R_at_grid_edge=bool(best[1] >= RG[-1] * 0.999))
                out['rows'].append(row)
                print(n, N, kind, round(row['ratio'], 5), round(R, 2), w, round(row['theta_in'] / np.pi, 4),
                      'edge' if row['R_at_grid_edge'] else '', flush=True)
    # G6: fd vs shooting at the best bound exact optimum (n 16, N 8 if bound, else lowest ratio among exact)
    ex = [r for r in out['rows'] if r['kind'] == 'exact' and not r['R_at_grid_edge']]
    b = min(ex, key=lambda r: r['ratio'])
    fd, sh = eps0(b['n'], b['R'], b['w'], b['theta_in']), eps0(b['n'], b['R'], b['w'], b['theta_in'], 'shoot')
    out['G6'] = dict(at=dict(n=b['n'], N=b['N'], R=b['R'], w=b['w'], theta_in=b['theta_in']), fd=fd, shoot=sh,
                     rel=abs(fd - sh) / sh)
    out['fallbacks'] = FALLBACK
    out['cpu_s'] = time.process_time() - t0
    (D / 'exgc166_C.json').write_text(json.dumps(out, indent=1))
    print('G6', out['G6'], 'cpu', out['cpu_s'])


if __name__ == '__main__':
    main()
