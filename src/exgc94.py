"""EX-GC94 Stage A: smoothed mass sources in the counted Dirac-Kahler sea, linear-response monopole screen
(plan spec/EX-GC94_plan.md, implementation notes included). Benchmarks B1-B4 gate the screen.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc94.py
"""
import json, math, os, platform, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc90 as D, exgc93_sea as S, exgc94_lr as LR

M0 = 0.2; LS = [32, 24, 16, 10, 8]; SIGMAS = [0.0, 0.5, 0.75, 1.0, 1.5, 2.0]
RAYS = {'axis': (1, 0, 0), 'face': (1, 1, 0), 'body': (1, 1, 1)}
EPS_F = {8: 4.2e-10, 10: 5.6e-10}
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC94'; PART = OUT / 'partial'
PART.mkdir(parents=True, exist_ok=True)
CAL93 = ROOT / 'results/EX-GC93/EX-GC93_calibration.json'


def kernel_job(L):
    f = PART / f'kernel_L{L}.npz'
    if f.exists(): return L, 0.0
    c0 = time.process_time(); E = LR.Engine(L, LR.Local(M0), M0); ah, Ph, nrep = E.class_grids()
    np.savez(f, ah=ah, Ph=Ph, nrep=nrep, e2=E.e2); return L, time.process_time() - c0


class SeaW(S.Sea):
    """93's sea with a per-cell mass increment (cells in exgc90.cells3 order)."""
    def hamiltonian(self, N, defects=()):
        H, r, w, mc = super().hamiltonian(N)
        if len(defects):
            H[np.arange(self.n), np.arange(self.n)] += defects * r * (-1.0) ** self.deg; mc = mc + defects
        return H, r, w, mc


def fd_job(sigma):
    """First-order charge of a source at L = 8 by full diagonalisation: +-h central differences of the HF gradient,
    h = 1e-3, 5e-4, 2.5e-4, two-level Richardson."""
    c0 = time.process_time(); L = 8; sea = SeaW(L, M0); cl = D.cells3(L); _, w = LR.gaussian_source(L, sigma)
    dmc = np.array([w[D.TI[t]][nv] for nv, t in cl]); one = np.ones((L,) * 3)
    G = [(sea.energy(one, h * dmc)[1] - sea.energy(one, -h * dmc)[1]) / (2 * h) for h in (1e-3, 5e-4, 2.5e-4)]
    R1 = [(4 * G[1] - G[0]) / 3, (4 * G[2] - G[1]) / 3]; q = (16 * R1[1] - R1[0]) / 15
    return sigma, q, float(np.abs(R1[1] - q).max() / np.abs(q).max()), time.process_time() - c0


def lam(L):
    p = 2 * np.pi * np.arange(L) / L; s2 = 4 * np.sin(p / 2) ** 2
    return s2[:, None, None] + s2[None, :, None] + s2[None, None, :]


def green(den):
    """E(r) per unit |q_hat|^2 weight: returns function of the weight w(k) -> E field = -ifft(w/den), k = 0 dropped."""
    inv = np.where(den != 0, 1 / np.where(den != 0, den, 1), 0.0); inv[0, 0, 0] = 0
    return lambda wk: -np.real(np.fft.ifftn(wk * inv))


def ray_forces(Efield, L):
    out = {}
    for nm, u in RAYS.items():
        u = np.array(u); n = np.linalg.norm(u); E = [Efield[tuple((s * u) % L)] for s in range(L // 2 + 1)]
        out[nm] = dict(r=[(s + 0.5) * n for s in range(1, L // 2)], dE=[E[s + 1] - E[s] for s in range(1, L // 2)],
                       F=[(E[s + 1] - E[s]) / n for s in range(1, L // 2)])
    return out


def interp(r, rs, Fs):
    if r < rs[0] - 1e-12 or r > rs[-1] + 1e-12: return None
    return float(np.interp(r, rs, Fs))


def screen_one(L, sigma, ah, Ph, G256, K):
    sh, w = LR.gaussian_source(L, sigma); qh = (Ph * sh).sum(0); q = np.real(np.fft.ifftn(qh)); Q = float(np.real(qh[0, 0, 0]))
    lm = lam(L); gK = green(ah); gP = green(K * lm)
    PK = ray_forces(gK(np.abs(qh) ** 2), L); MK = ray_forces(gK(Q ** 2 + 0 * lm), L)
    PP = ray_forces(gP(np.abs(qh) ** 2), L); MP = ray_forces(gP(Q ** 2 + 0 * lm), L)
    alt = (-1.0) ** np.add.outer(np.add.outer(np.arange(L), np.arange(L)), np.arange(L))
    rec = dict(L=L, sigma=sigma, Q=Q, sum_abs_q=float(np.abs(q).sum()), frac=float(abs(Q) / np.abs(q).sum()),
               alt_frac=float(abs((q * alt).sum()) / np.abs(q).sum()), q_max=float(np.abs(q).max()),
               w_sum=float(w.sum()), rays={})
    for nm, u in RAYS.items():
        n = np.linalg.norm(u); steps = []
        for i, s in enumerate(range(1, L // 2)):
            r = PK[nm]['r'][i]; Fpk = PK[nm]['F'][i]; Fmk = MK[nm]['F'][i]; Fmp = MP[nm]['F'][i]
            ua = np.array(u); Fmp256 = (G256[tuple((s + 1) * ua)] - G256[tuple(s * ua)]) / n * Q ** 2 / K
            W1 = abs(Fpk / Fmk - 1) <= 0.02
            others = [interp(r, PK[o]['r'], PK[o]['F']) for o in RAYS if o != nm]
            W2 = all(x is not None and abs(x / Fpk - 1) <= 0.02 for x in others)
            W3 = abs(Fmp / Fmp256 - 1) <= 0.05; W4 = Fpk > 0
            W5 = (0.01 * abs(PK[nm]['dE'][i]) >= 30 * EPS_F[L]) if L in EPS_F else None
            ok = W1 and W2 and W3 and W4 and (W5 if L in EPS_F else True)
            steps.append(dict(s=s, r=r, F_PK=Fpk, F_MK=Fmk, F_PP=PP[nm]['F'][i], F_MP=Fmp, F_MP256=Fmp256,
                              dE_PK=PK[nm]['dE'][i], others=others, W1=bool(W1), W2=bool(W2), W3=bool(W3), W4=bool(W4),
                              W5=W5, ok=bool(ok), Fr2_newton=float(Fpk * r ** 2 * 4 * math.pi * K / Q ** 2)))
        run = best = 0
        for st in steps:
            run = run + 1 if st['ok'] else 0; best = max(best, run)
        rec['rays'][nm] = dict(steps=steps, longest_run=best)
    rec['window'] = all(rec['rays'][nm]['longest_run'] >= 3 for nm in RAYS)
    return rec, q


def main():
    t0 = time.time(); res = dict(meta=dict(platform=platform.platform(), python=platform.python_version(),
                                            numpy=np.__version__, scipy=scipy.__version__, m=M0), cpu_s={})
    nw = int(os.environ.get('MODELG_WORKERS', 4))
    with Pool(nw) as pool:
        fd = pool.map_async(fd_job, [0.0, 1.0]); ker = pool.map_async(kernel_job, LS)
        for L, c in ker.get(): res['cpu_s'][f'kernel_L{L}'] = c; print('kernel', L, round(c, 1), flush=True)
        fdr = {s: (q, sp, c) for s, q, sp, c in fd.get()}
    for s, (_, _, c) in fdr.items(): res['cpu_s'][f'fd_sigma{s}'] = c
    K = {L: dict(np.load(PART / f'kernel_L{L}.npz')) for L in LS}
    # ---------- benchmarks (gate) ----------
    cal = json.load(open(CAL93)); B = {}
    for L in (8, 10):
        ahx = np.real(np.fft.fftn(np.array(cal['boxes'][str(L)]['a']).reshape((L,) * 3)))
        B[f'B1_L{L}'] = float(np.abs(K[L]['ah'] - ahx).max() / np.abs(ahx).max())
    for s, nm in ((0.0, 'B2'), (1.0, 'B4')):
        sh, _ = LR.gaussian_source(8, s); qe = np.real(np.fft.ifftn((K[8]['Ph'] * sh).sum(0))); qx = fdr[s][0]
        B[nm] = float(np.abs(qe - qx).max() / np.abs(qx).max()); B[nm + '_richardson_spread'] = fdr[s][1]
    for L in (8, 10):
        sh, _ = LR.gaussian_source(L, 0.0); Qe = float(np.real((K[L]['Ph'] * sh).sum(0)[0, 0, 0]))
        weak = float(-4 * np.mean(M0 ** 3 / (lam(L) + M0 ** 2) ** 1.5))
        B[f'B3_L{L}'] = dict(engine=Qe, weak=weak, rel=abs(Qe / weak - 1))
    passed = dict(B1=max(B['B1_L8'], B['B1_L10']) <= 1e-6, B2=B['B2'] <= 1e-6, B4=B['B4'] <= 1e-6,
                  B3=max(B['B3_L8']['rel'], B['B3_L10']['rel']) <= 1e-8)
    res['benchmarks'] = dict(values=B, passed=passed, all_pass=all(passed.values()))
    print(json.dumps(res['benchmarks'], indent=1), flush=True)
    if not res['benchmarks']['all_pass']:
        (OUT / 'EX-GC94_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); print('GATE FAILED'); return
    # ---------- screen ----------
    lm = lam(256); inv = np.where(lm > 0, 1 / np.where(lm > 0, lm, 1), 0); G256 = -np.real(np.fft.ifftn(inv))
    res['screen'] = []; prof = {}
    for L in LS:
        Kb = float(K[L]['ah'][1, 0, 0] / lam(L)[1, 0, 0])
        for s in SIGMAS:
            rec, q = screen_one(L, s, K[L]['ah'], K[L]['Ph'], G256, Kb); rec['K_box'] = Kb
            rec['ahat_min_nonzero'] = float(K[L]['ah'][lam(L) > 0].min()); res['screen'].append(rec)
            if L in (10, 16): prof[f'q_L{L}_s{s}'] = q
            print(L, s, 'Q', round(rec['Q'], 7), 'frac', round(rec['frac'], 4), 'runs',
                  {k: v['longest_run'] for k, v in rec['rays'].items()}, 'window', rec['window'], flush=True)
    np.savez_compressed(OUT / 'EX-GC94_profiles.npz', **prof)
    res['cpu_s']['total_children'] = sum(v for k, v in res['cpu_s'].items()); res['wall_s'] = time.time() - t0
    (OUT / 'EX-GC94_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print('done; children cpu-s', res['cpu_s']['total_children'], flush=True)


if __name__ == '__main__':
    main()
