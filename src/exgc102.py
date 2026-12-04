"""EX-GC102 Stage B (exploratory): time stiffness of N from the counted Dirac-Kahler sea (GC90 block route, rule G).
For an axial mode N = 1 + e(t) cos(2 pi j x/L): E''(omega) = <A2> + sum_{occ h, emp p} 2|A1_hp|^2 D/(D^2 - omega^2),
D = eps_h - eps_p < 0. Static Pi(k) = E''(0)/sd (GC90's Pi_pert); time stiffness kappa_t = sum 2|A1|^2/|D|^3 / sd;
LNO-renormalised Pi_ren = Pi - eps2 (GC90); low-frequency N-mode omega^2 = Pi_ren/kappa_t.
Plan: spec/EX-GC102_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc102.py dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc87 as F
from exgc90 import incidence_block, block_parts, block_derivs, assemble, eps2
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC102'; REC = OUT / 'records'
MS = (0.1, 0.2, 0.5); LS = (24, 32); JS = (0, 1, 2, 3, 4, 8); RULE = 'G'; WFR = (0.01, 0.02, 0.04)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def job(args):
    m, L, j = args; t0 = time.process_time(); TR = F.transverse(L); inc = incidence_block(L)
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L
    w0, m0 = block_parts(L, np.ones(L), m, RULE, inc); (w1, m1), (w2, m2) = block_derivs(L, c, m, RULE, inc)
    oms = [f * 2 * m for f in WFR]; S = dict(A2=0.0, stat=0.0, kt=0.0, dyn=np.zeros(len(oms)), gapmin=np.inf)
    for (ky, kz), cnt in TR:
        lam, V = np.linalg.eigh(assemble(L, inc, w0, m0, ky, kz))
        A1 = V.conj().T @ assemble(L, inc, w1, m1, ky, kz) @ V; A2 = np.real(np.diag(V.conj().T @ assemble(L, inc, w2, m2, ky, kz) @ V))
        occ, emp = lam < 0, lam > 0; D = lam[occ][:, None] - lam[emp][None, :]; a2 = np.abs(A1[np.ix_(occ, emp)]) ** 2
        big = a2 > 1e-30 * max(1.0, a2.max())
        S['A2'] += cnt * A2[occ].sum(); S['stat'] += cnt * 2 * (a2 / D).sum(); S['kt'] += cnt * 2 * (a2 / np.abs(D) ** 3).sum()
        for i, w in enumerate(oms): S['dyn'][i] += cnt * 2 * (a2 * D / (D ** 2 - w ** 2)).sum()
        if big.any(): S['gapmin'] = min(S['gapmin'], float(np.abs(D[big]).min()))
    Pi = (S['A2'] + S['stat']) / sd; kt = S['kt'] / sd; dyn = (S['A2'] + S['dyn']) / sd
    kt_fit = float(-np.polyfit(np.array(oms) ** 2, dyn, 2)[1])          # E''(w)/sd = Pi - kt w^2 + O(w^4)
    e2 = eps2(L, m)
    return dict(m=m, L=L, j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi=float(Pi), eps2=float(e2), Pi_ren=float(Pi - e2), kappa_t=float(kt),
                kappa_t_fit=kt_fit, omegas=oms, Epp_dyn=[float(v) for v in dyn], min_pair_gap=S['gapmin'], cpu_s=time.process_time() - t0, meta=meta())


def dev():
    for m in (0.2,):
        for j in (0, 1, 2):
            r = job((m, 16, j)); print(m, 16, j, 'Pi_ren %.6f kt %.6f fit %.6f w2 %.4g gap %.3f cpu %.1f' % (
                r['Pi_ren'], r['kappa_t'], r['kappa_t_fit'], r['Pi_ren'] / r['kappa_t'], r['min_pair_gap'], r['cpu_s']), flush=True)


def run():
    REC.mkdir(parents=True, exist_ok=True)
    jobs = [(m, L, j) for L in LS for m in MS for j in JS if not (REC / f'm{m:g}_L{L}_j{j}.json').exists()]
    jobs.sort(key=lambda a: -a[1])
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, jobs):
            (REC / f"m{r['m']:g}_L{r['L']}_j{r['j']}.json").write_text(json.dumps(r, indent=1) + '\n')
            print('m %g L %d j %d Pi_ren %.6f kt %.6e fit %.6e cpu %.0f' % (r['m'], r['L'], r['j'], r['Pi_ren'], r['kappa_t'], r['kappa_t_fit'], r['cpu_s']), flush=True)
    print('cpu-h', sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600)


if __name__ == '__main__':
    {'dev': dev, 'run': run}[sys.argv[1]]()
