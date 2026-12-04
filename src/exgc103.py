"""EX-GC103 Stage B (exploratory): TT link stretch (+ polarisation, wave along x) in the counted Dirac-Kahler sea.
a_y = e^{eps c(x)/2}, a_z = e^{-eps c(x)/2}, a_x = 1, N = 1; a DK entry along direction i carries 1/a_i (GC101 geometric
rule: lapse x Hodge-ratio^(1/2)); transverse entries on x-extended cells use the averaged exponent (geometric mean, rule G).
Response sums as GC102: Pi = E''/sd, kappa_t = sum 2|A1|^2/|D|^3/sd, dynamic E''(omega) for the fit path.
Plan: spec/EX-GC103_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc103.py dev | run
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
from exgc90 import incidence_block, block_parts, assemble, eps2, TAUS
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC103'; REC = OUT / 'records'
MS = (0.2, 0.5); LS = (24, 32); JS = (0, 1, 2, 3, 4, 8); WFR = (0.01, 0.02, 0.04)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def stretch_derivs(L, c, inc):
    """First and second eps-derivatives of every entry weight at eps = 0."""
    s = np.where(np.array([TAUS[t][0] for t in inc['Lo'] % 8]) == 0, c[inc['XL']], 0.5 * (c[inc['XL']] + np.roll(c, -1)[inc['XL']]))
    sg = np.where(inc['K'] == 1, -0.5, np.where(inc['K'] == 2, 0.5, 0.0))
    return sg * s, (sg * s) ** 2


def job(args):
    m, L, j = args; t0 = time.process_time(); TR = F.transverse(L); inc = incidence_block(L)
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L
    w0, m0 = block_parts(L, np.ones(L), m, 'G', inc); w1, w2 = stretch_derivs(L, c, inc); z = np.zeros_like(m0)
    oms = [f * 2 * m for f in WFR]; S = dict(A2=0.0, stat=0.0, kt=0.0, dyn=np.zeros(len(oms)), gapmin=np.inf)
    for (ky, kz), cnt in TR:
        lam, V = np.linalg.eigh(assemble(L, inc, w0, m0, ky, kz))
        A1 = V.conj().T @ assemble(L, inc, w1, z, ky, kz) @ V; A2 = np.real(np.diag(V.conj().T @ assemble(L, inc, w2, z, ky, kz) @ V))
        occ, emp = lam < 0, lam > 0; D = lam[occ][:, None] - lam[emp][None, :]; a2 = np.abs(A1[np.ix_(occ, emp)]) ** 2
        S['A2'] += cnt * A2[occ].sum(); S['stat'] += cnt * 2 * (a2 / D).sum(); S['kt'] += cnt * 2 * (a2 / np.abs(D) ** 3).sum()
        for i, w in enumerate(oms): S['dyn'][i] += cnt * 2 * (a2 * D / (D ** 2 - w ** 2)).sum()
        big = a2 > 1e-30 * max(1.0, a2.max())
        if big.any(): S['gapmin'] = min(S['gapmin'], float(np.abs(D[big]).min()))
    Pi = (S['A2'] + S['stat']) / sd; kt = S['kt'] / sd; dyn = (S['A2'] + S['dyn']) / sd
    kt_fit = float(-np.polyfit(np.array(oms) ** 2, dyn, 2)[1])
    return dict(m=m, L=L, j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi=float(Pi), kappa_t=float(kt), kappa_t_fit=kt_fit,
                omegas=oms, Epp_dyn=[float(v) for v in dyn], min_pair_gap=S['gapmin'], cpu_s=time.process_time() - t0, meta=meta())


def sanity(L=8):
    """Uniform isotropic stretch a: every entry 1/a, m = 0: spectrum scales by exactly 1/a."""
    inc = incidence_block(L); w0, m0 = block_parts(L, np.ones(L), 0.0, 'G', inc); worst = 0.0
    for (ky, kz), cnt in F.transverse(L):
        e1 = np.linalg.eigvalsh(assemble(L, inc, w0, m0, ky, kz)); e2 = np.linalg.eigvalsh(assemble(L, inc, w0 / 1.3, m0, ky, kz))
        worst = max(worst, float(np.abs(e2 * 1.3 - e1).max()))
    return worst


def dev():
    print('sanity', sanity())
    for j in (0, 1, 2):
        r = job((0.2, 16, j)); print(j, 'Pi %.6f kt %.6f fit %.6f gap %.3f cpu %.1f' % (r['Pi'], r['kappa_t'], r['kappa_t_fit'], r['min_pair_gap'], r['cpu_s']), flush=True)


def run():
    REC.mkdir(parents=True, exist_ok=True); (OUT / 'sanity.json').write_text(json.dumps(dict(max_abs=sanity()), indent=1) + '\n')
    jobs = [(m, L, j) for L in LS for m in MS for j in JS if not (REC / f'm{m:g}_L{L}_j{j}.json').exists()]; jobs.sort(key=lambda a: -a[1])
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, jobs):
            (REC / f"m{r['m']:g}_L{r['L']}_j{r['j']}.json").write_text(json.dumps(r, indent=1) + '\n')
            print('m %g L %d j %d Pi %.6f kt %.6e fit %.6e cpu %.0f' % (r['m'], r['L'], r['j'], r['Pi'], r['kappa_t'], r['kappa_t_fit'], r['cpu_s']), flush=True)
    print('cpu-h', sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600)


if __name__ == '__main__':
    {'dev': dev, 'run': run}[sys.argv[1]]()
