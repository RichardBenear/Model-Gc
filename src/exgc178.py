"""EX-GC178: +-m pairing vs twisted-mass doublet (plan: spec/EX-GC178_plan.md). Our construction.
  python src/exgc178.py flat           -> results/EX-GC178/flat.json   (T2)
  python src/exgc178.py gate           -> results/EX-GC178/gate.json   (T0, timing)
  python src/exgc178.py curved m[,m]   -> results/EX-GC178/curved_m*.json  (T1, T3)
Paired doublet:  (1/2)[ln|det(D+m)| + ln|det(D-m)|].  Twisted doublet: (1/2) ln det(D^dag D + m^2).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src')); OUT = ROOT / 'results/EX-GC178'
import numpy as np, scipy, scipy.sparse as sp, scipy.sparse.linalg as sl


def meta():
    return dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, os=platform.platform())


def flat():
    L = 16; ND = 4; k = 2 * np.pi * (np.arange(L) + 0.5) / L; P = np.meshgrid(*([k] * ND), indexing='ij')
    def logs(eps, m):
        a = np.array([np.exp(eps), np.exp(-eps), 1.0, 1.0])
        s2 = sum(np.sin(P[i]) ** 2 / a[i] ** 2 for i in range(ND)); W = sum((1 - np.cos(P[i])) / a[i] for i in range(ND))
        paired = np.mean(np.log(s2 + (W + m) ** 2) + np.log(s2 + (W - m) ** 2))
        twisted = np.mean(2 * np.log(s2 + W ** 2 + m ** 2))
        return paired, twisted
    h = 0.01; out = dict(L=L, rows=[])
    for m in (0.1, 0.3, 0.6):
        v = {e: logs(e, m) for e in (0.0, h, 2 * h)}
        c = [(4 * (2 * (v[h][q] - v[0.0][q]) / h ** 2) - 2 * (v[2 * h][q] - v[0.0][q]) / (2 * h) ** 2) / 3 for q in (0, 1)]
        out['rows'].append(dict(m=m, paired=c[0], twisted=c[1], rel_diff=abs(c[1] - c[0]) / abs(c[0])))
    r = {x['m']: x['rel_diff'] for x in out['rows']}
    out['T2'] = dict(ratio_06_03=r[0.6] / r[0.3], rel_01=r[0.1], pass_=bool(2.5 <= r[0.6] / r[0.3] <= 6 and r[0.1] < 0.1))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'flat.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


def setup():
    import exgc155 as R, exgc155_run as X, exgc156_run as S6
    L = 8; Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    return R, X, S6, L, Xp, cb


def logdet(K):
    lu = sl.splu(K.tocsc(), permc_spec='COLAMD'); return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def doublets(g, m):
    import exgc174x as Z
    Dp = Z.fermion(g, m); Dm = Z.fermion(g, -m); D0 = Z.fermion(g, 0.0)
    K = (D0.conj().T @ D0 + (m * m) * sp.eye(D0.shape[0])).tocsc()
    return 0.5 * (logdet(Dp) + logdet(Dm)), 0.5 * logdet(K), D0


def gate():
    import exgc174x as Z
    R, X, S6, L, Xp, cb = setup(); out = {}
    for ch, e in (('flat', 0.0), ('cos1', 0.01)):
        g = R.F.Geo(cb, Xp, X.mets(L)[ch](e)); th = S6.half_thetas(8)[0]; R.set_bloch(g, th)
        D = Z.fermion(g, 0.3); G5 = sp.kron(sp.eye(g.N), sp.csr_matrix(Z.G5)); A = (G5 @ D @ G5 - D.conj().T)
        out[ch] = dict(herm_rel=float(abs(A).max() / abs(D).max()) if A.nnz else 0.0, N=int(g.N))
        t0 = time.process_time(); doublets(g, 0.3); out[ch]['block_cpu_s'] = time.process_time() - t0
    out['T0'] = bool(max(out[c]['herm_rel'] for c in ('flat', 'cos1')) <= 1e-12)
    out['blocks'] = len(S6.half_thetas(8)); out['meta'] = meta()
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'gate.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


def curved(ms):
    R, X, S6, L, Xp, cb = setup(); DL = 0.01; ths = S6.half_thetas(8); t0 = time.process_time(); acc = {}
    for ch, e in (('flat', 0.), ('cos1', DL), ('cos1', -DL), ('cos2', DL), ('cos2', -DL), ('uni', DL), ('uni', -DL)):
        g = R.F.Geo(cb, Xp, X.mets(L)[ch](e))
        for m in ms:
            for s in (1, -1):
                p = t = 0.0
                for th in ths:
                    R.set_bloch(g, th); a, b, _ = doublets(g, s * m); p += 2 * a; t += 2 * b
                acc[(ch, e, s * m)] = (p, t)
        print(ch, e, 'cpu', round(time.process_time() - t0), flush=True)
    res = dict(meta=meta(), cpu_core_h=None, by_m={})
    for m in ms:
        r = {}
        for s in (1, -1):
            M = s * m
            Pi = lambda ch, q: (acc[(ch, DL, M)][q] + acc[(ch, -DL, M)][q] - 2 * acc[('flat', 0., M)][q]) / DL ** 2
            r[str(M)] = {nm: dict(D=2 * (Pi('cos2', q) - Pi('cos1', q)), uni=Pi('uni', q), Pi1=Pi('cos1', q), Pi2=Pi('cos2', q))
                         for nm, q in (('paired', 0), ('twisted', 1))}
        r['T1_rel'] = abs(r[str(m)]['twisted']['D'] - r[str(-m)]['twisted']['D']) / abs(r[str(m)]['twisted']['D'])
        pd, td = r[str(m)]['paired']['D'], r[str(m)]['twisted']['D']
        r['same_sign'] = bool(np.sign(pd) == np.sign(td)); r['rel_diff'] = abs(td - pd) / abs(pd)
        res['by_m'][str(m)] = r; print(m, json.dumps(r), flush=True)
    res['cpu_core_h'] = (time.process_time() - t0) / 3600
    (OUT / f"curved_m{'_'.join(str(m) for m in ms)}.json").write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'flat': flat()
    elif c == 'gate': gate()
    else: curved([float(x) for x in sys.argv[2].split(',')])
