"""EX-GC134 (exploratory): grid convergence of GC129's misses. Same engine, design and families as GC129 (src/exgc129.py,
unchanged), at transverse grids Lt 16, 18, 20; GC129's Lt 10/12/14 records are read unchanged as the coarse end.
Phase 0: gates G1 (GC129 gates rerun + three GC129 Lt 14 uniform records recomputed), G2 (linear engine TT at L 20 = GC129
G0_reference) and the linear reference for the static polarisations (CN, CI, NI) at L 20. Phase 1: Lt 16 core + G0.
Phase 2: Lt 18, Lt 20 core. Plan: spec/EX-GC134_plan.md. CVM, our construction.
  python src/exgc134.py phase0 | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc129 as K, exgc116 as G, exgc126 as P, exgc108 as Z
OUT = K.ROOT / 'results/EX-GC134'; REC = OUT / 'records'
OLD = [K.OUT / 'records', K.OUT / 'posthoc_Lt14' / 'records']           # GC129 records, read only
NEW_LT = (16, 18, 20); CORE = [('tt', 0.05), ('CN', 0.05), ('CI', 0.05), ('NI', 0.05), ('tt', 0.6)]
QZ = 2 * np.pi / K.LZ
POL = dict(tt=[[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]],
           **{x: np.diag(s).tolist() for x, s in K.SIG.items()})


def jobs(lt):
    J = [('cfg', lab, A, lt) for lab, A in CORE]
    U = sorted({('uni', lab, f, lt) for lab, A in CORE for f in K.shapes(lab, A)})
    return J + [('uni', 'flat', 0.0, lt)] + U


def load():
    out = {}
    for d in OLD + [REC]:
        for p in d.glob('*.json'):
            r = json.loads(p.read_text()); out[(r['kind'], r['label'], round(r['A'], 12), r['Lt'])] = r
    return out


# ---------------- phase 0 ----------------
def _lin(j):
    lab, m, q = j; t0 = time.process_time(); old = G.VR; G.VR = P.VRp
    try: r = G.resp(m, 20, [q, 0, 0, 0], np.array(POL[lab], float), a=K.AM)
    finally: G.VR = old
    return dict(label=lab, m=m, q=q, resp=r, cpu_s=time.process_time() - t0)


def _uni(j):
    return K.job(j)


def phase0():
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.process_time()
    g129 = K.gates(); g = dict(G1_gc129_gates=g129)
    old = {k: v for k, v in load().items() if k[3] == 14 and k[0] == 'uni'}
    pick = [min(k for k in old if k[1] == lab) for lab in ('tt', 'CN', 'NI')]
    J = [('lin', lab, m, q) for lab in ('tt', 'CN', 'CI', 'NI') for m, _ in K.FL for q in (QZ, 0.0)]
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        U = pool.map(_uni, pick); L = pool.map(_lin, [j[1:] for j in J])
    g['G1_uniform_recompute'] = {f'{k[1]}_{k[2]}': float(np.abs(np.array(u['W']) / np.array(old[k]['W']) - 1).max()) for k, u in zip(pick, U)}
    d = {(r['label'], r['m'], r['q']): r for r in L}; w = dict(K.FL)
    dPi = {lab: sum(w[m] * (d[(lab, m, QZ)]['resp']['Pi'] - d[(lab, m, 0.0)]['resp']['Pi']) for m in w) for lab in POL}
    Kref = dPi['tt'] / (4 * np.sin(QZ / 2) ** 2); K129 = json.loads((K.OUT / 'G0_reference.json').read_text())['K_ref']
    g['G2_rel'] = abs(Kref / K129 - 1)
    import exgc129_score as S
    kap = {x: dPi[x] / dPi['tt'] for x in ('CN', 'CI', 'NI')}; st = S.static(kap['CN'], kap['CI'], kap['NI'])
    lin = dict(K_ref=Kref, K_ref_gc129=K129, dPi=dPi, kappa=kap, static=st, L=20, a=K.AM, q=QZ,
               per_job=L, cpu_s=sum(r['cpu_s'] for r in L), meta=Z.meta())
    (OUT / 'linear_reference.json').write_text(json.dumps(lin, indent=1, default=float) + '\n')
    g['pass'] = bool(g129['pass'] and max(g['G1_uniform_recompute'].values()) <= 1e-12 and g['G2_rel'] <= 1e-10)
    g['cpu_s'] = time.process_time() - t0 + sum(u['cpu_s'] for u in U) + lin['cpu_s']; g['meta'] = Z.meta()
    (OUT / 'gates.json').write_text(json.dumps(g, indent=1, default=float) + '\n')
    print(json.dumps({k: v for k, v in g.items() if k != 'G1_gc129_gates'}, default=float), 'kappa_lin', kap, 'r_G_lin', st['r_G'], flush=True)


# ---------------- production ----------------
def K_planar(rec, lt): return K.dW(rec, 'tt', 0.05, lt) / (4 * np.sin(np.pi / K.LZ) ** 2 * 0.05 ** 2 / 4)


def run(stop_h=7.6):
    REC.mkdir(parents=True, exist_ok=True)
    used = json.loads((OUT / 'gates.json').read_text())['cpu_s'] / 3600
    used += sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    for ph, lts in ((1, (16,)), (2, (18, 20))):
        todo = [j for lt in lts for j in jobs(lt) if not (REC / K.name(j)).exists()]
        todo.sort(key=lambda j: (j[0] != 'cfg', j[3], -j[2]))
        print('phase', ph, 'todo', len(todo), 'used %.3f' % used, flush=True)
        with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
            for res in pool.imap_unordered(K.job, todo):
                j = (res['kind'], res['label'], res['A'], res['Lt']); (REC / K.name(j)).write_text(json.dumps(res) + '\n')
                used += res['cpu_s'] / 3600; print(K.name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
                if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); return
        if ph == 1:
            ref = json.loads((OUT / 'linear_reference.json').read_text())['K_ref']; Kp = K_planar(load(), 16)
            ok = bool(Kp > 0 and abs(Kp / ref - 1) <= 0.01)
            (OUT / 'G0.json').write_text(json.dumps(dict(K16=Kp, K_ref=ref, rel=Kp / ref - 1, passed=ok)) + '\n')
            print('G0 K16', Kp, 'rel', Kp / ref - 1, flush=True)
            if not ok: print('G0 FAIL: phase 2 not run', flush=True); return


if __name__ == '__main__':
    if sys.argv[1] == 'phase0': phase0()
    elif sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 7.6)
