"""EX-GC127 Stage 2c (exploratory): Stage 2b on the mapped transverse grid (a = 0.9, GC108-126 practice): Bloch momenta
u - a sin u with weights prod(1 - a cos u) in dimensions 1-3; z (Lz = 64) real space, uniform. Same determinant identity,
spectrum C at mu 0.2, amplitudes 0.05/0.2/0.5. Gate G0c after phase 1: TT LNO cost at A 0.05 per (q-hat^2 A^2 / 4)
within 5% of the linear engine's mapped-grid stiffness 9.5231953e-5 (exgc108.respEw, L 20, a 0.9).
Plan: spec/EX-GC127_stage2c_plan.md. CVM, our construction.   python src/exgc127s2c.py gates | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z, exgc127s2 as E, exgc127s2b as B
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC127/stage2c'
AM = 0.9; LZ, LT, FL, AMPS, KINDS = B.LZ, B.LT, B.FL, B.AMPS, B.KINDS; KREF = 9.5231953481255e-05; QH = 4 * np.sin(np.pi / LZ) ** 2


def kset(Lt, a=AM):
    pairs = {}
    for t in itertools.product(range(Lt), repeat=3):
        mt = tuple((-x) % Lt for x in t); key = min(t, mt); pairs[key] = pairs.get(key, 0) + 1
    out = []
    for t, c in pairs.items():
        u = np.array(t) * 2 * np.pi / Lt; out.append((u - a * np.sin(u), c * np.prod(1 - a * np.cos(u))))
    return out


def W_planar(gs, Lt, flav, a=AM):
    Gs = np.array([X.gexact(E.S4, g) for g in gs]); out = np.zeros(len(flav))
    for k, c in kset(Lt, a):
        M, d = E.build(k, Gs); Bm = M @ d; Bm = Bm - Bm.conj().T; lm = np.linalg.slogdet(M)[1]
        for j, (m, _) in enumerate(flav): out[j] += -c * (np.linalg.slogdet(Bm + m * M)[1] - lm)
    return out


def W_uniform(g, Lz, Lt, flav, a=AM):
    G = X.gexact(E.S4, g); u = np.array(list(itertools.product(range(Lt), repeat=3))) * 2 * np.pi / Lt
    kt = u - a * np.sin(u); wt = np.prod(1 - a * np.cos(u), 1); tot = np.zeros(len(flav))
    for iz in range(Lz):
        p = np.column_stack([np.full(len(kt), 2 * np.pi * iz / Lz), kt])
        dd = X.dmat(E.S4, p); Bg = Y.Bgen('W', 4, p, np.zeros(4), G); w, V = np.linalg.eigh(Bg)
        Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
        for j, (m, _) in enumerate(flav): tot[j] += -(wt * np.linalg.slogdet(Sg - X.adj(Sg) + m * np.eye(E.NC))[1]).sum()
    return tot


def gates():
    t0 = time.process_time(); fl = FL[:2]
    a = W_planar([E.gauge_g(0.4)] * 8, 4, fl); b = W_uniform(E.gauge_g(0.4), 8, 4, fl)
    c = W_planar([E.tt_g(f) for f in E.profile(0.3, 8)], 4, fl, a=0.0); d = E.W_planar([E.tt_g(f) for f in E.profile(0.3, 8)], 4, fl)
    r = dict(M1_mapped_planar_vs_uniform=float(np.abs(a / b - 1).max()), M2_a0_vs_stage2=float(np.abs(c / d - 1).max()))
    r['pass'] = bool(max(r.values()) <= 1e-12); r['cpu_s'] = time.process_time() - t0; r['meta'] = Z.meta(); return r


def job(j):
    kind, lab, A = j; t0 = time.process_time(); mk = KINDS.get(lab, lambda f: np.eye(4))
    W = W_planar([mk(f) for f in E.profile(A, LZ)], LT, FL) if kind == 'cfg' else W_uniform(mk(A), LZ, LT, FL)
    return dict(kind=kind, Lz=LZ, Lt=LT, a=AM, label=lab, A=A, masses=[m for m, _ in FL], weights=[w for _, w in FL], W=W.tolist(),
                cpu_s=time.process_time() - t0, meta=Z.meta())


def load():
    return {(r['kind'], r['label'], round(r['A'], 12)): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}


def lno(rec, lab, A):
    N = LZ * LT ** 3; tot = lambda r: float(np.dot(r['weights'], r['W']))
    us = [tot(rec[('uni', lab, round(abs(float(f)), 12))]) for f in E.profile(A, LZ)]
    return (tot(rec[('cfg', lab, A)]) - sum(us) / LZ) / N


def run(stop_h=1.4):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600 + json.loads((OUT / 'gates.json').read_text())['cpu_s'] / 3600
    for p in (1, 2):
        todo = [j for j in B.phase(p) if not (REC / B.name(j)).exists()]; print('phase', p, 'todo', len(todo), 'used', used, flush=True)
        with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
            for res in pool.imap_unordered(job, todo):
                j = (res['kind'], res['label'], res['A']); (REC / B.name(j)).write_text(json.dumps(res) + '\n')
                used += res['cpu_s'] / 3600; print(B.name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
                if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); return
        if p == 1:
            t = lno(load(), 'tt', 0.05); K = t / (QH * 0.05 ** 2 / 4); ok = bool(t > 0 and abs(K / KREF - 1) <= 0.05)
            (OUT / 'G0c.json').write_text(json.dumps(dict(tt_LNO_A005=t, K_planar=K, K_ref=KREF, rel=K / KREF - 1, passed=ok)))
            print('G0c K_planar', K, 'rel', K / KREF - 1, flush=True)
            if not ok: print('G0c FAIL: phase 2 not run', flush=True); return


if __name__ == '__main__':
    if sys.argv[1] == 'gates':
        OUT.mkdir(parents=True, exist_ok=True); r = gates(); print(r); (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))
    elif sys.argv[1] == 'run':
        run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.4)
