"""EX-GC127 Stage 2b (exploratory): the Stage 2 nonlinear covariance test at long wavelength. Same exact planar engine
(exgc127s2.build), GC113 spectrum C at mu = 0.2, Lz = 64 (q = 0.098 = 0.49 mu, inside the normal-stiffness regime),
Lt = 12 transverse/time grid, k and -k paired (W real). No square root of M is needed:
S - S^+ + m = M^-1/2 (M d - d^+ M + m M) M^-1/2, so log|det| = log|det(M d - d^+ M + m M)| - log det M (gate F3 checks this
against the Stage 2 eigenbasis path). Amplitudes 0.05, 0.2, 0.5.
Phase 1 (flat, TT 0.05 and its cube shapes) scores gate G0 (TT LNO cost > 0) before phase 2 runs.
Plan: spec/EX-GC127_stage2b_plan.md. CVM, our construction.
  python src/exgc127s2b.py gates | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc108 as Z, exgc127s2 as E
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC127/stage2b'
MU = 0.2; FL = [(f * MU, w) for f, w in E.SPEC_C]; LZ = 64; LT = 12; AMPS = (0.05, 0.2, 0.5); KINDS = dict(gauge=E.gauge_g, tt=E.tt_g)


def kset(Lt):
    """k grid with k ~ -k paired: (k, multiplicity)."""
    seen = {}; 
    for t in itertools.product(range(Lt), repeat=3):
        mt = tuple((-x) % Lt for x in t); key = min(t, mt)
        seen[key] = seen.get(key, 0) + 1
    return [(np.array(t) * 2 * np.pi / Lt, c) for t, c in seen.items()]


def W_fast(gs, Lt, flav):
    Gs = np.array([X.gexact(E.S4, g) for g in gs]); n = E.NC * len(gs); out = np.zeros(len(flav)); I = np.eye(n)
    for k, c in kset(Lt):
        M, d = E.build(k, Gs); B = M @ d; B = B - B.conj().T; lm = np.linalg.slogdet(M)[1]
        for j, (m, _) in enumerate(flav): out[j] += -c * (np.linalg.slogdet(B + m * M)[1] - lm)
    return out


def gates():
    t0 = time.process_time(); fl = FL[:2]; gs = [E.tt_g(f) for f in E.profile(0.3, 8)]
    a = W_fast(gs, 4, fl); b = E.W_planar(gs, 4, fl); u = W_fast([E.gauge_g(0.4)] * 8, 4, fl); v = E.W_uniform(E.gauge_g(0.4), 8, 4, fl)
    r = dict(F3_identity_vs_stage2_eig=float(np.abs(a / b - 1).max()), F1_fast_vs_stage2=float(np.abs(a / b - 1).max()), F2_fast_vs_uniform=float(np.abs(u / v - 1).max()))
    r['pass'] = bool(max(r.values()) <= 1e-12); r['cpu_s'] = time.process_time() - t0; r['meta'] = Z.meta(); return r


def shapes(kind, A): return sorted({round(abs(float(f)), 12) for f in E.profile(A, LZ)})


def phase(p):
    if p == 1: return [('cfg', 'flat', 0.0), ('cfg', 'tt', 0.05)] + [('uni', 'tt', f) for f in shapes('tt', 0.05)] + [('uni', 'flat', 0.0)]
    J = [('cfg', k, A) for k in KINDS for A in AMPS if (k, A) != ('tt', 0.05)]
    J += [('uni', k, f) for k in KINDS for A in AMPS for f in shapes(k, A)]
    return [j for j in dict.fromkeys(J) if j not in phase(1)]


def name(j): return f"{j[0]}_{j[1]}_A{j[2]:.12f}.json"


def job(j):
    kind, lab, A = j; t0 = time.process_time(); mk = KINDS.get(lab, lambda f: np.eye(4))
    W = W_fast([mk(f) for f in E.profile(A, LZ)], LT, FL) if kind == 'cfg' else E.W_uniform(mk(A), LZ, LT, FL)
    return dict(kind=kind, Lz=LZ, Lt=LT, label=lab, A=A, masses=[m for m, _ in FL], weights=[w for _, w in FL], W=W.tolist(),
                cpu_s=time.process_time() - t0, meta=Z.meta())


def lno(rec, lab, A):
    N = LZ * LT ** 3; tot = lambda r: float(np.dot(r['weights'], r['W']))
    us = [tot(rec[('uni', lab, round(abs(float(f)), 12))]) for f in E.profile(A, LZ)]
    return (tot(rec[('cfg', lab, A)]) - sum(us) / LZ) / N


def load():
    return {(r['kind'], r['label'], round(r['A'], 12)): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600 + json.loads((OUT / 'gates.json').read_text())['cpu_s'] / 3600
    for p in (1, 2):
        todo = [j for j in phase(p) if not (REC / name(j)).exists()]; print('phase', p, 'todo', len(todo), 'used', used, flush=True)
        with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
            for res in pool.imap_unordered(job, todo):
                j = (res['kind'], res['label'], res['A']); (REC / name(j)).write_text(json.dumps(res) + '\n')
                used += res['cpu_s'] / 3600; print(name(j), 'cpu %.0f used %.3f' % (res['cpu_s'], used), flush=True)
                if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); return
        if p == 1:
            g0 = lno(load(), 'tt', 0.05); (OUT / 'G0.json').write_text(json.dumps(dict(tt_LNO_A005=g0, passed=g0 > 0)))
            print('G0 tt_LNO(0.05) =', g0, flush=True)
            if not g0 > 0: print('G0 FAIL: phase 2 not run', flush=True); return


if __name__ == '__main__':
    if sys.argv[1] == 'gates':
        OUT.mkdir(parents=True, exist_ok=True); r = gates(); print(r); (OUT / 'gates.json').write_text(json.dumps(r, indent=1, default=float))
    elif sys.argv[1] == 'run':
        run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
    elif sys.argv[1] == 'time':
        ks = kset(LT); t = time.process_time(); Gs = [E.tt_g(f) for f in E.profile(0.05, LZ)]
        _ = W_fast.__wrapped__ if False else None
        import types; sub = ks[:4]; t = time.process_time()
        Gm = np.array([X.gexact(E.S4, g) for g in Gs])
        for k, c in sub:
            M, d = E.build(k, Gm); B = M @ d; B = B - B.conj().T; np.linalg.slogdet(M)
            for m, _ in FL: np.linalg.slogdet(B + m * M)
        dt = (time.process_time() - t) / 4; print('per k', dt, 'nk', len(ks), 'config min', dt * len(ks) / 60, 'phase sizes', len(phase(1)), len(phase(2)))
