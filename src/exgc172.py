"""EX-GC172 Stage A (exploratory): lapse stiffness of a twisted fermion ring tower paired with an untwisted boson ring
tower (Scherk-Schwarz pairing) in the GC108 Whitney counted sea. Per-flavour responses use the GC108/GC110 engine
(exgc108.respEw logic, rule W, mapped grid a = 0.9); the massless flavour drops its single zero-mode point.
Plan and frozen spec: spec/EX-GC172_plan.md (section 6). Our construction.
  python src/exgc172.py g1 | list | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC172'; REC = OUT / 'records'
Q = 0.02; A = 0.9; NS = (4, 6, 8); LS = (20, 24); L0EXTRA = (28,)  # L 16 dropped pre-run (spec section 6)


def tower(n):
    j = np.arange(n)
    return np.abs(np.sin((2 * j + 1) * np.pi / (2 * n))), np.abs(np.sin(j * np.pi / n))


def masses():
    s = set()
    for n in NS:
        f, b = tower(n); s |= {round(float(x), 12) for x in (*f, *b)}
    return sorted(s)


def respE(m, L, q, e, a=A):
    """exgc108.respEw (D = 4, rule W) with points where Ehat2 + m^2 = 0 given zero weight (massless zero mode)."""
    rule = 'W'; D = 4; S = X.lat(D); q = np.asarray(q, float); zero = not np.any(q); N = L ** D; I = np.eye(S['n']); G1, G2 = X.gf(D, e)
    con = pr = 0j; dropped = 0
    for lo in range(0, N, Y.CHUNK):
        p, w = Z.mgrid(L, D, lo, min(N, lo + Y.CHUNK), a)
        S0, fo, Spp = Y.pieces(rule, D, p, q, G1, G2, zero)
        den = Y.Ehat2(rule, p) + m * m; bad = den <= 1e-300; dropped += int(bad.sum())
        w = np.where(bad, 0.0, w); den = np.where(bad, 1.0, den)
        Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / den[:, None, None]
        con += -X.tr2(Gp, Spp - X.adj(Spp))
        for t, (S1, Sb, pt, rt) in fo.items():
            dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]
            dent = Y.Ehat2(rule, pt) + m * m; badt = dent <= 1e-300; dropped += int(badt.sum())
            Gt = np.where(badt[:, None, None], 0.0, (m * I - (S0t - X.adj(S0t))) / np.where(badt, 1.0, dent)[:, None, None])
            pr += 0.5 * 2 * X.tr2(Gp @ (Sb - X.adj(S1)), Gt @ (S1 - X.adj(Sb)))
    sd = N if zero else N / 2
    return dict(Pi=float((con + pr).real / sd), contact=float(con.real / sd), pair=float(pr.real / sd),
                imag=float(abs((con + pr).imag) / sd), dropped=dropped)


def job(args):
    m, L, a = args; t0 = time.process_time()
    r = dict(m=m, L=L, a=a, q=Q, x=respE(m, L, [Q, 0, 0, 0], Z.LAPSE, a), uni=respE(m, L, np.zeros(4), Z.LAPSE, a))
    return dict(**r, cpu_s=time.process_time() - t0, meta=Z.meta())


def name(m, L, a):
    return f"m{m:.6f}_L{L}_a{a:g}.json"


def jobs():
    J = [(m, L, A) for m in masses() for L in LS] + [(0.0, L, A) for L in L0EXTRA]
    return J


def g1():
    ref = json.loads((ROOT / 'results/EX-GC110/records/m0.100000_L20_a0.9_q0.02.json').read_text())
    r = job((0.1, 20, 0.9))
    out = dict(x=abs(r['x']['Pi'] / ref['x']['Pi'] - 1), uni=abs(r['uni']['Pi'] / ref['uni']['Pi'] - 1), cpu_s=r['cpu_s'], meta=r['meta'])
    out['pass_'] = bool(max(out['x'], out['uni']) <= 1e-10)
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'G1.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)


def run(stop_h=0.8):
    REC.mkdir(parents=True, exist_ok=True)
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    if (OUT / 'G1.json').exists(): used += json.loads((OUT / 'G1.json').read_text())['cpu_s'] / 3600
    todo = [j for j in jobs() if not (REC / name(*j)).exists()]; todo.sort(key=lambda j: -j[1])
    print('todo', len(todo), 'used', round(used, 4), flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name(r['m'], r['L'], r['a'])).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r['m'], r['L'], r['a']), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: own stop reached', flush=True); pool.terminate(); break


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'g1': g1()
    elif c == 'list': print(len(jobs()), 'jobs', masses())
    elif c == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 0.8)
