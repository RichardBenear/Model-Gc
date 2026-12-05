"""EX-GC117 (exploratory): one G and the full gauge identity for the spinor-coupled counted vacuum (GC116).
Part A: lapse stiffness K_N with the spinor vertex V_R; one-G ratio 2K_+/K_N (GR: 1/4).
Part B: bilinear response Pi_AB(q) for a list of tensors in one pass (exgc106.pieces generalised to symmetric
bilinear second-order pieces), so H g is measured on all ten metric components, for the four gauge directions xi at a
mixed time-space momentum. Engine: exgc116.resp (Whitney, a = 0.9) and exgc116.VR. Plan: spec/EX-GC117_plan.md.
CVM, our construction.
  python src/exgc117.py checks | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z, exgc116 as G
from exgc113 import gauge_tensor
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC117'
A_MAP = 0.9; S2 = np.sqrt(0.5); QHAT = (S2, 0, 0, S2); QB = 0.02
LAPSE = np.diag([-2.0, -2, -2, 2])
CH = 1 << 10


def basis():
    B = []
    for i in range(4):
        for j in range(i, 4):
            e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; B.append(e / np.linalg.norm(e))
    return B


def tensors():
    """10 orthonormal basis tensors, 4 gauge modes (xi along each axis) at q = QB * QHAT, and the TT pair (y, z)."""
    gs = [gauge_tensor(QHAT, np.eye(4)[k], QB) for k in range(4)]
    tp = np.zeros((4, 4)); tp[1, 1], tp[2, 2] = 1 / S2 / 2, -1 / S2 / 2; tx = np.zeros((4, 4)); tx[1, 2] = tx[2, 1] = S2
    return basis() + gs + [tp, tx]


def first(rule, D, p, t, G1, f1, S, d0, r, ir):
    pt = p + t; dt = X.dmat(S, pt); rt = np.sqrt(Y.flat_mu(rule, D, pt)); irt = 1 / rt
    M1 = f1 * Y.Bgen(rule, D, p, t, G1); Mb = f1 * Y.Bgen(rule, D, pt, -t, G1)
    R1 = M1 / (rt[:, :, None] + r[:, None, :]); Rb = Mb / (r[:, :, None] + rt[:, None, :])
    Q1 = -R1 * irt[:, :, None] * ir[:, None, :]; Qb = -Rb * ir[:, :, None] * irt[:, None, :]
    S1 = R1 @ (d0 * ir[:, None, :]) + (rt[:, :, None] * dt) @ Q1; Sb = Rb @ (dt * irt[:, None, :]) + (r[:, :, None] * d0) @ Qb
    return dict(S1=S1, Sb=Sb, pt=pt, rt=rt, dt=dt, irt=irt, R1=R1, Rb=Rb, Q1=Q1)


def respB(m, L, q, es, a=A_MAP, spin=True, rule='W', pairs=None):
    """Symmetric bilinear Pi_AB (per site) for tensors es at momentum q (real); Pi_AA equals exgc116.resp(es[A])."""
    D = 4; S = X.lat(D); q = np.asarray(q, float); zero = not np.any(q); N = L ** D; I = np.eye(S['n']); n = len(es)
    G1 = [X.gf(D, e)[0] for e in es]; G2d = [X.gf(D, e)[1] for e in es]
    pairs = sorted({(min(A, B), max(A, B)) for A, B in pairs}) if pairs is not None else [(A, B) for A in range(n) for B in range(A, n)]
    G2 = [[None] * n for _ in range(n)]
    for A, B in pairs:
        if True:
            G2[A][B] = G2d[A] if A == B else 0.5 * (X.gf(D, np.asarray(es[A]) + np.asarray(es[B]))[1] - G2d[A] - G2d[B])
    f1 = 1.0 if zero else 0.5; ts = [np.zeros(4)] if zero else [q, -q]; P = np.zeros((n, n), complex)
    for lo in range(0, N, CH):
        p, w = Z.mgrid(L, D, lo, min(N, lo + CH), a)
        d0 = X.dmat(S, p); r = np.sqrt(Y.flat_mu(rule, D, p)); ir = 1 / r; S0 = r[:, :, None] * d0 * ir[:, None, :]
        Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
        F = [[first(rule, D, p, t, G1[A], f1, S, d0, r, ir) for t in ts] for A in range(n)]
        GX, GY = [], []
        for ti, t in enumerate(ts):
            f0 = F[0][ti]; S0t = f0['rt'][:, :, None] * f0['dt'] / f0['rt'][:, None, :]
            Gt = (m * I - (S0t - X.adj(S0t))) / (Y.Ehat2(rule, f0['pt']) + m * m)[:, None, None]; gx, gy = [], []
            for A in range(n):
                fa = F[A][ti]; Yb = fa['S1'] - X.adj(fa['Sb']); Xb = fa['Sb'] - X.adj(fa['S1'])
                if spin and not zero: Yb = Yb + G.VR(p, t, es[A], f1); Xb = Xb + G.VR(fa['pt'], -t, es[A], f1)
                gx.append(Gp @ Xb); gy.append(np.ascontiguousarray(np.swapaxes(Gt @ Yb, -1, -2)))
            GX.append(gx); GY.append(gy)
        f2 = 1.0 if zero else 0.5
        for A, B in pairs:
            if True:
                pr = sum(0.5 * (np.dot(GX[ti][A].reshape(-1), GY[ti][B].reshape(-1)) + np.dot(GX[ti][B].reshape(-1), GY[ti][A].reshape(-1))) for ti in range(len(ts)))
                RR = QRQ = RdQ = 0
                for ti in range(len(ts)):
                    fa, fb = F[A][ti], F[B][ti]
                    RR = RR + 0.5 * (fa['Rb'] @ fb['R1'] + fb['Rb'] @ fa['R1'])
                    QRQ = QRQ + 0.5 * ((fa['Rb'] * fa['irt'][:, None, :]) @ fb['R1'] + (fb['Rb'] * fb['irt'][:, None, :]) @ fa['R1'])
                    RdQ = RdQ + 0.5 * (fa['Rb'] @ fa['dt'] @ fb['Q1'] + fb['Rb'] @ fb['dt'] @ fa['Q1'])
                M2 = f2 * Y.Bgen(rule, D, p, np.zeros(4), G2[A][B]); R2 = (M2 - RR) / (r[:, :, None] + r[:, None, :])
                Q2 = (-R2 + QRQ) * ir[:, :, None] * ir[:, None, :]; Spp = 2 * (R2 @ (d0 * ir[:, None, :]) + RdQ + (r[:, :, None] * d0) @ Q2)
                P[A, B] += -X.tr2(Gp, Spp - X.adj(Spp)) + pr
    P = P / (N if zero else N / 2); P = np.triu(P) + np.triu(P, 1).T
    return P


def checks():
    c = {}; es = [X.INV['xy'], LAPSE, gauge_tensor(QHAT, (0, 1, 0, 0), 0.1)]
    for spin in (True, False):
        for q in (np.zeros(4), np.array([0.07, 0, 0, 0.07])):
            Pb = respB(0.3, 6, q, es, spin=spin); d = [abs(Pb[i, i].real - G.resp(0.3, 6, q, es[i], spin=spin)['Pi']) for i in range(3)]
            s = abs(G.resp(0.3, 6, q, es[0] + es[2], spin=spin)['Pi'] - (Pb[0, 0] + 2 * Pb[0, 2] + Pb[2, 2]).real)
            c[f"{'spin' if spin else 'hodge'}_q{int(np.any(q))}"] = dict(diag=max(d), polar=float(s), imag=float(np.abs(Pb.imag).max()))
    return c


if __name__ == '__main__' and sys.argv[1] == 'checks':
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.process_time(); c = checks(); c['cpu_s'] = time.process_time() - t0
    (OUT / 'checks.json').write_text(json.dumps(c, indent=1) + '\n'); print(json.dumps(c, indent=1))


# ---------------- production ----------------
FERM = (0.1, 0.2, 0.3); QL = 0.01; MB = 0.1
PAIRS = [(i, 10 + k) for i in range(10) for k in range(4)] + [(10 + k, 10 + k) for k in range(4)] + [(14, 14), (15, 15)]


def jobs():
    J = [('lapse', m, 20, QL, True) for m in FERM]
    J += [('bil', MB, 20, QB, True), ('bil', MB, 20, QB, False), ('bil', MB, 20, 0.0, True)]
    return J


def name(j):
    kind, m, L, Q, spin = j; return f"{kind}_m{m:.6f}_L{L}_Q{Q:.6f}_{'spin' if spin else 'hodge'}.json"


def job(j):
    kind, m, L, Q, spin = j; t0 = time.process_time()
    if kind == 'lapse': out = dict(resp=G.resp(m, L, [Q, 0, 0, 0], LAPSE, spin=spin))
    else:
        P = respB(m, L, Q * np.array(QHAT), tensors(), spin=spin, pairs=PAIRS)
        out = dict(P_re=P.real.tolist(), P_im_max=float(np.abs(P.imag).max()), pairs=PAIRS, tensors=[t.tolist() for t in tensors()])
    return dict(kind=kind, m=m, L=L, Q=Q, spin=spin, a=A_MAP, **out, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.9):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap_unordered(job, todo):
            j = (r['kind'], r['m'], r['L'], r['Q'], r['spin']); (REC / name(j)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(j), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9)
