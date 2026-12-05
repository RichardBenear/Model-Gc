"""EX-GC116 (exploratory): spinor-coupled counted Dirac-Kahler fermions. D_spin = D_Hodge + V_R, with
V_R = -1/4 omega_mu^{ab} L^mu R_ab (removes the spin connection from the right, "taste", index; GC115/plan Stage A).
L_mu = E_mu + E_mu^T, R_mu = (E_mu - E_mu^T) Gamma on the 16 cochain components of a cell (commuting Clifford algebras).
Linearised omega_mu ab = 1/2 (d_b h_a mu - d_a h_b mu) (symmetric vierbein, de + omega^e = 0), lattice derivative
i 2 sin(t/2), placed at the hypercube centre (per-axis interpolation (1 + e^{ip})/2 for cells not extended along that
axis), metric profile as in exgc106 (cube-constant, cos(q.(y + 1/2))). Second-order V_R has no zero-transfer part for
a single cosine profile, so contact terms are unchanged. Engine otherwise exgc108.respEw (Whitney, mapped grid).
Plan: spec/EX-GC116_plan.md. CVM, our construction.
  python src/exgc116.py checks | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z
from exgc113 import SPEC
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC116'
A_MAP = 0.9; SIGN = -1.0


@lru_cache(None)
def clifford():
    S = X.lat(4); n = S['n']; G = S['Gam']; E = [np.zeros((n, n)) for _ in range(4)]
    for u, l, i, s in S['ups']: E[i][u, l] = s
    Lm = [e + e.T for e in E]; Rm = [(e - e.T) @ G for e in E]
    LR = {(mu, a, b): Lm[mu] @ (0.5 * (Rm[a] @ Rm[b] - Rm[b] @ Rm[a])) for mu in range(4) for a in range(4) for b in range(4) if a < b}
    tau = np.array(S['taus'])
    return S, Lm, Rm, LR, tau


def VR(p, t, e, f1, sign=SIGN):
    """Bloch block of V_R mapping p -> p + t (complex allowed), metric profile f1 * e * exp(i t.(y + 1/2))."""
    S, Lm, Rm, LR, tau = clifford(); e = np.asarray(e, float); s = 2 * np.sin(np.asarray(t, complex) / 2)
    C = np.zeros((16, 16), complex)
    for (mu, a, b), M in LR.items():
        om = 0.5 * 1j * (s[b] * e[a, mu] - s[a] * e[b, mu]) * f1
        if om != 0: C = C + om * M
    C = sign * 0.25 * 2 * C                                   # -1/4 sum_{a,b} = -1/2 sum_{a<b}
    pt = p + t
    inn = np.prod(np.where(tau[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)          # (N, 16) per sigma
    out = np.prod(np.where(tau[None, :, :] == 0, (1 + np.exp(-1j * pt))[:, None, :] / 2, 1), 2)        # (N, 16) per tau
    return out[:, :, None] * C[None] * inn[:, None, :] * np.exp(0.5j * np.sum(t))


def resp(m, L, q, e, a=A_MAP, spin=True, rule='W'):
    """exgc108.respEw with the spinor correction added to the first-order vertex (real q)."""
    D = 4; S = X.lat(D); q = np.asarray(q, float); zero = not np.any(q); N = L ** D; I = np.eye(S['n']); G1, G2 = X.gf(D, e)
    con = pr = 0j; f1 = 1.0 if zero else 0.5
    for lo in range(0, N, Y.CHUNK):
        p, w = Z.mgrid(L, D, lo, min(N, lo + Y.CHUNK), a)
        S0, fo, Spp = Y.pieces(rule, D, p, q, G1, G2, zero)
        Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
        con += -X.tr2(Gp, Spp - X.adj(Spp))
        for t, (S1, Sb, pt, rt) in fo.items():
            t = np.array(t); dt = X.dmat(S, pt); S0t = rt[:, :, None] * dt / rt[:, None, :]
            Gt = (m * I - (S0t - X.adj(S0t))) / (Y.Ehat2(rule, pt) + m * m)[:, None, None]
            Yb = S1 - X.adj(Sb); Xb = Sb - X.adj(S1)                    # p -> p+t ; p+t -> p
            if spin and not zero: Yb = Yb + VR(p, t, e, f1); Xb = Xb + VR(pt, -t, e, f1)
            pr += 0.5 * 2 * X.tr2(Gp @ Xb, Gt @ Yb)
    sd = N if zero else N / 2
    return dict(Pi=float((con + pr).real / sd), contact=float(con.real / sd), pair=float(pr.real / sd), imag=float(abs((con + pr).imag) / sd))


# ---------------- pre-run checks ----------------
def taste_proj(A):
    S, Lm, Rm, LR, tau = clifford(); out = 0
    for k in range(5):
        for sub in itertools.combinations(range(4), k):
            B = np.eye(16)
            for i in sub: B = B @ Rm[i]
            out = out + B @ A @ np.linalg.inv(B)
    return out / 16


def checks():
    S, Lm, Rm, LR, tau = clifford(); c = {}
    c['clifford'] = max([float(np.abs(Lm[a] @ Lm[b] + Lm[b] @ Lm[a] - 2 * (a == b) * np.eye(16)).max()) for a in range(4) for b in range(4)]
                        + [float(np.abs(Rm[a] @ Rm[b] + Rm[b] @ Rm[a] - 2 * (a == b) * np.eye(16)).max()) for a in range(4) for b in range(4)]
                        + [float(np.abs(Lm[a] @ Rm[b] - Rm[b] @ Lm[a]).max()) for a in range(4) for b in range(4)])
    # S2a anti-Hermiticity: VR(p+t, -t) = -VR(p, t)^+ at real momenta
    rng = np.random.default_rng(1); p = rng.uniform(-3, 3, (5, 4)); t = np.array([0.3, -0.2, 0.1, 0.4]); e = X.tt_basis((1, 1, 0), 4)['x']
    c['antiherm'] = float(np.abs(VR(p + t, -t, e, 0.5) + X.adj(VR(p, t, e, 0.5))).max())
    # S2b taste check: the taste-nontrivial part of the Hodge first-order vertex is cancelled by V_R (sign test), p = 0
    G1, G2 = X.gf(4, e); rows = {}
    for tq in (0.01, 0.02):
        for name, tv in (('time', [0, 0, 0, tq]), ('110', [tq / np.sqrt(2), tq / np.sqrt(2), 0, 0])):
            tv = np.array(tv); p0 = np.zeros((1, 4)); S0, fo, Spp = Y.pieces('W', 4, p0, tv, G1, G2, False)
            S1, Sb, pt, rt = fo[tuple(tv)]; A = (S1 - X.adj(Sb))[0]; V = VR(p0, tv, e, 0.5)[0]
            nt = lambda M: float(np.linalg.norm(M - taste_proj(M)))
            rows[f'{name}_{tq}'] = dict(hodge=nt(A), plus=nt(A + V), minus=nt(A - V))
    c['taste'] = rows
    # S1 uniform: spin correction absent at q = 0
    c['uniform_equal'] = abs(resp(0.3, 6, np.zeros(4), X.INV['xy'])['Pi'] - Z.respEw('W', 0.3, 6, np.zeros(4), X.INV['xy'], A_MAP)['Pi'])
    c['hodge_limit'] = abs(resp(0.3, 6, [0, 0, 0, 0.1], X.INV['xy'], spin=False)['Pi'] - Z.respEw('W', 0.3, 6, np.array([0, 0, 0, 0.1]), X.INV['xy'], A_MAP)['Pi'])
    return c


if __name__ == '__main__' and sys.argv[1] == 'checks':
    OUT.mkdir(parents=True, exist_ok=True); c = checks(); (OUT / 'checks.json').write_text(json.dumps(c, indent=1) + '\n'); print(json.dumps(c, indent=1))


# ---------------- production ----------------
MU = 0.1; FERM = (0.1, 0.2, 0.3); BOS = (round(np.sqrt(7 / 3) * MU, 12), round(np.sqrt(28 / 3) * MU, 12))
QM = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5); QS = 0.01
SPATIAL = (('111', 'x'), ('110', 'p'), ('110', 'x'))


def jobs():
    J = [('tim', m, 20, round(x * MU, 12), 'xy', True) for m in FERM for x in QM]                     # P2 (and P1 at Q <= 0.02)
    J += [('tim', m, 20, QS, k, True) for m in FERM for k in ('xx', 'xxyy')]                           # P4 temporal invariants
    J += [('spa', m, 20, QS, f'{d}_{t}', True) for m in FERM for d, t in SPATIAL]                     # P4 spatial, fermions
    J += [('spa', m, 20, QS, f'{d}_{t}', False) for m in BOS for d, t in SPATIAL]                     # P4 spatial, bosons (Hodge)
    J += [('tim', m, L, Q, 'xy', True) for m, L in ((0.05, 24), (0.15, 20)) for Q in (0.005, 0.01, 0.02)]   # P1 extra masses
    J += [('tim', m, 24, 0.05, 'xy', True) for m in FERM]                                               # S3 grid
    J += [('tim', 0.15, 20, 0.0, 'xy', True)]                                                            # P1: Q = 0 not in GC113/114 at L 20
    return J


def name(j):
    kind, m, L, Q, lab, spin = j; return f"{kind}_m{m:.6f}_L{L}_Q{Q:.6f}_{lab}_{'spin' if spin else 'hodge'}.json"


def job(j):
    kind, m, L, Q, lab, spin = j; t0 = time.process_time()
    if kind == 'tim': r = resp(m, L, [0, 0, 0, Q], X.INV[lab], spin=spin)
    else:
        d, t = lab.split('_'); n = np.array(X.DIRS[d], float); n /= np.linalg.norm(n); r = resp(m, L, [*(Q * n), 0], X.tt_basis(X.DIRS[d], 4)[t], spin=spin)
    return dict(kind=kind, m=m, L=L, Q=Q, label=lab, spin=spin, a=A_MAP, resp=r, cpu_s=time.process_time() - t0, meta=Z.meta())


def run(stop_h=1.4):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as pool:
        for r in pool.imap(job, todo):
            j = (r['kind'], r['m'], r['L'], r['Q'], r['label'], r['spin']); (REC / name(j)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(j), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


if __name__ == '__main__' and sys.argv[1] == 'run':
    run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.4)
