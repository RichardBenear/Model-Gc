"""EX-GC160 separate recompute (written before production). Different route from the engine: no FFT correlation; the
vertex is built as explicit matrices V(k', k) = diag(conj f(k')) T diag(f(k)) with an independently coded placement
factor; G by linear solve; trace of G(k) V(k,k+q) G(k+q) V(k+q,k) summed directly with k + q computed as a momentum.
Compares with the engine on a small grid (Lz 32, Lt 6) at n = 1, 4, 8, 16, and re-reads the production record to
re-derive the scored ratios at q = 0.2, 0.4 and the minimum. Shared dependencies: exgc104.dmat, exgc127s2c Bgen, the
flavour list, Clifford matrices. CVM, our construction."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import itertools, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc127s2 as E, exgc127s2c as C2, exgc129 as K
import exgc160 as ENG
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC160'


def placement(p):
    # component a lives on the cell with legs TAU[a]; a missing leg along direction i is averaged over the two sites
    out = np.ones((len(p), 16), complex)
    for a in range(16):
        for i in range(4):
            if K.TAU[a, i] == 0: out[:, a] *= 0.5 * (1 + np.exp(1j * p[:, i]))
    return out


def Aop(p):
    G0 = X.gexact(E.S4, np.eye(4)); dd = X.dmat(E.S4, p); M = C2.Y.Bgen('W', 4, p, np.zeros(4), G0)
    out = np.empty((len(p), 16, 16), complex)
    for i in range(len(p)):
        w, V = np.linalg.eigh(M[i]); S = (V * np.sqrt(w)) @ V.conj().T; Si = (V / np.sqrt(w)) @ V.conj().T
        B = S @ dd[i] @ Si; out[i] = B - B.conj().T
    return out


def K_direct(Lz, Lt, n, e, a=K.AM):
    L5 = K.LM[0] @ K.LM[1] @ K.LM[2] @ K.LM[3]; T = sum(e[d] * K.LM[d] @ L5 for d in range(4))
    u = np.array(list(itertools.product(range(Lt), repeat=3))) * 2 * np.pi / Lt; kt = u - a * np.sin(u); wt = np.prod(1 - a * np.cos(u), 1)
    q = 2 * np.pi * n / Lz; tot = 0.0
    for jz in range(Lz):
        kz = 2 * np.pi * jz / Lz
        p1 = np.column_stack([np.full(len(kt), kz), kt]); p2 = p1.copy(); p2[:, 0] += q
        A1, A2 = Aop(p1), Aop(p2); f1, f2 = placement(p1), placement(p2)
        V12 = f1.conj()[:, :, None] * T[None] * f2[:, None, :]; V21 = f2.conj()[:, :, None] * T[None] * f1[:, None, :]
        for m, c in K.FL:
            G1 = np.linalg.solve(A1 + m * np.eye(16), np.broadcast_to(np.eye(16), A1.shape))
            G2 = np.linalg.solve(A2 + m * np.eye(16), np.broadcast_to(np.eye(16), A2.shape))
            tr = np.einsum('nab,nbc,ncd,nda->n', G1, V12, G2, V21).real
            tot += c * (wt * tr).sum()
    return tot / (Lz * wt.sum())


if __name__ == '__main__':
    out = {}; Lz, Lt = 32, 6
    perfl, _ = ENG.axis_sweep(Lz, Lt, [ENG.EZ, ENG.EX]); Ke = ENG.combine(perfl)
    small = {}
    for n in (0, 1, 4, 8, 16):
        for lab, e, i in (('L', ENG.EZ, 0), ('T', ENG.EX, 1)):
            kd = K_direct(Lz, Lt, n, e); small[f'n{n}_{lab}'] = dict(direct=kd, engine=float(Ke[i, n]), rel=abs(kd / Ke[i, n] - 1))
    out['small_grid'] = small; out['max_rel'] = max(v['rel'] for v in small.values())
    p = OUT / 'records' / 'axis_L128_Lt12.json'
    if p.exists():
        R = json.loads(p.read_text()); w = np.array(R['weights']); pf = np.array(R['perflavour'])
        Kr = np.tensordot(w, pf, axes=([0], [1]))                      # independent re-sum of the flavours
        q = np.array(R['q'])[:65]; rT = Kr[1][:65] / Kr[1][0]; rL = Kr[0][:65] / Kr[0][0]
        out['production'] = dict(T_q0p2=float(np.interp(0.2, q, rT)), T_q0p4=float(np.interp(0.4, q, rT)),
                                 L_q0p2=float(np.interp(0.2, q, rL)), L_q0p4=float(np.interp(0.4, q, rL)),
                                 minT=float(rT.min()), minL=float(rL.min()), minK_T=float(Kr[1][1:65].min()), minK_L=float(Kr[0][1:65].min()))
    print(json.dumps(out, indent=1)); (OUT / 'EX-GC160_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
