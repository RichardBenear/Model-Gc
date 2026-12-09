"""EX-GC130 post hoc diagnostic (logged before running, not scored): cost of a constant right-index (taste) connection
V = Cmat(w), w[z] = a J (planes zx, xy), on the flat vacuum, uniform momentum formula on the planar grid. Compares with
the Part A rotation cost (profile theta' centred), per flavour and with masses scaled by s. CVM, our construction.
python src/exgc130_posthoc.py"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import itertools, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc130 as M, exgc129 as K, exgc127s2 as E, exgc104 as X, exgc127s2c as C2, exgc108 as Z


def W_uniform_T(T, Lz, Lt, flav, a=M.AM):
    G = X.gexact(E.S4, np.eye(4)); u = np.array(list(itertools.product(range(Lt), repeat=3))) * 2 * np.pi / Lt
    kt = u - a * np.sin(u); wt = np.prod(1 - a * np.cos(u), 1); tot = np.zeros(len(flav))
    for iz in range(Lz):
        p = np.column_stack([np.full(len(kt), 2 * np.pi * iz / Lz), kt])
        dd = X.dmat(E.S4, p); Bg = C2.Y.Bgen('W', 4, p, np.zeros(4), G); w, V = np.linalg.eigh(Bg)
        Mh = V @ (np.sqrt(w)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * X.adj(V)); Sg = Mh @ dd @ Mmh
        f = np.prod(np.where(M.TAU[None, :, :] == 0, (1 + np.exp(1j * p))[:, None, :] / 2, 1), 2)
        A = Sg - X.adj(Sg) + f.conj()[:, :, None] * T[None] * f[:, None, :]
        for j, (m, _) in enumerate(flav): tot[j] += -(wt * np.linalg.slogdet(A + m * np.eye(M.NC))[1]).sum()
    return tot


if __name__ == '__main__':
    t0 = time.process_time(); out = {}; lt = 12; N = 64 * lt ** 3; a = 0.01
    s = json.loads((M.OUT / 'EX-GC130_results.json').read_text()); TT = s['A']['TT_LNO']['0.05']
    prof = 0.05 ** 2 * np.sin(2 * np.pi / 64) ** 2 / 2                     # <theta'^2>, centred difference, A 0.05
    for sc in (1.0, 0.5, 0.25):
        fl = [(m * sc, w) for m, w in M.FL]; w = np.array([x for _, x in fl], float)
        W0 = W_uniform_T(np.zeros((16, 16)), 64, lt, fl)
        for pl in ('zx', 'xy'):
            wf = np.zeros((4, 4, 4)); wf[0] = a * M.Jgen(pl); W1 = W_uniform_T(K.Cmat(wf), 64, lt, fl)
            KA = 2 * (W1 - W0) / (N * a * a)                                  # per flavour
            out[f's{sc}_{pl}'] = dict(K_A_per_flavour=KA.tolist(), K_A=float(np.dot(w, KA)),
                                      predicted_R_from_uniform=float(0.5 * np.dot(w, KA) * prof / TT) if sc == 1.0 else None)
    out['measured_R'] = s['A']['R']; out['cpu_s'] = time.process_time() - t0; out['meta'] = Z.meta()
    (M.OUT / 'posthoc_connection_mass.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
