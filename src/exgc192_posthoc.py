"""EX-GC192 post hoc (NOT forecast): look closely at the T2 (split-step walk) window with GR's sign pattern.
All homogeneous diagonal rates (full 3x3 matrix), larger grids, fine x, and where in k the negative part comes from."""
import exgc192 as g, numpy as np, json, time
from pathlib import Path
def mat(s, m, tau):
    q = lambda r: g.T2(s, m, tau, np.array(r, float))[0]
    d = [q(np.eye(3)[i]) for i in range(3)]; M = np.diag(d)
    for i in range(3):
        for j in range(i):
            r = np.eye(3)[i] + np.eye(3)[j]; M[i, j] = M[j, i] = (q(r) - d[i] - d[j]) / 2
    return M
def main():
    t0 = time.time(); out = []
    for L in (16, 24):
        s = g.grid(L)
        for m in (0.05, 0.2, 0.5):
            for x in ((0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4) if L == 24 else (1.0, 1.2, 1.4)):
                tau = x * np.pi / np.sqrt(12 + m * m); M = mat(s, m, tau); o = np.ones(3)
                sh = {n: float(np.array(r) @ M @ np.array(r)) for n, r in (('xy', (1, -1, 0)), ('xz', (1, 0, -1)), ('yz', (0, 1, -1)))}
                row = dict(L=L, m=m, x=x, max_hop_angle_over_pi=round(2 * tau / np.pi, 3), omega_max=g.T2(s, m, tau, g.SC)[1], scale=float(o @ M @ o), shear=sh, ratios={k: float(o @ M @ o) / v for k, v in sh.items()}, eig=np.linalg.eigvalsh(M).tolist())
                out.append(row); print(L, m, x, row['max_hop_angle_over_pi'], round(row['omega_max'], 3), '%.4f' % row['scale'], {k: round(v, 4) for k, v in sh.items()}, 'eig', np.round(row['eig'], 4), flush=True)
    Path('results/EX-GC192/EX-GC192_posthoc.json').write_text(json.dumps(dict(rows=out, wall_s=round(time.time() - t0, 1)), indent=1)); print(time.time() - t0)
main()
