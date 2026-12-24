"""EX-GC180 R0b separate recompute.
(1) Lattice M(a) by a different route: finite-difference eigenvectors. For hole state |h> and particle |p>,
<p|dh/da|h> = (e_h - e_p) <p|d_a h-state>, so M = (1/L^3) sum 2 |<p(a)|h(a+da)>|^2/(da^2 (e_p - e_h)) (central
differences, gauge-free because only |overlap|^2 with p != h enters). L = 24, mu 0.05 is too small a box; use mu 0.1,
L 24 and compare with exgc180_r0b.response at the same L, mu, a.
(2) Continuum vacuum energy: per Dirac field the sea energy density is -2 int d^3p/(2pi)^3 sqrt(p^2+m^2); PV-weighted
(design A) it is finite. Computed by radial quadrature with a hard cutoff, checked for cutoff independence, and
compared with the lattice E0/a^3 (2 Dirac fields per site).
python src/exgc180_r0b_recompute.py -> results/EX-GC180/EX-GC180_R0b_recompute.json"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
src = Path('src/exgc180_r0b.py').read_text().split('BASE = np.arange')[0]; ns = {}; exec(src, ns)
hop, GAM, response = ns['hop'], ns['GAM'], ns['response']
BASE = np.arange(1, 7.0); A = np.array([[x ** p for x in BASE[3:]] for p in (0, 2, 4)]); b = -np.array([sum(x ** p for x in BASE[:3]) for p in (0, 2, 4)])
C = np.r_[np.ones(3), np.linalg.solve(A, b)]
out = {}; Hh = hop(24); da = 1e-4
for a in (0.8, 1.25):
    for m in (0.1, 0.4):
        e0, V0 = np.linalg.eigh(Hh / a + m * GAM)
        _, Vp = np.linalg.eigh(Hh / (a + da) + m * GAM); _, Vm = np.linalg.eigh(Hh / (a - da) + m * GAM)
        tot = 0.0
        for k in range(len(Hh)):
            h = e0[k] < 0; P = V0[k][:, ~h]
            # projector derivative onto the hole space (gauge-free): dPi = (Pi(a+da) - Pi(a-da)) / 2da
            Pi = lambda V: V[:, h] @ V[:, h].conj().T
            dPi = (Pi(Vp[k]) - Pi(Vm[k])) / (2 * da)
            X = P.conj().T @ dPi @ V0[k][:, h]                    # <p| dPi |h> = <p|d_a h-state>
            gap = e0[k][~h][:, None] - e0[k][h][None, :]
            tot += (2 * np.abs(X) ** 2 / gap).sum()
        fd = tot / len(Hh); ref = response(Hh, a, m)[0]
        out[f'lattice_L24_a{a}_m{m}'] = dict(finite_difference=fd, perturbative=ref, rel=fd / ref - 1)
import mpmath as mp
mp.mp.dps = 60
def rho(m, Lam):  # per Dirac field: exact antiderivative of p^2 sqrt(p^2+m^2), in 60-digit arithmetic (the PV sum cancels Lam^4)
    m, Lam = mp.mpf(m), mp.mpf(Lam); w = mp.sqrt(Lam ** 2 + m ** 2)
    I = (Lam * w * (2 * Lam ** 2 + m ** 2) - m ** 4 * mp.log((Lam + w) / m)) / 8
    return -2 * 4 * mp.pi * I / (2 * mp.pi) ** 3
ms = [mp.mpf('0.05') * j for j in range(1, 7)]
Cm = [mp.mpf(1)] * 3 + list(mp.lu_solve(mp.matrix([[x ** p for x in range(4, 7)] for p in (0, 2, 4)]),
                                         mp.matrix([-sum(mp.mpf(x) ** p for x in range(1, 4)) for p in (0, 2, 4)])))
for Lam in (1e2, 1e4):
    out[f'continuum_rho_vac_PV_Lam{Lam:g}'] = float(2 * sum(c * rho(m, Lam) for c, m in zip(Cm, ms)))   # 2 Dirac fields
out['continuum_closed_form'] = float(-sum(c * m ** 4 * mp.log(m ** 2) for c, m in zip(Cm, ms)) / (8 * mp.pi ** 2))
r = json.loads(Path('results/EX-GC180/EX-GC180_R0b.json').read_text())['runs']
out['lattice_E0_over_a3_L64'] = {k: v['E0_over_a3'] for k, v in r.items() if k.startswith('L64')}
Path('results/EX-GC180/EX-GC180_R0b_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
