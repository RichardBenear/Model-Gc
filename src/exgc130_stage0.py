"""EX-GC130 Stage 0 (exploratory, desk check): two facts the plan's forecasts rest on. No lattice vacuum, no data.
 (1) Clifford algebra on the 16 Dirac-Kahler components (exgc116.clifford): a general contorsion K_abc acting on the left
     (spinor) index, 1/4 K_abc L^a L^b L^c, has an anti-Hermitian part that depends ONLY on the totally antisymmetric
     (axial) part of K. The vector and tensor parts (20 of 24 components) drop out exactly.
 (2) Continuum Pauli-Villars forecast for the cost of a uniform axial torsion b_d (operator term b_d L^d L^5) with
     GC118 design A: W = 1/2 K_T b^2 per unit volume, K_T = 4 x sum_i c_i m_i^2 ln m_i^2 / (2 pi^2) (4 tastes), checked
     by direct integration of the exact spectrum lambda^2 = p_par^2 + (|p_perp| +- b)^2. Also the rough size of the q^2
     correction from the transverse vacuum-polarisation coefficient sum c ln(1/m^2) / (12 pi^2).
Plan: spec/EX-GC130_plan.md. CVM, our construction.      python src/exgc130_stage0.py
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
from scipy import integrate
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc116 as G, exgc118 as H, exgc108 as Z

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC130'


def algebra(seed=1, trials=20):
    _S, LM, RM, LR, TAU = G.clifford(); L = [np.array(x) for x in LM]; R = [np.array(x) for x in RM]
    L5 = L[0] @ L[1] @ L[2] @ L[3]
    rng = np.random.default_rng(seed); tv, ax = [], []
    for _ in range(trials):
        K = rng.normal(size=(4, 4, 4)); K = K - K.transpose(0, 2, 1)
        P = sum(round(np.linalg.det(np.eye(3)[list(p)])) * K.transpose(p) for p in itertools.permutations(range(3))) / 6
        def op(K):
            C = sum(K[a, b, c] * L[a] @ L[b] @ L[c] for a, b, c in itertools.product(range(4), repeat=3)) / 4
            return (C - C.conj().T) / 2
        tv.append(np.abs(op(K - P)).max()); ax.append(np.abs(op(P)).max())
    return dict(
        clifford_err=float(max(np.abs(L[a] @ L[b] + L[b] @ L[a] - 2 * (a == b) * np.eye(16)).max() for a in range(4) for b in range(4))),
        L_hermitian_err=float(max(np.abs(x - x.conj().T).max() for x in L)),
        L5_square_err=float(np.abs(L5 @ L5 - np.eye(16)).max()),
        LdL5_antiherm_err=float(max(np.abs(L[d] @ L5 + (L[d] @ L5).conj().T).max() for d in range(4))),
        L5_commutes_with_R=float(max(np.abs(L5 @ r - r @ L5).max() for r in R)),
        vector_tensor_part_max=float(max(tv)), axial_part_min=float(min(ax)))


def continuum():
    FL = H.weights(H.SETS['A']); m = np.array([a for a, _ in FL]); c = np.array([float(w) for _, w in FL])
    S2 = float((c * m ** 2 * np.log(m ** 2)).sum()); S0 = float((c * np.log(m ** 2)).sum())
    Kd = S2 / (2 * np.pi ** 2)

    def W(b):
        def f(pp, pr):
            t = sum(-ci * (np.log(pp ** 2 + (pr + b) ** 2 + mi ** 2) + np.log(pp ** 2 + (pr - b) ** 2 + mi ** 2)
                           - 2 * np.log(pp ** 2 + pr ** 2 + mi ** 2)) for mi, ci in zip(m, c))
            return t * 4 * np.pi * pr ** 2 * 2 / (2 * np.pi) ** 4
        return integrate.dblquad(f, 0, 60, 0, 60, epsabs=1e-13, epsrel=1e-10)[0]
    direct = {str(b): 2 * W(b) / b ** 2 for b in (0.01, 0.02)}
    kin = -S0 / (12 * np.pi ** 2)                      # transverse q^2 coefficient per Dirac (vector-current estimate)
    qh2 = 4 * np.sin(np.pi / 64) ** 2
    return dict(masses=m.tolist(), weights=c.tolist(), STr=[float((c * m ** k).sum()) for k in (0, 2, 4)],
                sum_c_m2_lnm2=S2, sum_c_lnm2=S0, K_T0_per_Dirac=Kd, K_T0_DK_4tastes=4 * Kd,
                direct_2W_over_b2_per_Dirac=direct, q2_coeff_per_Dirac_estimate=kin,
                range_lattice_units_estimate=float(np.sqrt(kin / Kd)), ratio_minus1_at_q_2pi_64_estimate=float(kin * qh2 / Kd))


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    r = dict(algebra=algebra(), continuum=continuum(), meta=Z.meta())
    (OUT / 'EX-GC130_stage0.json').write_text(json.dumps(r, indent=1, default=float)); print(json.dumps(r, indent=1, default=float))
