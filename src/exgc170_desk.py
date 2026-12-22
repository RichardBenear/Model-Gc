"""EX-GC170 desk checks T1, T3, T5 (spec/EX-GC170_plan.md section 4). Our construction. Seconds of CPU.
  T1  a full (2 pi) rotation acting on (a) a true Dirac spinor, (b) the Dirac-Kahler / Whitney form field used in
      EX-GC164-170 (psi -> S psi S^-1), (c) the form field with the left (spin) index only; plus the 16 forms via
      Lambda(R). Reports the sign = exp(i theta) and the lightest ring mass 2t|sin(k/2)| it gives.
  T3  spinor holonomy of closed loops of cell shape (symmetric strain): the principal frame is followed continuously
      along the loop, its rotation lifted to Spin(3) continuously; the end lift is the ring phase.
      Also the zero-angular-momentum net rotation of a deformable triangle (Wilczek-Shapere) for small loops.
  T5  signed mode counts (STr 1) for candidate vacuum content: off-shell components vs physical modes.
-> results/EX-GC170/desk_T1_T3_T5.json
"""
import json, itertools
from pathlib import Path
import numpy as np
from scipy.linalg import expm, logm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC170/desk_T1_T3_T5.json'
out = {}

# ---------------- T1 ----------------
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
g = [np.kron(s1, sk) for sk in (s1, s2, s3)] + [np.kron(s2, I2)]      # Euclidean, {g_a, g_b} = 2 delta
assert all(np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4)) for a in range(4) for b in range(4))


def spin_rot(phi, a=0, b=1):
    return expm(-0.5 * phi * g[a] @ g[b])          # rotation by phi in the (a, b) plane


def vec_rot(phi, a=0, b=1):
    R = np.eye(4); c, s = np.cos(phi), np.sin(phi)
    R[a, a] = R[b, b] = c; R[a, b] = -s; R[b, a] = s
    return R


def check_vector(phi):            # S g_mu S^-1 = R_nu_mu g_nu (S is the spin lift of R)
    S, R = spin_rot(phi), vec_rot(phi)
    return max(np.abs(S @ g[m] @ np.linalg.inv(S) - sum(R[n, m] * g[n] for n in range(4))).max() for m in range(4))


S2pi = spin_rot(2 * np.pi)
psi = np.random.default_rng(1).normal(size=(4, 4)) + 1j * np.random.default_rng(2).normal(size=(4, 4))
sign_spinor = np.trace(S2pi).real / 4
sign_DK = np.vdot(psi, S2pi @ psi @ np.linalg.inv(S2pi)).real / np.vdot(psi, psi).real
sign_left = np.vdot(psi, S2pi @ psi).real / np.vdot(psi, psi).real


def wedge_rep(R):                 # Lambda(R) on all 16 forms
    idx = [c for k in range(5) for c in itertools.combinations(range(4), k)]
    M = np.zeros((16, 16))
    for i, I in enumerate(idx):
        for j, J in enumerate(idx):
            if len(I) == len(J):
                M[i, j] = np.linalg.det(R[np.ix_(I, J)]) if I else 1.0
    return M


sign_forms = np.trace(wedge_rep(vec_rot(2 * np.pi))) / 16
sign_forms_pi = np.trace(wedge_rep(vec_rot(np.pi)))       # sanity: not identity at pi
t, n = 0.5, 12
mass = lambda th: min(2 * t * abs(np.sin((2 * np.pi * j + th) / (2 * n))) for j in range(n))
out['T1'] = dict(spin_lift_check=float(check_vector(0.7)), sign_true_spinor=float(sign_spinor),
                 sign_DK_both_indices=float(sign_DK), sign_DK_left_index_only=float(sign_left),
                 sign_16_forms_LambdaR=float(sign_forms), trace_LambdaR_at_pi=float(sign_forms_pi),
                 theta={'spinor': np.pi, 'DK_forms': 0.0, 'DK_left_only': np.pi},
                 lightest_mass_n12_t05={'theta=pi': mass(np.pi), 'theta=0': mass(0.0)})

# ---------------- T3 ----------------
def q_from_R(R):                  # unit quaternion (w, x, y, z) of a rotation, sign ambiguous
    w = np.sqrt(max(0.0, 1 + np.trace(R))) / 2
    if w > 1e-6:
        return np.array([w, (R[2, 1] - R[1, 2]) / (4 * w), (R[0, 2] - R[2, 0]) / (4 * w), (R[1, 0] - R[0, 1]) / (4 * w)])
    x = np.sqrt(max(0.0, 1 + R[0, 0] - R[1, 1] - R[2, 2])) / 2
    if x > 1e-6:
        return np.array([(R[2, 1] - R[1, 2]) / (4 * x), x, (R[0, 1] + R[1, 0]) / (4 * x), (R[0, 2] + R[2, 0]) / (4 * x)])
    y = np.sqrt(max(0.0, 1 - R[0, 0] + R[1, 1] - R[2, 2])) / 2
    if y > 1e-6:
        return np.array([(R[0, 2] - R[2, 0]) / (4 * y), (R[0, 1] + R[1, 0]) / (4 * y), y, (R[1, 2] + R[2, 1]) / (4 * y)])
    z = np.sqrt(max(0.0, 1 - R[0, 0] - R[1, 1] + R[2, 2])) / 2
    return np.array([(R[1, 0] - R[0, 1]) / (4 * z), (R[0, 2] + R[2, 0]) / (4 * z), (R[1, 2] + R[2, 1]) / (4 * z), z])


def holonomy(strain, steps=4000):
    """follow the principal frame continuously; lift to quaternions continuously; return start->end lifts."""
    E0 = None; q0 = qprev = None; Rprev = None
    for k in range(steps + 1):
        w, V = np.linalg.eigh(strain(2 * np.pi * k / steps))
        if Rprev is not None:                         # match columns (order and sign) to the previous frame
            P = np.abs(Rprev.T @ V); perm = P.argmax(axis=1); V = V[:, perm]
            V = V * np.sign(np.sum(V * Rprev, axis=0))
        elif np.linalg.det(V) < 0:
            V[:, 0] *= -1
        q = q_from_R(V)
        if qprev is not None and q @ qprev < 0:
            q = -q
        if q0 is None:
            q0, R0 = q, V.copy()
        qprev, Rprev = q, V
    # relative lift q_end * conj(q_start): a quaternion; its real part is cos(alpha/2)
    w0, v0 = q0[0], -q0[1:]
    w1, v1 = qprev[0], qprev[1:]
    rel = np.r_[w1 * w0 - v1 @ v0, w1 * v0 + w0 * v1 + np.cross(v1, v0)]
    frame_rot = R0.T @ Rprev
    # spinor lift: rel = cos(a/2) + sin(a/2) n.(i sigma); its eigenvalues exp(+-i a/2) are the ring phases theta
    a_half = float(np.arccos(np.clip(rel[0], -1, 1)))
    return dict(rel_quaternion=rel.round(6).tolist(), frame_rotation_trace=float(np.trace(frame_rot)),
                frame_rotation_over_pi=round(2 * a_half / np.pi, 9) % 4,
                ring_theta_over_pi_two_spin_states=[round(a_half / np.pi, 9), round(-a_half / np.pi, 9)])


def L2(k):                        # planar shear loop wound k times (2D strain embedded in 3D, z eigenvalue far away)
    return lambda p: np.array([[np.cos(k * p), np.sin(k * p), 0], [np.sin(k * p), -np.cos(k * p), 0], [0, 0, -3.0]])


def L3(k, around):                # 3D: base strain diag(1, 1, -2) plus a small loop; encircles the 1-2 degeneracy if around
    def f(p):
        e = 0.3 * np.array([[np.cos(k * p), np.sin(k * p), 0], [np.sin(k * p), -np.cos(k * p), 0], [0, 0, 0]])
        base = np.diag([1.0, 1.0, -2.0]) if around else np.diag([1.0, 2.0, -3.0])
        return base + e
    return f


T3 = {}
for k in (1, 2, 3, 4):
    T3[f'planar_shear_k{k}'] = holonomy(L2(k))
for k in (1, 2):
    T3[f'3D_around_degeneracy_k{k}'] = holonomy(L3(k, True))
    T3[f'3D_not_around_k{k}'] = holonomy(L3(k, False))
# Wilczek-Shapere: equal-mass triangle, zero angular momentum, shape loop of amplitude eps -> net rotation per cycle
def ws_rotation(eps, steps=20000):
    base = np.array([[1.0, 0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])
    ang = 0.0
    def shape(p):
        s = base.copy(); s[0] *= 1 + eps * np.cos(p); s[1] *= 1 + eps * np.sin(p)
        return s - s.mean(0)
    prev = shape(0)
    for k in range(1, steps + 1):
        cur = shape(2 * np.pi * k / steps)
        d = cur - prev; mid = 0.5 * (cur + prev)
        Lz = np.sum(mid[:, 0] * d[:, 1] - mid[:, 1] * d[:, 0]); Iz = np.sum(mid ** 2)
        ang -= Lz / Iz                                  # body rotation that cancels the shape's angular momentum
        prev = cur
    return ang
T3['wilczek_shapere_triangle'] = {str(e): ws_rotation(e) for e in (0.05, 0.1, 0.2, 0.4)}
out['T3'] = T3

# ---------------- T5 ----------------
# signed counts per 4D cell and ring site (boson +, fermion -). Off-shell = field components in the determinant;
# physical = propagating modes after gauge fixing (graviton 2; massive antisymmetric (Cosserat micro-rotation) 3;
# massless Proca-like 2-form 1).
fermion_components = 16          # Whitney / Dirac-Kahler: 16 complex Grassmann components = 4 Dirac
fermion_physical = 16            # 4 Dirac x 4 (particle/antiparticle x spin)
T5 = dict(fermion_components=-fermion_components, fermion_physical=-fermion_physical,
          vierbein_components=16, metric_components=10, micro_rotation_components=6,
          graviton_physical=2, micro_rotation_physical_massive=3,
          STr1_offshell=16 - fermion_components, STr1_physical=2 + 3 - fermion_physical,
          extra_bosonic_modes_needed=fermion_physical - 5,
          visser_signed_curvature_k1=dict(real_scalar=1 / 6, Weyl=1 / 6, Dirac=1 / 3,
                                          four_Dirac_DK=4 / 3,
                                          note='scalar/spinor rows from GC161 (Visser 2002 Table 1); spin-1/2-form/graviton rows not tabulated here'))
out['T5'] = T5
OUT.write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
