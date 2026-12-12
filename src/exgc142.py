"""EX-GC142 engine: lapse stiffness of the counted Maxwell (photon) vacuum, planar geometry.  CVM, our construction.
Lattice gauge field A on links of an L x L_perp^2 periodic cubic lattice, lapse N_x varying from plane to plane.
Counted Hamiltonian (rule U / U-geometric, d = 3): H = 1/2 sum_links a E^2 + 1/2 sum_plaq b (curl A)^2 with
a = (link rate)^2 and b = (plaquette rate)^2 (E^2 N^(d-1), B^2 N^(5-d)).  Cell rates: in-plane cells N_x; cells
spanning planes x, x+1: sqrt(N_x N_{x+1}) (rule G) or (N_x + N_{x+1})/2 (rule A).
Zero-point energy E0 = 1/2 sum omega, omega^2 = eig(a^1/2 C^H b C a^1/2); pure-gauge (gradient) modes have omega = 0
and drop out (Gauss law).  Block-diagonal in transverse momentum (ky, kz); 3L x 3L per block.
Local normal ordering (LNO, as GC86/90): a uniform lattice at rate N has omega = N^2 omega_1, so the uniform
zero-point energy per site is eps(N) = N^2 eps_1; subtract sum_x L_perp^2 eps(N_x).
Pi(k) = second derivative of E_ren along delta N_x = e cos(2 pi j x / L), per site (same normalisation as exgc90)."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np
import exgc87 as F


def rates(N, rule):
    Np = np.roll(N, -1)
    return N.copy(), (np.sqrt(N * Np) if rule == 'G' else 0.5 * (N + Np))


def curl(L, ky, kz):
    """C: (3L plaquettes) x (3L links).  Links [Ax(0..L-1), Ay, Az]; plaquettes [Bxy (spans x,x+1), Bzx (spans), Byz (in plane)]."""
    I = np.eye(L); S = np.roll(I, 1, axis=1)          # (S f)[x] = f[x+1]
    Dx = S - I; dy = (np.exp(1j * ky) - 1) * I; dz = (np.exp(1j * kz) - 1) * I; Z = np.zeros((L, L))
    return np.block([[-dy, Dx, Z], [dz, Z, -Dx], [Z, -dz, dy]]).astype(complex)


def block_omega(L, N, rule, ky, kz, C=None, n0=0):
    """Mode frequencies of one transverse block.  The n0 smallest eigenvalues are the pure-gauge (gradient) modes,
    exactly zero in exact arithmetic for any N (Gauss law); they are set to zero so round-off sqrt(1e-15) does not
    enter E0.  n0 is the flat-block count (setup); gate G2 checks the count and the gap above it."""
    n_in, n_sp = rates(N, rule); C = curl(L, ky, kz) if C is None else C
    a = np.concatenate([n_sp, n_in, n_in]) ** 2                  # links: Ax spans planes; Ay, Az in plane
    b = np.concatenate([n_sp, n_sp, n_in]) ** 2                  # plaquettes: xy, zx span planes; yz in plane
    sa = np.sqrt(a); M = (sa[:, None] * (C.conj().T @ (b[:, None] * C))) * sa[None, :]
    w2 = np.linalg.eigvalsh(M); w = np.sqrt(np.clip(w2, 0, None)); w[:n0] = 0.0
    return w, w2


def E0(N, rule, TR, Cs, n0s=None):
    L = len(N); n0s = [0] * len(TR) if n0s is None else n0s
    return 0.5 * sum(c * block_omega(L, N, rule, *k, C=Cs[i], n0=n0s[i])[0].sum() for i, (k, c) in enumerate(TR))


def setup(L, with_n0=False):
    TR = F.transverse(L); Cs = [curl(L, *k) for k, _ in TR]
    if not with_n0: return TR, Cs
    n0s = []
    for i, (k, _) in enumerate(TR):
        w2 = block_omega(L, np.ones(L), 'G', *k, C=Cs[i])[1]; n0s.append(int((w2 < 1e-9 * w2.max()).sum()))
    return TR, Cs, n0s


def eps1(L, TR, Cs, n0s=None):
    return E0(np.ones(L), 'G', TR, Cs, n0s) / L ** 3


def Pi(L, j, rule, TR=None, Cs=None, n0s=None, EPS=(0.01, 0.02), Efun=None):
    """Pi(k) per site for delta N_x = e cos(2 pi j x/L); Richardson (4 v(e1) - v(e2))/3.  LNO: E_ren = E0 - sum_sites
    N_x^2 eps1, whose second derivative per site is 2 eps1, so Pi_ren = Pi_raw - 2 eps1.  Efun(N) overrides the
    block route (used by the separate full-3D path)."""
    if Efun is None:
        if TR is None: TR, Cs, n0s = setup(L, True)
        Efun = lambda N: E0(N, rule, TR, Cs, n0s)
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L; e0 = Efun(np.ones(L)); v = []
    for e in EPS: v.append((Efun(1 + e * c) + Efun(1 - e * c) - 2 * e0) / e ** 2 / sd)
    raw = (4 * v[0] - v[1]) / 3; e1 = e0 / L ** 3
    return dict(L=L, j=j, rule=rule, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi_raw=raw, eps1=e1, Pi_ren=raw - 2 * e1,
                v=v, C_eps=abs(v[0] - v[1]) / abs(v[0] - 2 * e1) if v[0] != 2 * e1 else 0.0)


def fitK(rows):
    """GC85/90 fit: quadratic in khat^2 through j = 1-3; K = linear coefficient; j = 4 is a held-out check."""
    kh = np.array([r['khat2'] for r in rows]); P = np.array([r['Pi_ren'] for r in rows])
    c = np.polyfit(kh[:3], P[:3], 2)
    return dict(K=float(c[1]), Pi0_fit=float(c[2]), quad=float(c[0]), j4_pred=float(np.polyval(c, kh[3])), j4=float(P[3]))
