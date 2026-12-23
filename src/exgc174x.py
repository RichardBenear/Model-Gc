"""EX-GC174X engine: shared-strain bosons for the construction-B spinor (exgc147 Geo on the GC155 regular points).
Fermion: the exgc137b Curved operator D(m) (Wilson r = 1, exact geodesics, Spin(4) transport U), optionally with an
internal-ring twisted mass i mu gamma5 V (GC171/174C: per ring mode k, mass M_k = t(1 - cos k), mu_k = t sin k).
Boson ("spin-free square"): D0 = the same operator with every spin transport U replaced by the identity, and
  P_B = (1/4) tr_spin [D0^dagger D0]  (+ mu_k^2 V^2 for the ring),
a scalar operator built only from the edge weights, edge directions at each site (dot products) and cell volumes.
On flat or uniformly strained regular points D^dagger D = P_B (x) I_4 exactly, so 4 real scalars cancel one Dirac
field.  Signed vacuum per block: Gamma = 2 ln det P_B - ln|det D|   (4 real scalars = 2 complex).
CVM, our construction.  Plan: spec/EX-GC174X_plan.md."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
import exgc137b as B

G4 = B.gam(4); G5 = G4[0] @ G4[1] @ G4[2] @ G4[3]          # Hermitian, anticommutes with all gamma_a (checked)


def fermion(g, m, mu=0.0, r=1.0):
    D = g.operator(m, r)
    if mu: D = D + sp.kron(sp.diags(g.V), sp.csc_matrix(1j * mu * G5), format='csc')
    return D.tocsc()


def spinfree(g, m, r=1.0):
    U = g.U; g.U = np.broadcast_to(np.eye(4, dtype=complex), U.shape).copy()
    try: return g.operator(m, r).tocsc()
    finally: g.U = U


def boson(g, m, mu=0.0, r=1.0):
    D0 = spinfree(g, m, r); DD = (D0.conj().T @ D0).tocsr(); N = g.N
    P = sum(DD[a::4, a::4] for a in range(4)) / 4.0
    if mu: P = P + sp.diags((mu * g.V) ** 2)
    return P.tocsc(), DD


def offtrace(DD, P):
    """max |D^dag D - P (x) I_4| (identity check)."""
    R = (DD - sp.kron(P, sp.eye(4), format='csr')).tocoo(); return float(np.max(np.abs(R.data))) if R.nnz else 0.0


def logdet(K):
    lu = sl.splu(K.tocsc(), permc_spec='COLAMD'); return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def signed(g, m, mu=0.0, mu_b=None):
    """(Gamma_B, Gamma_F) for one block: Gamma_B = 2 ln det P_B(mu_b), Gamma_F = -ln|det D(mu)|."""
    P, _ = boson(g, m, mu if mu_b is None else mu_b)
    return 2 * logdet(P), -logdet(fermion(g, m, mu))
