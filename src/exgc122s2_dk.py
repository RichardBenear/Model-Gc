"""EX-GC122 Stage 2: counted Dirac-Kahler (Hodge) operators on a 2+1 CDT complex (EXPLORATORY; CVM, our construction).

Every simplex is a regular Euclidean tetrahedron of edge 1 (CDT with alpha = 1), circumcentric duals.
The Hodge stars use only cell counts: *0(v) = n_v V/4 (tets at v), *1(e) = q_e x kite (tets at e),
*2 and *3 constants. 1/2 ln det(m^2 + Delta_DK) = ln det(m^2 + L1) + ln det(m^2 + L3) (checked to machine
precision in development; gate D1 in the plan).
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, time
from itertools import combinations
V = 1/(6*np.sqrt(2)); A = np.sqrt(3)/4
KITE = 0.5*(1/(2*np.sqrt(3)))*(1/(2*np.sqrt(6)))*2   # area of the dual-face piece of an edge per tet
DUAL_EDGE = 1/np.sqrt(6)

def complex_from(tets):
    """tets: (N3,4) int array of vertex ids. Returns simplices (sorted tuples) and incidence matrices."""
    tets = np.sort(np.asarray(tets), axis=1)
    N3 = len(tets)
    # faces
    fc = np.concatenate([tets[:, [1,2,3]], tets[:, [0,2,3]], tets[:, [0,1,3]], tets[:, [0,1,2]]])
    fu, finv = np.unique(fc, axis=0, return_inverse=True)
    finv = finv.ravel()
    # D2: tets x faces, sign (-1)^i for face omitting vertex i
    rows = np.tile(np.arange(N3), 4); sg = np.repeat([1, -1, 1, -1], N3)
    D2 = sp.csr_matrix((sg, (rows, finv)), shape=(N3, len(fu)))
    ec = np.concatenate([fu[:, [1,2]], fu[:, [0,2]], fu[:, [0,1]]])
    eu, einv = np.unique(ec, axis=0, return_inverse=True); einv = einv.ravel()
    NF = len(fu)
    D1 = sp.csr_matrix((np.repeat([1, -1, 1], NF), (np.tile(np.arange(NF), 3), einv)), shape=(NF, len(eu)))
    vu, vinv = np.unique(eu.ravel(), return_inverse=True)
    NE = len(eu)
    D0 = sp.csr_matrix((np.concatenate([-np.ones(NE), np.ones(NE)]),
                        (np.tile(np.arange(NE), 2), np.concatenate([vinv.reshape(NE, 2)[:, 0], vinv.reshape(NE, 2)[:, 1]]))),
                       shape=(NE, len(vu)))
    # counts
    nv = np.bincount(np.searchsorted(vu, tets.ravel()), minlength=len(vu))
    # q_e: tets per edge = (faces per edge)/2 *... count via tet->edge incidence
    te = np.concatenate([tets[:, list(p)] for p in combinations(range(4), 2)])
    eidx = {tuple(e): i for i, e in enumerate(map(tuple, eu))} if False else None
    # vectorised lookup of edges
    key = lambda a: a[:, 0].astype(np.int64) * (1 << 31) + a[:, 1]
    ek = key(eu); order = np.argsort(ek)
    pos = order[np.searchsorted(ek[order], key(te))]
    qe = np.bincount(pos, minlength=NE)
    S = [nv * V / 4, qe * KITE, np.full(NF, DUAL_EDGE / A), np.full(N3, 1 / V)]
    return dict(D=[D0, D1, D2], S=S, n=[len(vu), NE, NF, N3], nv=nv, qe=qe)

def laplacians(c):
    D, S = c["D"], c["S"]
    L = []
    for k in range(4):
        sh = sp.diags(np.sqrt(S[k])); shi = sp.diags(1/np.sqrt(S[k]))
        M = sp.csr_matrix((c["n"][k], c["n"][k]))
        if k > 0:
            M = M + sh @ D[k-1] @ sp.diags(1/S[k-1]) @ D[k-1].T @ sh
        if k < 3:
            M = M + shi @ D[k].T @ sp.diags(S[k+1]) @ D[k] @ shi
        L.append(sp.csc_matrix(M))
    return L

def logdet(M, m2):
    n = M.shape[0]
    lu = sla.splu(sp.csc_matrix(M + m2 * sp.identity(n)), permc_spec="COLAMD")
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))
