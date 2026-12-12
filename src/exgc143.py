"""EX-GC143 engine: photon (Whitney/Galerkin Maxwell) dispersion on periodic simplicial complexes with Bloch twist.
CVM, our construction.

Complex and Whitney local masses as in exgc133e (Poisson-Delaunay or regular Kuhn lattice, any d).
A 1-form (the photon potential A) lives on edges. Bloch twist: the field on a periodic image R of an element equals
exp(i k.L R) times its value on the stored representative, so the lowest modes carry physical wave vector k.

  M1  = Whitney 1-form Galerkin mass        (Hermitian, positive)
  K   = d1^+ M2 d1                          (curl-curl / Maxwell, annihilates gradients exactly)
  G   = d0 (edges x vertices)               (gradient)
  Q   = M1 G D0^-1 G^+ M1                   (gauge penalty; D0 = lumped vertex volume; vanishes on coexact forms)

Generalised problem (K + xi Q) v = lam M1 v. Coexact (photon) eigenpairs are those of K exactly, for any xi > 0.
d = 3 (space random, continuous time): lam = omega^2.  d = 4 (Euclidean): lam(p) = kernel eigenvalue at 4-momentum p.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import math
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
import exgc133e as E


def build(sub, L, d, seed=None):
    """Return a dict with the complex, local Whitney masses and image offsets. a = 1 (unit point density)."""
    B = float(L) * np.eye(d)
    if sub == "R":
        U = E.grid_u(L, d); T, Pu = E.kuhn(L, d)
    else:
        rng = np.random.default_rng(seed); U = E.poisson_u(L, d, rng)
        T, Pu = E.delaunay(U, B, 3.0 / L)
    cx = E.Cx(len(U), T, Pu, U)
    off = np.rint(cx.Pu - U[cx.T]).astype(np.int64)            # image of each local vertex (sorted order)
    X = cx.Pu @ B.T; J = np.swapaxes(X[:, 1:] - X[:, :1], 1, 2)
    vol = np.abs(np.linalg.det(J)) / math.factorial(d); Ji = np.linalg.inv(J)
    Gr = np.concatenate([-Ji.sum(1, keepdims=True), Ji], axis=1); Gm = np.einsum("tad,tbd->tab", Gr, Gr)
    I = (np.ones((d + 1, d + 1)) + np.eye(d + 1)) / ((d + 1) * (d + 2))
    Ml = {}
    for k in (1, 2):
        F = cx.sub[k]; nf = len(F); M = np.zeros((len(X), nf, nf)); f2 = math.factorial(k) ** 2
        for p, s in enumerate(F):
            for q, t in enumerate(F):
                acc = 0.0
                for i in range(k + 1):
                    si = s[:i] + s[i + 1:]
                    for j in range(k + 1):
                        tj = t[:j] + t[j + 1:]
                        acc = acc + ((-1) ** (i + j)) * I[s[i], t[j]] * np.linalg.det(Gm[:, list(si)][:, :, list(tj)])
                M[:, p, q] = f2 * vol * acc
        Ml[k] = M
    # local incidence edges -> triangles inside one simplex
    E1, F2 = cx.sub[1], cx.sub[2]; dl = np.zeros((len(F2), len(E1)))
    for p, s in enumerate(F2):
        for i in range(3):
            f = s[:i] + s[i + 1:]; dl[p, E1.index(f)] = (-1.0) ** i
    Kl = np.einsum("pa,tpq,qb->tab", dl, Ml[2], dl)
    D0 = np.bincount(cx.T.ravel(), weights=np.repeat(vol / (d + 1), d + 1), minlength=cx.N)
    return dict(cx=cx, off=off, L=L, d=d, Ml1=Ml[1], Kl=Kl, D0=D0, vol=vol, sub=sub, seed=seed, X=X)


def _assemble(b, Al, k):
    cx, off, L = b["cx"], b["off"], b["L"]; F = cx.sub[1]; nf = len(F)
    anc = np.stack([off[:, s[0]] for s in F], 1)                # anchor image of each local edge copy
    ph = np.exp(1j * (anc @ (np.asarray(k, float) * L)))        # (ntet, nf)
    V = np.conj(ph)[:, :, None] * Al * ph[:, None, :]
    Li = cx.loc[1]; n = cx.n[1]
    return sp.csr_matrix((V.ravel(), (np.repeat(Li, nf, 1).ravel(), np.tile(Li, (1, nf)).ravel())), shape=(n, n))


def grad(b, k):
    cx, off, L = b["cx"], b["off"], b["L"]; th = np.asarray(k, float) * L
    r, c, v = [], [], []
    for p, s in enumerate(cx.sub[1]):
        a, bb = s; e = cx.loc[1][:, p]
        r += [e, e]; c += [cx.T[:, a], cx.T[:, bb]]
        v += [-np.ones(len(e), complex), np.exp(1j * ((off[:, bb] - off[:, a]) @ th))]
    r, c, v = np.concatenate(r), np.concatenate(c), np.concatenate(v)
    key = r.astype(np.int64) * cx.N + c; _, first = np.unique(key, return_index=True)
    return sp.csr_matrix((v[first], (r[first], c[first])), shape=(cx.n[1], cx.N))


def operators(b, k):
    M1 = _assemble(b, b["Ml1"], k); K = _assemble(b, b["Kl"], k); G = grad(b, k)
    return M1, K, G


def modes(b, k, nev=None, xi=50.0, check=False):
    """Lowest coexact eigenvalues lam(k) (photon branch) and their polarisation vectors (continuum read-out)."""
    d = b["d"]; nev = nev or (d - 1)
    M1, K, G = operators(b, k)
    MG = M1 @ G; Q = MG @ sp.diags(1.0 / b["D0"]) @ MG.conj().T
    A = (K + xi * Q).tocsc()
    w, V = sl.eigsh(A, k=nev + 3, M=M1.tocsc(), sigma=0.0, which="LM", tol=1e-12)
    o = np.argsort(w); w, V = w[o], V[:, o]
    gfrac = np.array([np.linalg.norm(G.conj().T @ (M1 @ V[:, i])) for i in range(len(w))])
    out = dict(lam=w, gfrac=gfrac)
    if check:
        out["KG"] = float(abs(K @ G).max()); out["herm"] = float(max(abs(K - K.conj().T).max(), abs(M1 - M1.conj().T).max()))
    return out


def lam_photon(b, k, xi=50.0):
    r = modes(b, k, xi=xi); d = b["d"]
    return r["lam"][: d - 1], r


def lam_fast(b, k, nev=None, want=None):
    """Production route: shift-invert of K - sigma M1 just below k^2 (no gauge penalty, no extra fill).
    Gradient (null) modes map to -1/sigma, far from the photon branch; they are filtered by the coexact check."""
    d = b["d"]; nev = nev or (d - 1); kk = float(np.dot(k, k))
    M1, K, G = operators(b, k)
    sig = kk * (1.0 - 0.5 * kk); A = (K - sig * M1).tocsc()
    lu = sl.splu(A, permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
    op = sl.LinearOperator(A.shape, matvec=lu.solve, dtype=complex)
    w, V = sl.eigsh(K, k=nev + 2, M=M1, sigma=sig, OPinv=op, which="LM", tol=1e-13)
    MV = M1 @ V; gf = np.linalg.norm(G.conj().T @ MV, axis=0) / np.sqrt(np.real(np.sum(V.conj() * MV, 0)))
    ok = gf < 1e-6; w = np.sort(w[ok])
    return w[:nev], dict(nconv=int(ok.sum()), gmax=float(gf[ok].max()) if ok.any() else np.nan)
