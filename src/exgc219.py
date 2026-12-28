"""Run from repo root with Python, NumPy and SciPy."""
import exgc217 as b
import numpy as np
from scipy.spatial import cKDTree, QhullError
from itertools import product
import json

OUT = b.OUT.with_name("EX-GC219")
NAMES = ["jitter", "A", "B", "cos"]
FIELDS = "R phase edge projection shell mid core shellH midH coreH energy norm".split()


def periodic(x, side, start=128):
    # Each central site's own translates bound its cell to a half-side box.
    # More distant copies of any point are dominated inside this box.
    n = len(x)
    images = np.vstack([x+side*np.array(k) for k in product((-1,0,1), repeat=4)])
    tree = cKDTree(images)
    adj = np.zeros((n,n))
    for i, p in enumerate(x):
        k = start
        while True:
            d, idx = tree.query(p, k=k+1)
            v = images[idx[1:k]]-p
            try:
                h = b.HalfspaceIntersection(np.c_[v, -.5*d[1:k]**2], np.zeros(4))
                radius = np.linalg.norm(h.intersections, axis=1).max()
                # Explicit boundedness: origin strictly inside normals' hull.
                if 2*radius < d[k] and np.all(h.dual_equations[:,-1] < 0):
                    break
            except QhullError:
                pass
            k *= 2
            assert k < len(images)
        adj[i,idx[1:k][h.dual_vertices] % n] = 1
        adj[i,i] = 0
    assert np.array_equal(adj, adj.T)
    deg = adj.sum(1)
    return (b.diags(deg)-b.csr_matrix(adj))/deg.mean(), deg.mean()


def prepare(n,s,torus):
    side = n**.25
    rng = np.random.default_rng(217000+10*n+s)
    x = rng.random((n,4))*side
    eps = rng.uniform(-.5,.5,n)
    eps -= eps.mean()
    jitter = rng.uniform(-.05,.05,n)
    if torus:
        L, degree = periodic(x,side)
        if s == 0 and n == 128:
            assert (L-periodic(x,side,512)[0]).nnz == 0
    else:
        L,_,_,e,_,_,meta = b.graph(n,s)
        assert np.array_equal(e,eps)
        degree = meta["degree"]
    vals, vec = b.eigsh(L,k=2,which="SM",tol=1e-11,v0=np.arange(n,dtype=float)+1)
    v = vec[:,1]*np.sqrt(n)
    if v[np.argmax(abs(v))] < 0:
        v = -v
    def scaled(w):
        def target(a):
            z = np.exp(1j*a*w)
            return np.vdot(z,L@z).real/n-.00082
        return w*b.brentq(target,0,5 if w is jitter else .6)
    c = np.cos(2*np.pi*x[:,0]/side)
    phase = np.column_stack([scaled(jitter),scaled(v),.6*v,.6*(c-c.mean())/c.std()])
    dist = np.minimum(x,side-x).min(1)
    bands = np.stack([dist<.5,(dist>=.5)&(dist<=1),dist>1])
    return x, L, eps, phase, bands, dict(gap=vals[1],degree=degree,counts=bands.sum(1).tolist())


def evolve(L, eps, phase, bands, dt):
    z = np.exp(1j*phase)
    w = (phase-phase.mean(0))/phase.std(0)
    A = L*(-1j*dt)
    weights = bands/np.maximum(1,bands.sum(1)[:,None])
    def hop(z,h):
        y = z
        for k in range(7,0,-1):
            y = z+(h/k)*(A@y)
        return y
    out = []
    steps = round(.2/dt)
    for t in range(1001):
        if t:
            z = hop(z,.5)
            for j in range(steps):
                z *= np.exp((-1j*dt)*(eps[:,None]+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==steps-1 else 1.)
        rho = abs(z)**2-1
        u = z/abs(z)
        frame = u.mean(0)
        projection = (w*(u*(frame.conj()/abs(frame))).imag).mean(0)
        edge = 1-(u.conj()*(L@u)).real.mean(0)
        H = (z.conj()*(L@z)).real-.5*(L@rho)+eps[:,None]*rho+4*rho**2
        out.append(np.vstack([abs(z.mean(0)),abs(frame),edge,projection,
                              abs(weights@z),weights@H,H.mean(0),rho.mean(0)]))
    return np.array(out)


def job(pair):
    n,s = pair
    for torus in (False,True):
        x,L,eps,phase,bands,meta = prepare(n,s,torus)
        label = f"n{n}_s{s}_" + ("periodic" if torus else "closed")
        data = dict(trace=evolve(L,eps,phase,bands,.02),meta=json.dumps(meta),phase=phase)
        if n == 512 and s == 0:
            data["half"] = evolve(L,eps,phase,bands,.01)
        np.savez_compressed(OUT/label,**data)
        print(label,flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with b.ProcessPoolExecutor(4) as pool:
        list(pool.map(job,[(n,s) for n in (2048,512,128) for s in range(4)]))
