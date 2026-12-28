"""Run from repo root with Python, SciPy, NumPy and the GC222 archive."""
import exgc222 as base
from exgc222 import prev, np, b, brentq
from scipy.sparse.csgraph import breadth_first_order
import json

OUT = base.OUT.with_name("EX-GC223")
BITS = (4,6,8,12,16,24,32,40)


def designs(x,L,V,z,bits_list):
    n = len(z)
    rho = abs(z)**2-1
    u = z/abs(z)
    theta = np.angle(u*u.mean().conjugate())
    yield "exact",rho,theta
    yield "phaseOnly",np.zeros(n),theta
    for m in (2,4,8):
        ids = (x*m/n**.25).astype(int)@(m**np.arange(4))
        _,idx = np.unique(ids,return_inverse=True)
        v = np.bincount(idx,u.real)+1j*np.bincount(idx,u.imag)
        yield f"blocks{m}",rho,np.angle(v[idx]*u.mean().conjugate())
    for k in (32,128,512):
        U = V[:,1:k+1]
        yield f"modes{k}",rho,U@(U.T@theta)
    order,parent = breadth_first_order(L,0,directed=False)
    assert len(order)==n
    dif = np.angle(u*u[parent.clip(0)].conj())
    for bits in (0,8,16,32):
        step = 2*np.pi/2**bits
        edges = np.rint(dif/step)*step if bits else dif
        path = np.zeros(n)
        for i in order[1:]:
            path[i] = path[parent[i]]+edges[i]
        v = np.exp(1j*path)
        yield f"tree{bits}",rho,np.angle(v*v.mean().conjugate())
    for bits in bits_list:
        step = 2*np.pi/2**bits
        angles = np.rint(theta/step)*step
        yield f"phase{bits}",rho,angles
        scale = 2**(bits-1)
        r = np.clip(np.rint(rho*scale),-scale,scale-1)/scale
        yield f"joint{bits}",r-r.mean(),angles


def job(seed,refine=False):
    n = 1024
    rng = np.random.default_rng(220000+10*n+seed)
    x = rng.random((n,4))*n**.25
    eps = rng.uniform(-.5,.5,n)
    eps -= eps.mean()
    L,_ = prev.periodic(x,n**.25)
    q,V = np.linalg.eigh(L.toarray())
    c = np.cos(2*np.pi*x@prev.ROT.T/n**.25)
    w = (c-c.mean(0))/c.std(0)
    direction = seed%4
    cols = [direction,direction+4]
    launch = np.exp(-1j*w[:,direction,None]*np.array([.06,.60]))
    def energy(z):
        return ((z.conj()*(L@z)).real+4*(abs(z)**2-1+eps[:,None]/8)**2).mean(0)
    def projection(z):
        u = z/abs(z)
        return w.T@(u*u.mean(0).conj()/abs(u.mean(0))).imag/n
    P0 = projection(launch)[direction]
    def evolve(z,T,dt):
        A = -1j*dt*L
        H = energy(z)
        drift = np.zeros_like(H)
        def hop(z,h):
            v = z
            for k in range(8,0,-1):
                v = z+(h/k)*(A@v)
            return v
        steps = round(.1/dt)
        for t in range(10*T):
            z = hop(z,.5)
            for j in range(steps):
                z *= np.exp((-1j*dt)*(eps[:,None]+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==steps-1 else 1.)
            if t%10==9:
                drift = np.maximum(drift,abs(energy(z)-H))
        return z,drift
    for dt in ([.02,.01] if seed==0 and not refine else [.02]):
        archive = np.load(base.OUT/f"s{seed}_{dt:.2f}.npz")
        assert np.allclose(q,archive["q"])
        for T in (40,20):
            snapshot = archive["z"][:,cols] if T==40 else evolve(launch.conj(),20,dt)[0]
            target = energy(snapshot)
            records,states,keys = {},[],[]
            for j in range(2):
                extra = (5,7,9,10) if j==0 else (
                    (14,15,17,18,20,22,26) if T==20 else (26,28,29,30,31,33,34,36,38))
                for name,r,theta in designs(x,L,V,snapshot[:,j],extra if refine else BITS):
                    if refine and not (name.startswith("joint") or
                                       (name.startswith("phase") and name!="phaseOnly")):
                        continue
                    key = f"{j}_{name}"
                    records[key] = None
                    if r.min()<=-1:
                        continue
                    amp = np.sqrt(1+r)
                    def state(a):
                        return amp*np.exp(-1j*a*theta)
                    def residual(a):
                        return energy(state(a)[:,None])[0]-target[j]
                    if abs(residual(1))<1e-14:
                        factor = 1.
                    else:
                        hi = 1.
                        if residual(0)>0:
                            continue
                        while residual(hi)<0 and hi<100:
                            hi *= 1.1
                        if residual(hi)<0:
                            continue
                        factor = brentq(residual,0,hi,xtol=1e-14)
                    keys.append((key,j))
                    states.append(state(factor))
                    records[key] = dict(factor=factor)
            estimates = np.column_stack(states)
            H = energy(estimates)
            final,drift = evolve(estimates,T,dt)
            P = projection(final)
            for i,(key,j) in enumerate(keys):
                y = final[:,i]
                overlap = np.vdot(launch[:,j],y)
                error = np.linalg.norm(y*overlap.conj()/abs(overlap)-launch[:,j])/np.linalg.norm(launch[:,j]-1)
                ratio = P[direction,i]/P0[j]
                correct = int(np.argmin(P[:,i]))==direction
                records[key].update(ratio=ratio,error=error,correct=correct,
                    ok=bool(correct and .9<=ratio<=1.1),micro=bool(error<=.1),
                    gap=abs(H[i]-target[j]),drift=drift[i],norm=abs(np.mean(abs(y)**2)-1))
            path = OUT/("extra" if refine else "")/f"s{seed}_{T}_{dt:.2f}.json"
            path.write_text(json.dumps(records,indent=1,allow_nan=False)+"\n")
            print(path.name,flush=True)


def refine_job(seed):
    job(seed,True)


if __name__=="__main__":
    import sys
    refine = "--refine" in sys.argv
    if refine:
        (OUT/"extra").mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True)
    with b.ProcessPoolExecutor(8) as pool:
        list(pool.map(refine_job if refine else job,range(8)))
