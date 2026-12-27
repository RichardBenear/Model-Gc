"""Run python src/exgc221.py. Requires NumPy, SciPy, GC220 archive."""
import exgc220 as prev
from exgc220 import b, np

OUT = prev.OUT.with_name("EX-GC221")
AMP = np.array([.06,.60,.06,.60])


def simulate(L,eps,w,V,q,dt):
    n = len(w)
    z = np.exp(1j*w[:,None]*AMP)
    A = -1j*dt*L
    def hop(z,h):
        v = z
        for k in range(8,0,-1):
            v = z+(h/k)*(A@v)
        return v
    trace, states = [], []
    steps = round(.2/dt)
    for t in range(301):
        if t:
            z = hop(z,.5)
            for j in range(steps):
                z *= np.exp((-1j*dt)*(eps+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==steps-1 else 1.)
        rho = abs(z)**2-1
        u = z/abs(z)
        frame = u.mean(0)
        P = (w[:,None]*(u*(frame.conj()/abs(frame))).imag).mean(0)
        budget = ((z.conj()*(L@z)).real+4*(rho+eps/8)**2).mean(0)
        trace.append(np.stack([P,budget,rho.mean(0)]))
        if t%5==0:
            states.append(np.hstack([z.real,z.imag,rho+eps/8]))
    # Batch real orthogonal transforms of snapshots at integer times.
    X = (V.T@np.hstack(states)).reshape(n,61,3,4)
    E = (q[:,None,None]*(X[:,:,0]**2+X[:,:,1]**2)+4*X[:,:,2]**2)/n
    return np.array(trace), E.transpose(1,0,2)


def job(pair):
    n,s = pair
    name = f"n{n}_s{s}"
    old = np.load(prev.OUT/(name+".npz"))
    rng = np.random.default_rng(220000+10*n+s)
    side = n**.25
    x = rng.random((n,4))*side
    e = rng.uniform(-.5,.5,n)
    e -= e.mean()
    eps = e[:,None]*np.array([1,1,0,0])
    L,deg = prev.periodic(x,side)
    c = np.cos(2*np.pi*x@old["modes"].T/side)[:,0]
    w = (c-c.mean())/c.std()
    assert abs(w@(L@w)/n-old["rayleigh"][0])<1e-10
    q,V = np.linalg.eigh(L.toarray())
    assert abs(q[0])<1e-10 and q[1]>0
    q[0] = 0
    W,D = V.T@w,V.T@eps
    omega = np.sqrt(q*(q+16))
    time = np.arange(301)*.2
    arg = np.outer(time,omega)
    # b'' + omega^2 b = 0, b(0)=W*AMP, b'(0)=-D.
    linear = (np.cos(arg)@(W[:,None]**2*AMP)
              -(time[:,None]*np.sinc(arg/np.pi))@(W[:,None]*D))/n
    weights = q*W**2
    order = np.argsort(-weights)
    bank = order[:1+np.searchsorted(np.cumsum(weights[order]),.8*weights.sum())]
    single = np.cos(time*omega[order[0]])
    # Fixed low-frequency band below .50 cycles per unit.
    band = omega < np.pi
    data = dict(q=q,bank=bank,band=band,linear=linear,single=single,
                weights=weights,linearE=(weights[:,None]*AMP**2+D**2/16)/n)
    for step in ([.04,.02] if (n,s)==(1024,0) else [.04]):
        prefix = "" if step==.04 else "half_"
        trace,E = simulate(L,eps,w,V,q,step)
        assert np.max(abs(E.sum(1)-trace[::5,1]))<1e-9
        shares = E/E.sum(1,keepdims=True)
        for key,value in dict(trace=trace,initial=shares[0],late=shares[40:60].mean(0),
                              bankTrace=shares[:,bank].sum(1),bandTrace=shares[:,band].sum(1),
                              closure=np.max(abs(E.sum(1)-trace[::5,1]))).items():
            data[prefix+key] = value
    np.savez_compressed(OUT/name,**data)
    print(name,flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with b.ProcessPoolExecutor(3) as pool:
        list(pool.map(job,[(n,s) for n in prev.SIZES[::-1] for s in range(4)]))
