"""EX-GC220. Run python src/exgc220.py from repo root."""
from exgc219 import periodic, b, np, json

OUT = b.OUT.with_name("EX-GC220")
SIZES = (256,1024,4096)
BASE = np.array([[1,0,0,0],[1,1,0,0],[1,1,1,0],[2,0,0,0]])
ROT = np.array([[1,1,0,0],[1,-1,0,0],[0,0,1,1],[0,0,1,-1]])


def evolve(L,e,w,a,dt):
    z = np.exp(1j*w*a)
    A = -1j*dt*L
    def hop(z,h):
        v = z
        for k in range(8,0,-1):
            v = z+(h/k)*(A@v)
        return v
    out = []
    steps = round(.2/dt)
    for t in range(301):
        if t:
            z = hop(z,.5)
            for j in range(steps):
                z *= np.exp((-1j*dt)*(e[:,None]+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==steps-1 else 1.)
        rho = abs(z)**2-1
        u = z/abs(z)
        frame = u.mean(0)
        P = (w*(u*(frame.conj()/abs(frame))).imag).mean(0)
        H = ((z.conj()*(L@z)).real+e[:,None]*rho+4*rho**2).mean(0)
        out.append(np.stack([P,H,rho.mean(0),abs(z.mean(0))]))
    return np.array(out)


def job(pair):
    n,s = pair
    rng = np.random.default_rng(220000+10*n+s)
    side = n**.25
    x = rng.random((n,4))*side
    e = rng.uniform(-.5,.5,n)
    e -= e.mean()
    L,deg = periodic(x,side)
    modes = {256:BASE,1024:BASE@ROT,4096:2*BASE}[n]
    assert np.allclose((modes**2).sum(1)/side**2,np.arange(1,5)/16)
    c = np.cos(2*np.pi*x@modes.T/side)
    w = np.tile((c-c.mean(0))/c.std(0),2)
    a = np.repeat([.06,.60],4)
    data = dict(degree=deg,modes=modes,rayleigh=(w*(L@w)).mean(0),
                trace=evolve(L,e,w,a,.04))
    if s==0:
        data["half"] = evolve(L,e,w,a,.02)
        if n==256:
            val,v = b.eigsh(L,k=2,which="SM",v0=np.arange(n,dtype=float)+1)
            data["control"] = evolve(L,0*e,v[:,1:2]*np.sqrt(n),.001,.02)
            data["gap"] = val[1]
    name = f"n{n}_s{s}"
    np.savez_compressed(OUT/name,**data)
    print(name,flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with b.ProcessPoolExecutor(4) as pool:
        list(pool.map(job,[(n,s) for n in SIZES[::-1] for s in range(4)]))
