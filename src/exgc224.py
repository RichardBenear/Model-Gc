"""EX-GC224. Run python src/exgc224.py in repo root (NumPy, SciPy)."""
from exgc222 import prev, np, b, brentq
import json

OUT = prev.OUT.with_name("EX-GC224")
TIMES = list(range(5,51,5))


def grid(t,j):
    if j == 0:
        return list(range(4,10))
    mid = int(np.floor(1.5+.7*t))
    return list(range(max(3,mid-6),mid+7))+[44]


def validation_grid(t,j):
    if j==0:
        return [5,6,7,8]
    forecast = round(1+.7*t)
    return [forecast-5,forecast,forecast+4,44]


def trial(args):
    seed,dt = args
    n = 1024
    rng = np.random.default_rng(220000+10*n+seed)
    x = rng.random((n,4))*n**.25
    e = rng.uniform(-.5,.5,(n,1))
    e -= e.mean()
    L,_ = prev.periodic(x,n**.25)
    c = np.cos(2*np.pi*x@prev.ROT.T/n**.25)
    w = (c-c.mean(0))/c.std(0)
    direction = seed%4
    launch = np.exp(1j*w[:,direction,None]*np.array([.06,.60]))
    def energy(z):
        return ((z.conj()*(L@z)).real+4*(abs(z)**2-1+e/8)**2).mean(0)
    def projection(z):
        u = z/abs(z)
        return w.T@(u*u.mean(0).conj()/abs(u.mean(0))).imag/n
    P0 = projection(launch)[direction]
    A = L*(-1j*dt)
    steps = round(.1/dt)
    def hop(z,h):
        v = z
        for k in range(8,0,-1):
            v = z+(h/k)*(A@v)
        return v
    def unit(z):
        for _ in range(10):
            z = hop(z,.5)
            for j in range(steps):
                z *= np.exp((-1j*dt)*(e+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==steps-1 else 1.)
        return z

    noise = rng.normal(size=(n,1))
    noise = (noise-noise.mean())/noise.std()
    z = launch.copy()
    near = z*np.exp(1j*noise*1e-7)
    snapshots, growth = {}, []
    drift = 0.
    times = [30,50] if seed>=8 else (TIMES if dt==.02 else [10,30,45])
    for t in range(1,max(times)+1):
        pair = unit(np.hstack([z,near]))
        z,y = pair[:,:2],pair[:,2:]
        drift = max(drift,float(abs(energy(z)-energy(launch)).max()))
        overlap = (z.conj()*y).mean(0)
        delta = y*(overlap.conj()/abs(overlap))-z
        size = np.sqrt((abs(delta)**2).mean(0))
        growth.append(np.log2(size/1e-7))
        near = z+delta*(1e-7/size)
        near /= np.sqrt((abs(near)**2).mean(0))
        if t in times:
            snapshots[t] = z.copy()
    out = dict(growth=np.cumsum(growth,axis=0).tolist(),forwardDrift=drift,results={})
    for t,z in snapshots.items():
        H = energy(z)
        states,labels = [],[]
        for j in (0,1):
            u = z[:,j]/abs(z[:,j])
            theta = np.angle(u*u.mean().conjugate())
            for bits in (validation_grid(t,j) if seed>=8 else grid(t,j))+[0]:
                if bits:
                    step = 2*np.pi/2**bits
                    angle = np.rint(theta/step)*step
                    def state(scale):
                        return abs(z[:,j])*np.exp(-1j*angle*scale)
                    def f(a):
                        return energy(state(a)[:,None])[0]-H[j]
                    if abs(f(1))<1e-14:
                        scale = 1.
                    else:
                        hi = 1.
                        while f(hi)<0 and hi<100:
                            hi *= 1.1
                        if f(hi)<0:
                            continue
                        scale = brentq(f,0,hi,xtol=1e-14)
                    states.append(state(scale))
                else:
                    states.append(z[:,j].conj())
                labels.append((j,bits))
        y = np.column_stack(states)
        init = energy(y)
        gap = max(abs(init[i]-H[j]) for i,(j,_) in enumerate(labels))
        drift = 0.
        for _ in range(t):
            y = unit(y)
            drift = max(drift,float(abs(energy(y)-init).max()))
        P = projection(y)
        rec = dict(gap=gap,drift=drift,norm=float(abs((abs(y)**2).mean(0)-1).max()),cases=[{},{}])
        for i,(j,bits) in enumerate(labels):
            ratio = -P[direction,i]/P0[j]
            rec["cases"][j][bits] = [ratio,bool(.9<=ratio<=1.1 and P[:,i].argmin()==direction)]
        out["results"][t] = rec
        (OUT/f"s{seed}_{dt:.2f}.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
        print(seed,dt,t,flush=True)


if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    import sys
    if "--validation" in sys.argv:
        with b.ProcessPoolExecutor(4) as pool:
            list(pool.map(trial,[(s,.02) for s in range(8,16)]))
        sys.exit()
    with b.ProcessPoolExecutor(9) as pool:
        list(pool.map(trial,[(0,.01)]+[(s,.02) for s in range(8)]))
