"""Run python src/exgc225.py from repo root. NumPy, SciPy and GC220."""
from exgc222 import prev, np, b, brentq
import json

OUT = prev.OUT.with_name("EX-GC225")
LEVEL = np.array([0,.01,.03,.06,.10,.15,.20,.25,.30,.35,.40,.45,.50,.55,.60,.70,.80])
M = len(LEVEL)


def job(args,levels=LEVEL,end=120,extra=False):
    n,s,dt = args
    rng = np.random.default_rng(220000+10*n+s)
    x = rng.random((n,4))*n**.25
    e = rng.uniform(-.5,.5,(n,1))
    e -= e.mean()
    L,_ = prev.periodic(x,n**.25)
    modes = prev.ROT if n==1024 else np.eye(4,dtype=int)
    c = np.cos(2*np.pi*x@modes.T/n**.25)[:,s%4]
    w = (c-c.mean())/c.std()
    q,V = np.linalg.eigh(L.toarray())
    low = q*(q+16)<np.pi**2
    q = q[low,None]
    U = V[:,low].T.copy()
    def H(z):
        r = abs(z)**2-1
        return ((z.conj()*(L@z)).real+e*r+4*r*r).mean(0)
    P = np.exp(1j*w[:,None]*levels)
    target = H(P)
    def density(d):
        return np.sqrt(1+d*w)
    d = np.array([0.]+[brentq(lambda a:H(density(a)[:,None])[0]-v,0,.999/(-w.min()),
                               xtol=1e-14) for v in target[1:]])
    z0 = np.hstack([P,np.sqrt(1+w[:,None]*d)])
    H0 = H(z0)
    assert abs(H0[:len(levels)]-H0[len(levels):]).max()<1e-9
    def observe(z):
        u = z/abs(z)
        frame = u.mean(0)
        edge = 1-(u.conj()*(L@u)).real.mean(0)
        budget = H(z)+np.mean(e**2)/16
        slow = (q*abs(U@z)**2+4*(U@(abs(z)**2-1+e/8))**2).mean(0)*len(q)/n
        return np.stack([abs(frame),edge,1-slow/budget])
    A = -1j*dt*L
    def hop(z,h):
        y = z
        for k in range(8,0,-1):
            y = z+(h/k)*(A@y)
        return y
    def unit(z):
        z = hop(z,.5)
        steps = round(1/dt)
        for j in range(steps):
            z *= np.exp((-1j*dt)*(e+8*(abs(z)**2-1)))
            z = hop(z,.5 if j==steps-1 else 1.)
        return z
    z = z0.copy()
    noise = rng.normal(size=(n,1))
    noise = (noise-noise.mean())/noise.std()
    near = z*np.exp(1j*noise*1e-7)
    growth = [np.zeros(2*len(levels))]
    trace = [observe(z)]
    drift = norm = 0.
    snaps = {}
    for t in range(1,end+1):
        z,y = np.hsplit(unit(np.hstack([z,near])),2)
        overlap = (z.conj()*y).mean(0)
        delta = y*(overlap.conj()/abs(overlap))-z
        size = np.sqrt((abs(delta)**2).mean(0))
        growth.append(growth[-1]+np.log2(size/1e-7))
        near = z+delta*(1e-7/size)
        near /= np.sqrt((abs(near)**2).mean(0))
        drift = max(drift,abs(H(z)-H0).max())
        norm = max(norm,abs((abs(z)**2).mean(0)-1).max())
        trace.append(observe(z))
        if t in (20,40):
            snaps[t] = z.copy()
    data = dict(growth=np.array(growth),trace=np.array(trace),H=H0,d=d,
                drift=drift,norm=norm,levels=levels)
    if extra:
        np.savez_compressed(OUT/f"extended_s{s}",**data)
        return
    path = OUT/f"n{n}_s{s}_{dt:.2f}"
    print(path.name,"growth",flush=True)
    def native(z):
        u = z[:,:M]/abs(z[:,:M])
        frame = u.mean(0)
        return np.r_[w@(u*frame.conj()/abs(frame)).imag/n,w@(abs(z[:,M:])**2-1)/n]
    idx = np.flatnonzero(np.tile(LEVEL,2)>0)
    denom = native(z0.conj())[idx]
    for T,snapshot in snaps.items():
        quant = snapshot.conj().copy()
        for i in idx:
            u = snapshot[:,i]/abs(snapshot[:,i])
            step = 2*np.pi/4096
            angle = step*np.rint(np.angle(u*u.mean().conj())/step)
            def state(f):
                return abs(snapshot[:,i])*np.exp(-1j*f*angle)
            energy = H(snapshot[:,i,None])[0]
            scale = brentq(lambda f:H(state(f)[:,None])[0]-energy,0,1.5,xtol=1e-14)
            quant[:,i] = state(scale)
        y = np.hstack([snapshot.conj(),quant])
        h = H(y)
        data[f"gap{T}"] = abs(h[:2*M]-h[2*M:]).max()
        for _ in range(T):
            y = unit(y)
            drift = max(drift,abs(H(y)-h).max())
            norm = max(norm,abs((abs(y)**2).mean(0)-1).max())
        data[f"echo{T}"] = np.stack([native(a)[idx]/denom for a in np.hsplit(y,2)])
    data.update(drift=drift,norm=norm)
    np.savez_compressed(path,**data)
    print(path.name,"done",flush=True)


def extend(seed):
    job((256,seed,.04),LEVEL[:11],240,True)


if __name__=="__main__":
    import sys
    OUT.mkdir(exist_ok=True)
    if "--extend" in sys.argv:
        with b.ProcessPoolExecutor(6) as pool:
            list(pool.map(extend,range(8)))
        sys.exit()
    jobs = [(1024,i,.04) for i in range(8)]+[(1024,0,.02)]
    jobs += [(256,i,.04) for i in range(8)]+[(256,0,.02)]
    with b.ProcessPoolExecutor(9) as pool:
        list(pool.map(job,jobs))
