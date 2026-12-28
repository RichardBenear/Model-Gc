"""python src/exgc222.py. NumPy and SciPy from GC220."""
import exgc220 as prev
from exgc220 import b, np
from scipy.optimize import brentq
from itertools import product

OUT = prev.OUT.with_name("EX-GC222")
AMP = np.repeat([.06,.60],4)
T = 40


def run(seed,dt):
    n = 1024
    rng = np.random.default_rng(220000+10*n+seed)
    side = n**.25
    x = rng.random((n,4))*side
    eps = rng.uniform(-.5,.5,(n,1))
    eps -= eps.mean()
    L,_ = prev.periodic(x,side)
    q,V = np.linalg.eigh(L.toarray())
    q[0] = 0
    omega = np.sqrt(q*(q+16))[:,None]
    low = omega[:,0]<np.pi
    w = np.cos(2*np.pi*x@prev.ROT.T/side)
    w = (w-w.mean(0))/w.std(0)
    W = np.tile(w,2)
    blocks = (x>side/2)@np.array([1,2,4,8])
    B = np.eye(16)[blocks].T
    B /= B.sum(1,keepdims=True)
    A = -1j*dt*L
    def budget(z):
        return ((z.conj()*(L@z)).real+4*(abs(z)**2-1+eps/8)**2).mean(0)
    def phase(z):
        u = z/abs(z)
        m = u.mean(0)
        return (u*m.conj()/abs(m)).imag
    def P(z):
        return (phase(z)*np.tile(W,z.shape[1]//8)).mean(0)
    def hop(z,h):
        v = z
        for k in range(8,0,-1):
            v = z+(h/k)*(A@v)
        return v
    def evolve(z):
        H = budget(z)
        error = np.zeros_like(H)
        norm = error.copy()
        snapshots = []
        history = [P(z)]
        for i in range(1,401):
            z = hop(z,.5)
            for j in range(round(.1/dt)):
                z *= np.exp((-1j*dt)*(eps+8*(abs(z)**2-1)))
                z = hop(z,.5 if j==round(.1/dt)-1 else 1.)
            error = np.maximum(error,abs(budget(z)-H))
            norm = np.maximum(norm,abs((abs(z)**2-1).mean(0)))
            history.append(P(z))
            if i in (1,10,400):
                snapshots.append(z.copy())
        return snapshots,np.array(history),error,norm

    z0 = np.exp(1j*W*AMP)
    snaps,h0,err0,norm0 = evolve(z0)
    z = snaps[-1]
    # Relative phase only, plus an optional density measurement.
    C = np.cos(omega*T)
    S = T*np.sinc(omega*T/np.pi)
    D = V.T@eps
    forward = V@(C*(V.T@w))
    signal = phase(z)
    corrected = signal+V@(S*D)
    # b(0) = cos(wT)b(T) + sin(wT)/w [(q+16)a(T)+D].
    inv = V@(C*(V.T@signal)+S*((q[:,None]+16)*(V.T@((abs(z)**2-1)/2))+D))
    def sim(u,v):
        return (u/np.linalg.norm(u,axis=0)).T@(v/np.linalg.norm(v,axis=0))
    sims = np.stack([sim(signal,w),sim(B@corrected,B@forward),sim(corrected,forward),
                     sim(inv,w),sim(signal[rng.permutation(n)]+V@(S*D),forward)])
    def matched(shape):
        result = []
        for i,u in enumerate(z.T):
            target = np.vdot(u,L@u).real
            def make(a):
                return abs(u)*np.exp(1j*a*shape[:,i])
            def f(a):
                v = make(a)
                return np.vdot(v,L@v).real-target
            hi = .2
            while f(hi)<0:
                hi *= 1.2
                assert hi<10
            result.append(make(brentq(f,0,hi,xtol=1e-14)))
        return np.column_stack(result)
    centered = np.angle(z*(z/abs(z)).mean(0).conj())
    scramble = matched(np.column_stack([rng.permutation(col) for col in centered.T])).conj()
    written = matched(W)
    start = np.hstack([z,z.conj(),scramble])
    def modal(z):
        return (q[:,None]*abs(V.T@z)**2+4*(V.T@(abs(z)**2-1+eps/8))**2)/n
    M = modal(start)
    def lowshare(z):
        return modal(z)[low].sum(0)/budget(z)
    def rate(z):
        dz = -1j*(L@z+(eps+8*(abs(z)**2-1))*z)
        Vt = V[:,low].T
        flow = (q[low,None]*((Vt@z).conj()*(Vt@dz)).real
                +4*(Vt@(abs(z)**2-1+eps/8))*(Vt@(2*(z.conj()*dz).real)))
        return 2*flow.sum(0)/n/budget(z)
    d = rate(start)
    states,h1,err1,norm1 = evolve(start)
    shares = np.stack([lowshare(t) for t in [start]+states])
    allz = np.hstack([start,written])
    checks = np.array([abs(budget(allz)-np.tile(budget(z),4)).max(),
                       abs(abs(allz)-np.tile(abs(z),4)).max(),
                       abs(M[:,:8]-M[:,8:16]).max(),abs(d[:8]+d[8:16]).max(),
                       max(err0.max(),err1.max()),max(norm0.max(),norm1.max()),
                       abs(M.sum(0)-budget(start)).max()])
    np.savez_compressed(OUT/f"s{seed}_{dt:.2f}",sims=sims,h0=h0,h1=h1,shares=shares,
                        rate=d,checks=checks,written=P(written),budget=budget(z),
                        z=z,q=q)
    print(seed,dt,checks,flush=True)


def job(seed):
    run(seed,.02)
    if seed==0:
        run(seed,.01)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with b.ProcessPoolExecutor(4) as pool:
        list(pool.map(job,range(8)))
