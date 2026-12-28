"""GC226 desk checks. Run from repository root with NumPy and SciPy."""
import exgc219 as old
from exgc219 import b, np, json
from scipy.optimize import root
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import shortest_path

OUT = old.OUT.with_name("EX-GC226")
G = 8.


def ground(L,e):
    n = len(e)
    def fun(v):
        s,mu = v[:-1],v[-1]
        return np.r_[L@s+(e+G*(s*s-1)-mu)*s,s@s-n]
    sol = root(fun,np.r_[np.ones(n),0.],tol=1e-12)
    assert sol.success and min(sol.x[:-1])>0 and max(abs(fun(sol.x)))<1e-9
    return sol.x[:-1],sol.x[-1]


def check(kind,seed):
    n = 64
    rng = np.random.default_rng(226000+seed)
    x = rng.random((n,4))*n**.25
    if kind=="periodic":
        L = old.periodic(x,n**.25)[0].toarray()
    else:
        L = b.graph(n,seed)[0].toarray()
    e = rng.uniform(-.5,.5,n)
    e -= e.mean()
    s,mu = ground(L,e)
    K = L+np.diag(e+G*(s*s-1)-mu)
    A = K+np.diag(2*G*s*s)
    W = np.diag(np.diag(L))-L
    # Build the phase Laplacian from its edges, enforcing the exact row
    # sum rather than inverting the approximate stationary solve residual.
    links = s[:,None]*W*s
    B = np.diag(links.sum(1))-links
    assert np.linalg.eigvalsh(B)[1]>1e-10
    probe = np.eye(n)[0]
    p = np.linalg.solve(A,s)
    r = np.linalg.solve(A,s*probe)
    dx = -r+p*(s@r)/(s@p)
    h = 1e-4
    fd = (ground(L,e+h*probe)[0]-ground(L,e-h*probe)[0])/(2*h)
    # Compare the linear phase response to a balanced external source,
    # then verify that a net source cannot satisfy the closed equation.
    Bplus = np.linalg.pinv(B,hermitian=True,rcond=1e-12)
    balanced = probe-np.eye(n)[1]
    net = probe-B@Bplus@probe
    # Localized amplitude and phase pulse, no forcing. Integrate signed
    # cut flux as an independent edge sum; compare to norm on the inside.
    region = shortest_path(W,directed=False,unweighted=True,indices=0)<=1
    cut = W[region][:,~region]
    z0 = s.astype(complex)
    z0[0] *= 1.14*np.exp(.6j)
    z0[1] = np.sqrt(s[1]**2-s[0]**2*(1.14**2-1))
    def rhs(t,state):
        z = state[:-1]
        flux = 2*np.imag(np.vdot(z[region],cut@z[~region]))
        return np.r_[-1j*(L@z+(e+G*(abs(z)**2-1)-mu)*z),flux]
    sol = solve_ivp(rhs,(0,12),np.r_[z0,0j],method="DOP853",
                    t_eval=np.linspace(0,12,121),rtol=1e-11,atol=1e-13)
    assert sol.success
    z = sol.y[:-1]
    norm = (abs(z[region])**2).sum(0)
    u = z-s[:,None]
    a,c = u.real,u.imag
    nonlinear = G*(abs(u)**2*(s[:,None]+u)+2*s[:,None]*a*u)
    F = L@z+(e[:,None]+G*(abs(z)**2-1)-mu)*z
    # Independently reconstruct nonlinear current divergence.
    div = (u.conj()*(W@u)).imag
    current = (z.conj()*(W@z)).imag
    energy = ((z.conj()*(L@z)).real+e[:,None]*(abs(z)**2-1)+4*(abs(z)**2-1)**2).sum(0)
    checks = dict(phaseMatrix=np.max(abs(B-s[:,None]*K*s)),null=max(abs(K@s)),fd=max(abs(fd-dx)),fixedNorm=abs(s@dx),
        balanced=max(abs(B@Bplus@balanced-balanced)),uniformResidual=max(abs(net-1/n)),
        cut=max(abs(norm-norm[0]+sol.y[-1].real)),energy=max(abs(energy-energy[0])),
        norm=max(abs((abs(z)**2).sum(0)-n)),
        nonlinear=np.max(abs(F-(A@a+1j*(K@c)+nonlinear))),
        divergence=np.max(abs(current+B@(c/s[:,None])-div)))
    assert all(v<(1e-5 if k=="fd" else 1e-8) for k,v in checks.items()),checks
    amin = np.linalg.eigvalsh(A)[0]
    assert amin>=2*(G-np.ptp(e))-1e-9
    return dict(kind=kind,seed=seed,n=n,mu=mu,density=[min(s*s),max(s*s)],gap=amin,
                phaseGap=np.linalg.eigvalsh(B)[1],siteResponse=dx[0],
                inverseDiagonal=r[0]/s[0],rawCutIntegral=sol.y[-1,-1].real,
                cutNormChange=norm[-1]-norm[0],checks=checks)


if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    rows = [check(k,s) for k in ("periodic","clipped") for s in range(4)]
    print("gap",min(r["gap"] for r in rows),max(r["gap"] for r in rows))
    print({k:float(max(r["checks"][k] for r in rows)) for k in rows[0]["checks"]})
    (OUT/"checks.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
