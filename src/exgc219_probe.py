"""Paired small phase kick on a slab. Compare with unperturbed evolution."""
from exgc219 import prepare, OUT, np, json, b


def probe(s):
    result = {}
    for torus in (False,True):
        x,L,eps,_,_,_ = prepare(2048,s,torus)
        x = x[:,0]
        side = 2048**.25
        bands = np.stack([x<.5, abs(x-1.5)<.25, x>side-.5])
        weights = bands/bands.sum(1)[:,None]
        kick = .01*np.exp(-.5*((x-1.5)/.25)**2)
        z = np.exp(1j*kick[:,None]*np.array([-1,1]))
        def rhs(z):
            return -1j*((L@z)+(eps[:,None]+8*(abs(z)**2-1))*z)
        out = []
        h = .005
        for t in range(1601):
            if t%10==0:
                response = np.angle(z[:,1]*z[:,0].conj())/.02
                out.append([t*h,*(weights@response)])
            a = h*rhs(z)
            b1 = h*rhs(z+a/2)
            c = h*rhs(z+b1/2)
            z += (a+2*b1+2*c+h*rhs(z+c))/6
        result["periodic" if torus else "closed"] = out
    return result


if __name__ == "__main__":
    with b.ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(probe,range(4)))
    (OUT/"probe.json").write_text(json.dumps(rows)+"\n")
    for key in rows[0]:
        a = np.median([row[key] for row in rows],axis=0)
        print(key,a[:41:5].round(4))
