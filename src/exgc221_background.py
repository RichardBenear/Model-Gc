"""Supplementary detuning-only background on the four medium graphs."""
import exgc221 as m
from exgc221_scores import np,json


def baseline(s):
    n = 1024
    rng = np.random.default_rng(220000+10*n+s)
    side = n**.25
    x = rng.random((n,4))*side
    e = rng.uniform(-.5,.5,n)
    e -= e.mean()
    L,_ = m.prev.periodic(x,side)
    q,V = np.linalg.eigh(L.toarray())
    q[0] = 0
    d = np.load(m.OUT/f"n1024_s{s}.npz")
    assert np.allclose(q,d["q"])
    trace,E = m.simulate(L,np.tile(e[:,None],4),np.zeros(n),V,q,.04)
    assert np.max(abs(E.sum(1)-trace[::5,1]))<1e-9
    a = E[:,:,0]/E[:,:,0].sum(1)[:,None]
    change = a[0]-a[40:60].mean(0)
    return dict(seed=s,tv=abs(change).sum()/2,loss=change[d["bank"]].sum(),
                lowLoss=change[d["band"]].sum(),drift=max(abs(trace[:,1,0]-trace[0,1,0])))


if __name__ == "__main__":
    with m.b.ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(baseline,range(4)))
    print(rows)
    (m.OUT/"background.json").write_text(json.dumps(rows,indent=1)+"\n")
