"""Post hoc diagnostics for phase sign and weak scrambled echoes."""
from exgc222_scores import OUT,np,json,decoding
rows = [np.load(OUT/f"s{i}_0.02.npz") for i in range(8)]
result = {}
for i,name in enumerate(("weak","strong")):
    sl = slice(i*4,i*4+4)
    sims = np.stack([d["sims"][0,sl] for d in rows])
    mask = np.stack([abs(d["h0"][-1,sl]/d["h0"][0,sl])<.25 for d in rows])
    direct = decoding(abs(sims),mask)
    # Pair the linear phase reading with the density contribution alone.
    density = []
    from exgc222 import prev
    for seed,d in enumerate(rows):
        n = 1024
        side = n**.25
        rng = np.random.default_rng(220000+10*n+seed)
        x = rng.random((n,4))*side
        e = rng.uniform(-.5,.5,(n,1))
        e -= e.mean()
        c = np.cos(2*np.pi*x@prev.ROT.T/side)
        w = (c-c.mean(0))/c.std(0)
        L,_ = prev.periodic(x,side)
        q,V = np.linalg.eigh(L.toarray())
        q[0] = 0
        q = q[:,None]
        o = np.sqrt(q*(q+16))
        S = 40*np.sinc(40*o/np.pi)
        # a(T) = q*S*b(0) - (1-C)*D/(q+16)
        observed = V.T@((abs(d["z"][:,sl])**2-1)/2)+(1-np.cos(40*o))*(V.T@e)/(q+16)
        model = q*S*(V.T@w)
        density.append((observed/np.linalg.norm(observed,axis=0)).T@(model/np.linalg.norm(model,axis=0)))
    result[name] = dict(unsigned=direct,density=decoding(np.stack(density),mask))
    print(name,direct["correct"],result[name]["density"]["correct"])
(OUT/"extra.json").write_text(json.dumps(result,indent=1)+"\n")
