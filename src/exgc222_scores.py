"""Summarize paired experiments and exact within-graph permutation nulls."""
from exgc222 import OUT,np
import json
from itertools import permutations


def decoding(scores,mask):
    picks = scores.argmax(-1)
    labels = np.arange(4)
    hits = (picks==labels)
    table = np.zeros((4,4),int)
    null = np.array([1.])
    for y in picks:
        table[labels,y] += 1
        counts = [sum(y==p) for p in permutations(labels)]
        null = np.convolve(null,np.bincount(counts,minlength=5)/24)
    return dict(correct=int(hits.sum()),confusion=table.tolist(),
                perGraph=hits.sum(1).tolist(),p=null[hits.sum():].sum(),
                fadedCorrect=int(hits[mask].sum()),fadedCount=int(mask.sum()))


def med(x):
    return float(np.median(x))


def main():
    rows = [np.load(OUT/f"s{i}_0.02.npz") for i in range(8)]
    half = np.load(OUT/"s0_0.01.npz")
    def stack(key):
        return np.stack([row[key] for row in rows])
    report = dict(maxChecks=np.max([r["checks"] for r in rows+[half]],axis=0).tolist())
    print(report)
    for i,key in enumerate(("weak","strong")):
        sl = slice(4*i,4*i+4)
        h0 = stack("h0")[:,:,sl]
        launch = h0[:,0]
        faded = abs(h0[:,-1]/launch)<.25
        sims = stack("sims")[:,:,sl]
        dec = {name:decoding(sims[:,j],faded) for j,name in
               enumerate(["direct","blocks","phase","inverse","shuffle"])}
        print(key,[(k,v["correct"],round(v["p"],5),v["fadedCorrect"],v["fadedCount"]) for k,v in dec.items()])
        h = stack("h1").reshape(8,401,3,8)[:,:,:,sl]/launch[:,None,None,:]
        def echo(r):
            return r["h1"][-1].reshape(3,8)[:,sl]/r["h0"][0,sl]
        diff = abs(echo(half)-echo(rows[0]))
        results = dict(decode=dec,halfDelta=diff.tolist(),
                       initialRemaining=med(abs(h0[:,-1]/launch)),
                       written=med(stack("written")[:,sl]/launch),
                       finalAbs=np.median(abs(h[:,-1]),axis=(0,2)).tolist(),
                       finalSigned=np.median(h[:,-1],axis=(0,2)).tolist(),
                       echoRange=[float(h[:,-1,1].min()),float(h[:,-1,1].max())])
        print({k:v for k,v in results.items() if k not in ("decode","halfDelta")},diff.max(axis=1))
        share = stack("shares").reshape(8,4,3,8)[:,:,:,sl]
        rate = stack("rate").reshape(8,3,8)[:,:,sl]
        results["scrambleInitialShift"] = med(abs(share[:,0,2]-share[:,0,0]))
        for j,t in enumerate((.1,1),1):
            delta = share[:,j]-share[:,0]
            obs = delta[:,:2]
            guess = rate[:,:2]*t
            power = h[:,round(t*10)]**2
            stats = dict(sign=float(np.mean(obs*guess>0)),
                         mseRatio=float(np.mean((obs-guess)**2)/np.mean(obs**2)),
                         pairedGap=med(abs(obs[:,0]-obs[:,1])),
                         opposite=float(np.mean(obs[:,0]*obs[:,1]<0)),
                         scrambledGap=med(abs(delta[:,0]-delta[:,2])),
                         powerGap=med(abs(power[:,0]-power[:,1])),
                         powerOriginal=med(power[:,0]),powerReverse=med(power[:,1]))
            results[str(t)] = stats
            print(t,{k:round(v,6) for k,v in stats.items()})
        report[key] = results
    (OUT/"scores.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
