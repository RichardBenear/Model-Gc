"""Plot measured reconstruction thresholds and separate perturbation experiment."""
from exgc224 import OUT,TIMES,np,json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = json.loads((OUT/"scores.json").read_text())
t = np.array(TIMES)
fig,ax = plt.subplots(1,2,figsize=(11,5),layout="constrained")
colors = ["#096d86","#bb481c"]
for j,key in enumerate(("weak","strong")):
    levels = np.array([v["levels"] for v in d[key]["delays"].values()],float)
    summary = d[key]["summary"]
    ax[0].fill_between(t,levels[:,0],levels[:,2],color=colors[j],alpha=.16)
    ax[0].plot(t,levels[:,1],"-o",ms=5,color=colors[j],label=key.capitalize())
    a = np.array([json.loads((OUT/f"s{s}_0.02.json").read_text())["growth"] for s in range(8)])[:,:,j]
    for y in a:
        ax[1].plot(np.arange(1,51),y,color=colors[j],alpha=.16)
    ax[1].plot(np.arange(1,51),np.median(a,axis=0),color=colors[j],lw=2.5,label=key.capitalize())
ax[0].plot(t,1+.7*t,"--",color="#30333a",label="GC223 strong forecast")
ax[0].set(title="Phase precision for collective recovery",ylabel="Bits per site with exact amplitudes",ylim=(0,None))
ax[1].set(title="Growth of a small perturbation",ylabel="Cumulative doublings of separation")
for a in ax:
    a.grid(alpha=.18)
    a.set_xlabel("Elapsed model time")
    a.spines[["top","right"]].set_visible(False)
    a.legend(loc="upper left",frameon=False)
fig.savefig(OUT/"law.png",dpi=155)
