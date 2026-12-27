"""Visualize direction decoding and return of the signed template."""
from exgc222 import OUT,np
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = json.loads((OUT/"scores.json").read_text())
fig,axes = plt.subplots(1,2,figsize=(11,4.6),layout="constrained")
colors = ("#006b83","#b84b1e")
data = [np.load(OUT/f"s{i}_0.02.npz") for i in range(8)]
ax = axes[0]
for i,name in enumerate(("weak","strong")):
    y = np.array([v["correct"] for v in d[name]["decode"].values()])
    bars = ax.bar(np.arange(5)+.37*(i-.5),y,.36,color=colors[i],label=name.capitalize())
    ax.bar_label(bars,fontsize=9)
ax.axhline(8,ls="--",color="#666666",lw=1,label="Chance")
ax.set(xticks=np.arange(5),xticklabels=["Direct","16 blocks","Phase","Phase +\ndensity","Shuffled"],ylim=(0,38),
       title="Launch directions identified at t = 40",ylabel="Correct out of 32")
ax.legend(loc="upper center",ncol=3,fontsize=8)
ax = axes[1]
a = np.stack([r["h1"].reshape(401,3,8)[:,:,4:]/r["h0"][0,4:] for r in data])
for j,(label,c) in enumerate(zip(["Continue","Reverse","Shuffle + reverse"],["#b84b1e","#006b83","#71509b"])):
    ax.plot(np.arange(401)*.1+40,np.median(abs(a[:,:,j]),axis=(0,2)),label=label,color=c,lw=1.6)
ax.set(xlabel="Model time",ylabel="Median absolute projection / launch",title="Strong wave after intervention at t = 40",xlim=(40,80))
ax.legend(loc="upper left",fontsize=9)
for ax in axes:
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.18)
    ax.set_axisbelow(True)
fig.savefig(OUT/"phase_memory.png",dpi=155)
