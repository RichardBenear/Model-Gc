"""Illustrate one specified paired realization."""
from exgc221 import OUT, np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = np.load(OUT/"n4096_s0.npz")
fig,axes = plt.subplots(2,2,figsize=(11,6.8),layout="constrained")
t = np.arange(301)*.2
for j,a in enumerate((.06,.60)):
    ax = axes[0,j]
    ax.plot(t,d["linear"][:,j]/a,color="#c0551a",lw=1.6,label="Independent modes")
    ax.plot(t,d["trace"][:,0,j]/a,color="#006791",lw=1.4,label="Full interaction")
    ax.set(title=f"Initial phase spread {a:.2f} radians",ylim=(-1.15,1.15))
    ax = axes[1,j]
    ax.plot(100*d["bankTrace"][:,j],lw=2,color="#006791",label="Starting modes")
    ax.plot(100*d["bandTrace"][:,j],lw=2,color="#22804d",label="All modes below 0.50")
    ax.set(ylim=(0,100),xlabel="Model time")
    for ax in axes[:,j]:
        ax.set_xlim(0,60)
        ax.grid(alpha=.2)
        ax.spines[["top","right"]].set_visible(False)
axes[0,0].set_ylabel("Signed wave / initial spread")
axes[1,0].set_ylabel("Share of energy budget (%)")
axes[0,0].legend(loc="upper right",fontsize=9)
axes[1,0].legend(loc="upper right",fontsize=9)
fig.suptitle("One periodic network   /   4,096 sites, seed 0, standard detuning",weight="bold")
fig.savefig(OUT/"fading.png",dpi=155)
