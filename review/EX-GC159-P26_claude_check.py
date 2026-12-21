# Claude check of EX-GC159-P26 (2026-12-21): direct numerical second derivative of the signed axial-field
# determinant (two branches p^2+b^2 +- 2|b||p_perp|, nu/2 each, W=-1/2 log det D^dag D) vs P26's K_T = 2 nu I(y). ~1 min.
import numpy as np
w=np.array([1,-2,9/7,-2/7]); a=np.array([0,.27,.72,1.35]); nu=16
def S(y): m=a+y; return float(np.sum(w*np.where(m>0,m*np.log(np.where(m>0,m,1)),0)))
xg,wg=np.polynomial.legendre.leggauss(64)
# p nodes: piecewise on [0,0.5],[0.5,1],[1,2],...,
edges=np.concatenate([[0,0.25,0.5,1],np.geomspace(2,4000,80)])
P=[];WP=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    P.append((hi-lo)/2*xg+(hi+lo)/2); WP.append((hi-lo)/2*wg)
P=np.concatenate(P); WP=np.concatenate(WP)
xt,wt=np.polynomial.legendre.leggauss(96); T=(xt+1)*np.pi/2; WT=wt*np.pi/2
def d2W(b,y):
    # second derivative in b at 0 analytically-free: use exact expansion of the sum over +- of log, done by finite differences on the integrand difference to avoid cancellation
    pp=P[:,None,None]; th=T[None,:,None]; A=a[None,None,:]
    base=np.log(pp**2+y+A)
    tot=0
    for s in (1,-1):
        tot=tot+np.log1p((b*b+s*2*b*pp*np.sin(th))/(pp**2+y+A))
    integrand=-(nu/4)*np.sum(w*tot,axis=2)*4*np.pi*pp[:,:,0]**3*np.sin(th[:,:,0])**2/(2*np.pi)**4
    return float(np.sum(WP[:,None]*WT[None,:]*integrand))
for y in (0.09,0.25):
    for h in (0.02,0.01,0.005):
        K=2*d2W(h,y)/h**2
        print(y,h,"K_T numeric",K,"formula",2*nu*S(y)/(16*np.pi**2))
