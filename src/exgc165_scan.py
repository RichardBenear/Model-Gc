"""EX-GC165 post hoc (unscored): coarse grid scan of the bag energy to check the Nelder-Mead minima."""
import sys,time;sys.path.insert(0,'src')
import numpy as np, exgc165_bag as B
t0=time.process_time()
TH=B.TH_MIN
def par(R,w,th): 
    z=(th-TH)/(np.pi-TH); return [np.log(R),np.log(w),np.log(max(z,1e-9)/(1-z))]
for n,N in [(32,8),(16,8),(16,4),(32,4)]:
    Zs,Vs=B.tables(n);minf=2*np.sin(np.pi/(2*n))
    best=(9,None)
    for R in [4,6,9,13,18,25,35,50,70]:
        for w in [1,2,3,5,8]:
            for th in [TH*1.0001,np.pi/8,np.pi/4,np.pi/2]:
                E,info=B.energy(par(R,w,th),n,N,Zs,Vs,minf)
                r=E/(N*minf)
                if r<best[0]: best=(r,(R,w,round(th/np.pi,3)))
    print(n,N,best,flush=True)
print('cpu',time.process_time()-t0)
