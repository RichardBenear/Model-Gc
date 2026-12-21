from longmodel import *
n=64;z=np.arange(n)*2*np.pi/n
F=block_diag(np.array([np.ones(n),np.cos(z),np.cos(2*z)]),np.array([np.ones(n),np.cos(z),np.cos(2*z)]))
for grid,ratio,amps in [(12,1.034065135,[.025,.05]),(16,1.,[.05])]:
    mod=Model(n,grid)
    for a in amps:
        x=-a*(F[1]+ratio*F[4])
        val,g=mod.eval(x,P=F)
        emit(grid=grid,a=a,ratio=ratio,W=val,mean=g[[0,3]]/n,first=g[[1,4]]*2/n,second=g[[2,5]]*2/n)
