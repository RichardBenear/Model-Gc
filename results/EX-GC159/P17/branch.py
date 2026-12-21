from model17 import *
def run(n,L,raw=False,targets=(.01,.05,.15,.3,.5,.75,1.),sign=1,full=False):
    model=Model(n,L,raw)
    # orthonormal Fourier coordinates, excluding means. Reflection only for root search.
    j=2*np.pi*np.arange(n)/n
    C=np.array([np.cos(i*j) for i in range(1,n//2+1)]+[np.sin(i*j) for i in range(1,n//2)]).T
    C/=np.linalg.norm(C,axis=0)
    P=block_diag(C,C)
    Q=block_diag(C[:,:n//2],C[:,:n//2])[:,1:]
    def G(x):return model.eval(x)[1]
    h=2e-4;eye=np.eye(2*n)
    def H(x,flat=False):
        if flat:
            z=[]
            for a in [0,n]:
                col=(G(h*eye[a])-G(-h*eye[a]))/(2*h)
                z.extend(np.roll(col.reshape(2,n),k,axis=1).ravel() for k in range(n))
            M=np.array(z).T
        else:
            M=np.array([(G(x+h*e)-G(x-h*e))/(2*h) for e in eye]).T
        return (M+M.T)*.5
    base=H(np.zeros(2*n),True)
    direction=-sign*np.r_[np.cos(j),np.zeros(n)]
    J=Q.T@base@Q
    slope=np.linalg.solve(J,-Q.T@base@direction)
    g0=G(np.zeros(2*n))
    emit(n=n,L=L,raw=raw,baseEig=np.linalg.eigvalsh(P.T@base@P),baseGrad=g0,linear=direction+Q@slope)
    prev=np.zeros(n-1);last=0
    for a in targets:
        guess=prev+(a-last)*slope
        def fun(y):return Q.T@G(a*direction+Q@y)
        def solve(y,J):
            return root(fun,y,jac=lambda y:J,options={'xtol':1e-7,'maxfev':36})
        sol=solve(guess,J)
        y=sol.x
        x=a*direction+Q@y
        val,g=model.eval(x)
        src=-g[:n]@np.cos(j)*2/n
        res=np.max(abs(P@(P.T@(g+src*np.r_[np.cos(j),np.zeros(n)]))))
        good=res<max(1e-10,abs(src)*1e-5)
        hh=None
        if full or a in (.3,1.) or not good:
            hh=H(x)
            J=Q.T@hh@Q
        emit(a=a,x=x,W=val,src=src,res=res,good=good,means=g.reshape(2,n).mean(1),ratio=-x[n:]@np.cos(j)*2/n/a/sign,
          nit=sol.nfev,step=np.linalg.norm(y-guess),eig=np.linalg.eigvalsh(P.T@hh@P) if hh is not None else None,
          fixedEig=np.linalg.eigvalsh(Q.T@hh@Q) if hh is not None else None)
        if not good:break
        slope=(y-prev)/(a-last)
        prev=y;last=a
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),bool(int(sys.argv[3])))
