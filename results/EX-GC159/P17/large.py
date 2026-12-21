from big import *
def run(n,L,raw,alt,targets):
    model=Model(n,L,raw)
    C=np.cos(np.arange(n)*2*np.pi/n)
    x0=np.zeros(2*n); h=.0004
    def grad(x):return model.eval(x)[1]
    cols=[]
    for e in np.eye(2*n)[::n]:
        col=(grad(h*e)-grad(-h*e))/(2*h)
        cols.extend(np.roll(col.reshape(2,n),k,1).ravel() for k in range(n))
    H=np.array(cols);H=(H+H.T)/2
    t=np.arange(n)*2*np.pi/n
    F=np.array([np.cos(i*t) for i in range(1,n//2+1)]+[np.sin(i*t) for i in range(1,n//2)])
    F/=np.linalg.norm(F,axis=1)[:,None]
    P=block_diag(F,F);Q=block_diag(F[:n//2],F[:n//2])[1:]
    D=-np.r_[C,np.zeros(n)]
    J=Q@H@Q.T
    slope=np.linalg.solve(J,-Q@H@D)
    prev=np.zeros(len(J));last=0
    emit(n=n,L=L,raw=raw,alt=alt,flatEig=np.linalg.eigvalsh(P@H@P.T),slope=D+Q.T@slope)
    for a in targets:
        y=prev+(a-last)*slope
        if alt:y=y+alt*a*np.linalg.eigh(J)[1][:,np.argmin(abs(np.linalg.eigvalsh(J)))]
        best=np.inf;emit(target=a)
        for it in range(12):
            x=a*D+Q.T@y
            if np.max(abs(x))>4:break
            W,g=model.eval(x)
            src=g@D*2/n
            res=np.max(abs(P.T@(P@(g-src*D))))
            emit(iteration=it,r=res,s=src)
            if res<best:best=res;rec=dict(a=a,x=x,src=src,W=W,means=g.reshape(2,n).mean(1),res=res,ratio=-x[n:]@C*2/n/a)
            if res<max(1e-10,abs(src)*1e-5):break
            f=Q@g
            if it:
                d=y-old
                J+=np.outer(f-f0-J@d,d)/(d@d)
            old=y.copy();f0=f
            y-=np.linalg.solve(J,f)
        good=best<max(1e-10,abs(rec['src'])*1e-5)
        emit(**rec,good=good,it=it+1)
        if not good:break
        slope=(y-prev)/(a-last)
        prev=y;last=a
if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),bool(int(sys.argv[3])),float(sys.argv[4]),list(map(float,sys.argv[5].split(','))))
