import os,sys,time,json
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[_k]="1"
sys.path.insert(0,'/home/user/model-gc/src')
import numpy as np, exgc137 as A, exgc137b as B, exgc139 as N
NSS=int(os.environ.get("NSS","24")); L=int(sys.argv[1]); kind=sys.argv[2]; eps=float(sys.argv[3]); s=int(sys.argv[4]); d=4; MS=(0.0,0.6,0.9,1.2)
rng=np.random.default_rng(141700000+100*L+10*(kind=='gaugez')+s); Yf=rng.random((rng.poisson(L**d),d))*L
out={}
for e in (eps,-eps):
    t0=time.process_time(); met=B.Metric(kind,eps=e,L=L,d=d,n=1); X=met.remap(Yf); C=N.Curved(X,met,L,ns=NSS); t1=time.process_time()
    C0=N.Curved(met.phi(X)%L,B.Metric('flat',L=L,d=d),L); t2=time.process_time()
    F={m:A.logdet(C.operator(m)) for m in MS}; F0={m:A.logdet(C0.operator(m)) for m in MS}; t3=time.process_time()
    out[e]=dict(D={m:F[m]-F0[m] for m in MS},inc=(C.incomplete,C0.incomplete),one=(C.onesided,C0.onesided),res=C.shoot_res,drop=C.dropped,N=C.N,E=len(C.l),tb=(t1-t0,t2-t1,t3-t2))
    print(e,out[e],flush=True)
