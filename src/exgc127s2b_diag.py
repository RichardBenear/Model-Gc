"""EX-GC127 Stage 2b post-gate diagnosis (development): balanced TT stiffness of spectrum C (mu 0.2, q = 2pi/64) from the linear engine on a uniform vs mapped grid. CVM, our construction."""
import sys,time; sys.path.insert(0,'src'); import exgc108 as Z, exgc127s2 as E, numpy as np
e=np.zeros((4,4)); e[1,2]=e[2,1]=1.0; q=2*np.pi/64
for mu in (0.2,):
  fl=[(f*mu,w) for f,w in E.SPEC_C]
  for L,a in ((12,0.0),(12,0.9),(20,0.9)):
    t=time.process_time(); K=0
    for m,w in fl:
        K+=w*(Z.respEw('W',m,L,[q,0,0,0],e,a=a)['Pi']-Z.respEw('W',m,L,[0,0,0,0],e,a=a)['Pi'])
    print(mu,L,a,'balanced Pi(q)-Pi(0) =',K, 'per qhat2', K/(4*np.sin(q/2)**2), 'cpu',time.process_time()-t, flush=True)
