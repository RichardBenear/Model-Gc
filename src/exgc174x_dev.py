"""EX-GC174X development check (cloud, 2026-12-23): construction B box L=8 (transverse 4), Bloch blocks Lt=8; 4 real spin-free scalars vs one Wilson Dirac, no ring, no PV.
Run from the repo root: python src/exgc174x_dev.py 0.3   (one mass, both signs)."""
import sys,time,json; sys.path.insert(0,'src')
import numpy as np, exgc155 as R, exgc155_run as X, exgc174x as Z, exgc156_run as S6
L=8; Lt=8; DL=0.01; Xp=R.supercell(L)
cb=R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4.,4.,float(L),4.]))
ths=S6.half_thetas(Lt); ms=[float(a) for a in sys.argv[1].split(',')]
out={}
for ch,e in (('flat',0.),('cos1',DL),('cos1',-DL),('cos2',DL),('cos2',-DL),('uni',DL),('uni',-DL)):
    t0=time.process_time(); g=R.F.Geo(cb,Xp,X.mets(L)[ch](e)); tg=time.process_time()-t0
    for m in ms:
        for s in (1,-1):
            b=f=0.
            for th in ths:
                R.set_bloch(g,th); gb,gf=Z.signed(g,s*m); b+=2*gb; f+=2*gf
            out[(ch,e,s*m)]=(b,f)
    print(ch,e,'nrisky',g.nrisky,'geo s',round(tg,1),'total s',round(time.process_time()-t0,1),flush=True)
res={}
for m in ms:
  for s in (1,-1):
    M=s*m
    def Pi(ch,which): return (out[(ch,DL,M)][which]+out[(ch,-DL,M)][which]-2*out[('flat',0.,M)][which])/DL**2
    # convention: lndet-weighted (fermion +ln|det| = -Gamma_F), signed = -(Gamma_B+Gamma_F)
    r={}
    for nm,fn in (('fermion_only',lambda ch: Pi(ch,1)*(-1)), ('signed',lambda ch: -(Pi(ch,0)+Pi(ch,1)))):
        r[nm]=dict(D=2*(fn('cos2')-fn('cos1')), uni=fn('uni'), Pi1=fn('cos1'), Pi2=fn('cos2'))
    res[M]=r; print(M, json.dumps(r),flush=True)
json.dump({str(k):v for k,v in res.items()},open('results/EX-GC174X/dev_m'+sys.argv[1]+'.json','w'),indent=1)
