"""P3 post hoc archive analysis. Run python src/exgc159p3.py from repo root.
Optional --bundle reads staged GitHub records keyed by repository path.
"""
from pathlib import Path
import json,sys,csv,itertools,math
import numpy as np
files={}
if '--bundle' in sys.argv:
    for f in Path('.').glob('bundle*.json'): files.update(json.loads(f.read_text()))
def read(p):
    v=files[p] if files else json.loads(Path(p).read_text())
    assert v['out']['incomplete']==0
    return v['out']
def row(r):
    suf='1' if 'cos1' in r else ''
    a=[r['uni'],r['cos'+suf]+r['sin'+suf]]
    if 'cos2' in r: a.append(r['cos2']+r['sin2'])
    if 'D' in r: assert abs(a[2]-a[1]-r['D'])<1e-8
    return a
def sd(x): return np.std(x,ddof=1)
def cov(x,y): return np.cov(x,y)[0,1]
def cor(x,y): return cov(x,y)/(sd(x)*sd(y))
def calc(u,x):
    r=x-u
    omit=[sd(np.delete(x,i))/sd(np.delete(r,i)) for i in range(len(x))]
    wrong=[sd(x-np.roll(u,k)) for k in range(1,len(u))]
    return dict(mean_U=np.mean(u),mean_R=np.mean(x),mean_diff=np.mean(r),se_diff=sd(r)/np.sqrt(len(r)),
                sd_U=sd(u),sd_R=sd(x),cov=cov(u,x),corr=cor(u,x),slope=cov(u,x)/sd(u)**2,
                sd_diff=sd(r),gain=sd(x)/sd(r),omit_gain=[min(omit),max(omit)],cyclic_SD=[min(wrong),max(wrong)])
def analyze(z):
    z=np.array(z,float)
    y=z.mean(axis=1)
    result=dict(n=len(z),probes=z.shape[1],modes=[])
    for j in range(1,y.shape[1]):
        c=calc(y[:,0],y[:,j])
        if z.shape[1]==3:
            # Average covariance across distinct probe-index pairs over geometries.
            cs=[];xs=[]
            for a,b in itertools.permutations(range(3),2):
                u=z[:,a,0]; x=z[:,b,j]
                cs.append([cov(u,x),cov(u,z[:,b,0]),cov(x,z[:,a,j])])
                xs.append(cor(u,x))
            v,f,g=np.mean(cs,axis=0)
            c.update(cross_cov=v,cross_slope=v/f,cross_corr_est=v/math.sqrt(f*g) if f*g>0 else None,
                     cross_corr_range=[min(xs),max(xs)],same_probe_cov=np.mean([cov(z[:,a,0],z[:,a,j]) for a in range(3)]))
        result['modes'].append(c)
    if y.shape[1]==3:
        result['mode2_minus_mode1']=calc(y[:,1],y[:,2])
        p=z[:,:,1]-z[:,:,0]; q=z[:,:,2]-z[:,:,0]
        x=p.mean(axis=1); v=q.mean(axis=1); h=v-4*x
        b=dict(correlation=cor(x,v),slope=cov(x,v)/sd(x)**2,mean=np.mean(h),
               se=sd(h)/np.sqrt(len(h)),sd=sd(h),min=min(h),max=max(h),
               reduction=sd(v)/sd(h))
        if z.shape[1]==3:
            pairs=list(itertools.permutations(range(3),2))
            b['cross_slope']=np.mean([cov(p[:,i],q[:,j]) for i,j in pairs])/np.mean([cov(p[:,i],p[:,j]) for i,j in pairs])
            b['cross_correlations']=[cor(p[:,i],q[:,j]) for i,j in pairs]
        result['quartic_contrast']=b
    return result
out={}; raw=[]
def include(name,z):
    out[name]=analyze(z)
    for i,rows in enumerate(z):
        for j,r in enumerate(rows): raw.append([name,i,j,*r]+([''] if len(r)==2 else []))
for L,n in [(4,9),(5,7),(6,6),(8,8)]:
    records=[read('results/EX-GC147/stage%d/records/%s_L%d_%03d.json'%(int(L==8),'D' if L==8 else 'P',L,s)) for s in range(n)]
    assert all(o['L']==L and o['s']==s for s,o in enumerate(records))
    if L<6: include('exact'+str(L),[[row(o['exact'])] for o in records])
    include('P'+str(L),[[row(q) for q in o['reps']] for o in records])
for tag,n in [('P',4),('H085',6),('R',6)]:
    z=[]
    for s in range(n):
        u=read('results/EX-GC151/records/L8_%s_s%03d.json'%(tag,s))
        a=u['Pi'].copy()
        if tag!='R':
            p=read('results/EX-GC149/records/D_L8_%s_s%03d_p1.json'%(tag,s))
            assert p['poff']==1 and all(p[k]==u[k] for k in ('L','s','tag','N','quality'))
            a.update(p['Pi'])
        z.append([row(a)])
    include('legacy_'+tag,z)
with open('paired_channels.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['group','seed','probe_index','uniform','phase_sum_1','phase_sum_2']);w.writerows(raw)
Path('paired_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
