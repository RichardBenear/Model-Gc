"""EX-GC159 P6 archive arithmetic only, Python standard library.
Run from the output directory. By default use repo inputs. Optional argument:
a staged archive root with p2d, p4run, p4volume and p5 subdirectories.
"""
import json,sys,math,statistics as st,csv
from pathlib import Path
from fractions import Fraction
root=Path(__file__).resolve().parents[1]/'results'/'EX-GC159'
def read(folder,name='records'):
    p=root/folder if len(sys.argv)==1 else Path(sys.argv[1])/dict(P2d='p2d',P4='p4run',P5='p5',**{'P4/volume':'p4volume'})[folder]
    return json.loads((p/(name+'.json')).read_text())
def byseed(folder):
    return {(r['L'],r['seed']):r for r in read(folder) if r['job']<6}
w=[1,-2,Fraction(9,7),Fraction(-2,7)]
assert sum(w)==0
def signed(d):
    return math.fsum(float(a)*v for a,v in zip(w,d))
def difference(v,u):
    return signed([x-y for x,y in zip(v,u)])
def main():
    u=read('P2d')
    p4=byseed('P4'); fixed=byseed('P4/volume'); p5=byseed('P5')
    score={(r['L'],r['seed'],r['field']):r for r in read('P5','responses') if r['job']<6}
    assert len(u)==23 and len(p5)==7 and len(p4)==len(fixed)==9
    uniform_error=max(abs(g['volume']/r['L']**4-1) for r in u for g in r['geometry'])
    count_error=[r['N']/r['L']**4-1 for r in u]
    rows=[]; all_errors=[]; uniform=[]; total=0
    for (L,i),r in p5.items():
        V=L**4; h=r['h']; M=2*L
        x,y=p4[L,i],fixed[L,i]
        assert x['N']==r['N']==y['N']
        assert x['cases']['000']['log']==r['cases']['flat']['log']
        assert all([abs(a-float(b))<1.e-13 for a,b in zip([z[1] for z in r['PV']],w)])
        slopes=[]
        for k,v in x['cases'].items():
            z=y['cases'][k]
            assert v['volume']==z['raw_volume']
            if k.count('0')!=1: continue
            ds=V/v['volume']-1
            if abs(ds)>1.e-8: slopes.append(difference(z['log'],v['log'])/ds)
        beta=st.median(slopes)
        c=r['cases']
        def ds(k): return V/c[k]['volume']-1 if k.startswith(('b','m')) else 0.
        def projected(f,j):
            self_term=(f(f'b{j}_1')+f(f'b{j}_-1')-2*f('flat'))/h**2
            mixed=math.fsum(a*b*f(f'm{j}_{a}_{b}') for a in (1,-1) for b in (1,-1))/(4*h**2)
            uu=(f('u1')+f('u-1')-2*f('flat'))/h**2
            return self_term-2*mixed/M+uu/M**2
        pred=[beta*projected(ds,j) for j in range(M)]
        actual=[projected(lambda k:difference(c[k]['scaled'],c[k]['log']),j) for j in range(M)]
        raw=score[L,i,'log']; scaled=score[L,i,'scaled']
        assert max(abs(raw['projected'][j]+actual[j]-scaled['projected'][j]) for j in range(M))<1.e-8
        err=[abs(a-b) for a,b in zip(pred,actual)]; all_errors.extend(err)
        uniform.append(abs(raw['uu']))
        for k in ('flat','u1','u-1'):
            assert c[k]['scaled']==c[k]['log']
        rows.append(dict(L=L,seed=i,N=r['N'],nominal_volume=V,mean_volume_per_point=V/r['N'],
                         p4_pairs=len(slopes),p4_slope=beta,p5_raw=st.mean(raw['projected']),
                         p5_mass_only=st.mean(scaled['projected']),predicted_change=st.mean(pred),
                         actual_change=st.mean(actual),max_position_error=max(err)))
        total+=len(c)
    out=dict(p2d_uniform_configs=sum(len(r['geometry']) for r in u),p2d_max_volume_error=uniform_error,
             p2d_min_cell=min(g['minV'] for r in u for g in r['geometry']),
             p2d_distinct_count_volume=sum(r['N']!=r['L']**4 for r in u),
             p2d_count_error_range=[min(count_error),max(count_error)],
             p5_main_configs=total,p5_abs_uniform_range=[min(uniform),max(uniform)],
             positions=len(all_errors),max_error=max(all_errors),mae=st.mean(all_errors))
    for L in (4,5):
        out[L]={k:st.mean(r[k] for r in rows if r['L']==L) for k in ['p5_raw','p5_mass_only','predicted_change','actual_change']}
    Path('audit.json').write_text(json.dumps(out,indent=2)+'\n')
    with open('by_seed.csv','w',newline='') as f:
        z=csv.DictWriter(f,fieldnames=list(rows[0]));z.writeheader();z.writerows(rows)
if __name__=='__main__': main()
