"""Summarize live cache (--pack) or verify the committed compact records."""
import json,sys,os
from pathlib import Path
import numpy as np
from scipy.stats import t
p=Path('cache')
base=Path(os.getenv('PREV','..'))
ref=json.loads((base/'EX-GC159/P2d/records.json').read_text())
l4b=json.loads((base/'EX-GC163B/records.json').read_text())['rows']
l4c=json.loads((base/'EX-GC163C/records.json').read_text())['rows']
continuum=json.loads((base/'EX-GC163C/addendum.json').read_text())['continuum']
def read(q): return json.loads(q.read_text())
def pack():
    records=[]
    for L,s in [(4,0)]+[(6,i) for i in range(6)]:
        jobs=[read(p/f'L{L}_{s}_{a}.json') for a in 'AB']
        item=dict(L=L,seed=s,N=jobs[0]['N'],cpu=sum(j['cpu'] for j in jobs),
                  rows=jobs[0]['rows']+jobs[1]['rows'])
        if L==6:
            item['shape']=read(p/f'shape{s}.json')
            assert item['shape']['N']==item['N']
            for row in item['rows']:
                if abs(row['e'])==.0005: continue
                key=f"_{s}_{row['tag']}_{round(row['e']*1000)}.npy"
                row['cross']=float(abs(np.load(p/('vol'+key))-np.load(p/('shape'+key))).max())
        records.append(item)
    Path('measurements.json').write_text(json.dumps(records,separators=(',',':'),allow_nan=False)+'\n')
    return records

def values(row,h):
    blocks={(a['tag'],round(a['e']*10000)):np.array(a['logs']) for a in row['rows']}
    out=[]
    k=round(h*10000)
    for tag in 'ABC':
        f0=blocks['A' if tag=='A' else 'B',0]
        arr=((blocks[tag,k]-f0)+(blocks[tag,-k]-f0))/h**2
        u,v=arr.reshape(2,4)@np.array([1,-2,9/7,-2/7])
        out.append([(u+v)/2,(u-v)/2])
    return np.array(out)

def prior(key):
    return np.array([[next(r[key] for r in data if r['seed']==s and r['h']==.001 and r.get('mode')==mode)
                     for data,mode in [(l4b,'fixed'),(l4c,None),(l4b,'relaxed')]] for s in range(6)])

def interval(w,alpha=.05):
    m=np.mean(w); d=t.ppf(1-alpha/2,len(w)-1)*np.std(w,ddof=1)/np.sqrt(len(w))
    return [m,m-d,m+d]

def welch(y,x):
    v=np.var(y,ddof=1)/len(y); w=np.var(x,ddof=1)/len(x)
    df=(v+w)**2/(v*v/(len(y)-1)+w*w/(len(x)-1))
    m=y.mean()-x.mean(); d=t.ppf(.975,df)*np.sqrt(v+w)
    return [m,m-d,m+d]

def report(records):
    assert [(r['L'],r['seed']) for r in records]==[(4,0)]+[(6,i) for i in range(6)]
    old=prior('even')
    vals=np.array([values(r,.001) for r in records[1:]])
    new=vals[:,:,0]
    qc={}
    for r in records:
        refrow=next(d for d in ref if d['L']==r['L'] and d['seed']==r['seed'])
        assert refrow['N']==r['N']
        z=next(d for d in r['rows'] if d['tag']=='B' and d['e']==0)
        qc['minV']=max(qc.get('minV',0.),abs(z['minV']-refrow['geometry'][0]['minV']))
    qc['volume']=max(d['error'] for r in records for d in r['rows'])
    qc['shape_volume']=max(d['cross'] for r in records[1:] for d in r['rows'] if abs(d['e'])!=.0005)
    diffs=[a for r in records for d in r['rows'] for a in d['full_errors']]
    assert len(diffs)==8
    qc['log']=max(map(abs,diffs))
    qc['winding']=max(abs(v['R20']-v['R32']) for v in continuum.values())
    check=values(records[0],.001)
    e=check[:,0]-old[0]; o=check[:,1]-prior('odd')[0]
    qc['L4_signed']=max(abs(e+o).max(),abs(e-o).max())
    half=values(records[1],.0005)[:,0]-new[0]
    out=dict(qc=qc,gates=bool(qc['log']<1e-8 and qc['L4_signed']<.01 and
             max(qc[k] for k in ['minV','volume','shape_volume','winding'])<1e-7),
             half=half.tolist(),flag=bool(abs(half).max()>.01),
             cpu=sum(r['cpu']+r.get('shape',{}).get('cpu',0) for r in records),
             L6_even=new.tolist(),L6_odd=vals[:,:,1].tolist())
    density=[]
    for L,y in [(4,old),(6,new)]:
        c=continuum[str(L)]['R32']
        d=(y-c)/L**4
        density.append(d)
        out[str(L)]=dict(continuum=c,total=[interval(a) for a in y.T],
               density=[interval(a) for a in d.T],contrasts=[interval(a,.025) for a in np.diff(y,axis=1).T],
               per_volume=[interval(a/L**4,.025) for a in np.diff(y,axis=1).T])
    x,y=density
    out['ratios']=(y.mean(0)/x.mean(0)).tolist()
    out['changes']=[welch(a,b) for a,b in zip(y.T,x.T)]
    for k in ['signed','rms']:
        out[k]=[interval([r['shape'][tag][k] for r in records[1:]]) for tag in 'ABC']
    Path('summary.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
    print(json.dumps(out))
if __name__=='__main__':
    report(pack() if '--pack' in sys.argv else read(Path('measurements.json')))
