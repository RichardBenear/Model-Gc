from exgc239 import *
rows=json.loads((OUT/'scores.json').read_text())+json.loads((OUT/'controls.json').read_text())
def stats(r):
    x,y=r['snap']['0'],r['snap']['2048']
    return [r['pct'],y['length']/x['length'],y['rank']/x['rank'],y['gap']/x['gap']]
def passes(r):
    p,l,h,g=stats(r)
    return p<25 and .85<=l<=1.15 and h>=.8 and .5<=g<=2
if __name__=='__main__':
    for mode in ['quiet','free','random','mixed','stay','memory']:
        rr=[r for r in rows if r['mode']==mode]
        print(mode,sum(map(passes,rr)),np.median([stats(r) for r in rr],0).round(4),
          np.median([r['first']['percentile'] for r in rr]),np.median([r['repeated'] for r in rr]),
          np.median([r.get('accepted',2048) for r in rr]))
        for k in ['0','128','512','1024','2048']:
            print(k,np.median([[r['snap'][k][f] for f in ('length','tail','overlap','rank','gap','clustering','hops')] for r in rr],0).round(4))
    print('errors',max(r['inverseError'] for r in rows),sum(r['excluded'] for r in rows))
