"""Post-run summary for GC159 P2c. Run in the folder holding the JSON records."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
import json
from pathlib import Path
import numpy as np
from scipy.stats import t

def read(key):
    rec=json.loads(Path('sensitivity_'+key+'.json').read_text())
    assert rec['passed'] and not rec['reference_incomplete']
    for geo in rec['geometry'].values(): assert not any(geo['incomplete'])
    return rec

def stats(a):
    a=np.array(a,float)
    n=len(a)
    se=a.std(ddof=1)/np.sqrt(n)
    h=t.ppf(.975,n-1)*se
    return dict(n=n,mean=float(a.mean()),sd=float(a.std(ddof=1)),se=float(se),
                ci95=[float(a.mean()-h),float(a.mean()+h)])

def diagnose(rows):
    def vector(arm,k): return np.array([x[arm][k] for x in rows])
    def delta(k): return vector('corrected',k)-vector('original',k)
    c,p=delta('contact_sum'),delta('pair_sum')
    d=delta('Pi'); assert np.allclose(c+p,d,rtol=0,atol=1.e-10)
    return dict(original=stats(vector('original','Pi')),corrected=stats(vector('corrected','Pi')),
                shift=stats(d),contact_shift=stats(c),pair_shift=stats(p),
                cov_contact_pair=float(np.cov(c,p)[0,1]),
                cov_old_new=float(np.cov(vector('original','Pi'),vector('corrected','Pi'))[0,1]),
                negative=int(np.sum(d<0)),range=[float(d.min()),float(d.max())])

base=read('base')['probes']
steps=[read(k)['probes'][0] for k in ('half','base','double')]
d0=base[0]['difference']
deviations=[abs(x['difference']/d0-1) for x in steps+base[1:]]
fresh=sum([read('probe'+str(i))['probes'] for i in (1,2,3)],[])
assert len({x['phase_seed'] for x in base+fresh})==12
report=dict(passed=max(deviations)<.5,relative_deviations=deviations,initial=diagnose(base),
            fresh=diagnose(fresh),pooled_descriptive=diagnose(base+fresh))
Path('probe_summary.json').write_text(json.dumps(report,indent=2)+'\n')
