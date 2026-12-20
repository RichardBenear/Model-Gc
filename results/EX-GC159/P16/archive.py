"""Run in the repository with the original GC129 records present."""
import json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[3]
def read(n,filename):
    return json.loads((root/'results'/('EX-GC'+str(n))/filename).read_text())
def tot(kind,lab,x):
    r=read(129,f'records/{kind}_{lab}_A{x:.12f}_Lt12.json')
    return np.dot(r['weights'],r['W'])
s=.05*np.sin(2*np.pi*(np.arange(64)+.5)/64)
c=tot('cfg','CI',.05)
print('raw, LNO',(c-tot('uni','flat',0))/(64*12**3),(c-np.mean([tot('uni','CI',x) for x in s]))/(64*12**3))
K=np.array(read(127,'EX-GC127_results.json')['K_LNO'])
d=np.array([6,-2,-2*np.sqrt(2)])
u=np.array([0,-np.sqrt(2),1])
print('GC127',d@K@d,u@K@u,d@K@d-(d@K@u)**2/(u@K@u))
S=read(134,'EX-GC134_results.json')['reported']['estimate']
c,i,n=[S['k'+x]['value'] for x in ('CN','CI','NI')]
m=(i+16*c/9-n)*3/8
D=c+i-2*m
print('GC134',m,D,(i-m)/D,i-(m-i)**2/D)
