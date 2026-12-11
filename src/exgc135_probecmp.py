from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import sys, json; sys.path.insert(0,str(ROOT/'src'))
import numpy as np, exgc132_score as SC
D=str(ROOT)+'/results/EX-GC135/dev/'
U=json.load(open(D+'uni_L12_16.json'))
ES=SC.ES[:6]
def uni(m,L):
    if L==20: g=lambda k: json.load(open(f'{ROOT}/results/EX-GC132/records/uni_m{m:.6f}_L20_q0.000000_{k}.json'))['resp']['Pi']
    else: g=lambda k: U[f'{m}_{L}'][k]
    a=g('xx'); b=(g('xxyy')-2*a)/2; c=g('xy')/2
    def B(e,f):
        de,df=np.diag(e),np.diag(f); off=~np.eye(4,dtype=bool)
        return a*(de*df).sum()+b*np.outer(de,df)[off].sum()+c*(e*f)[off].sum()
    return np.array([[B(e,f) for f in ES] for e in ES])
for m in (0.1,0.6):
    K={}
    for L in (12,16,20):
        try: r=json.load(open(D+f'probe_m{m}_L{L}.json'))
        except: continue
        P=np.array(r['P_re'])+1j*np.array(r['P_im']); P=np.triu(P)+np.triu(P,1).T
        K[L]=P-uni(m,L)
    sc=max(np.abs(v).max() for v in K.values())
    print(m,'scale',sc, {L:float(np.abs(K[L]-K[max(K)]).max()/sc) for L in K})
print('--- difference m0.1 - m0.6 (mass-independent parts cancel)')
Ks={}
for m in (0.1,0.6):
    for L in (12,16,20):
        r=json.load(open(D+f'probe_m{m}_L{L}.json')); P=np.array(r['P_re'])+1j*np.array(r['P_im']); P=np.triu(P)+np.triu(P,1).T
        Ks[(m,L)]=P-uni(m,L)
Dd={L:Ks[(0.1,L)]-Ks[(0.6,L)] for L in (12,16,20)}
sc=np.abs(Dd[20]).max(); print('scale',sc,{L:float(np.abs(Dd[L]-Dd[20]).max()/sc) for L in Dd})
np.set_printoptions(precision=3,linewidth=200); print(Dd[20]/(0.01))
