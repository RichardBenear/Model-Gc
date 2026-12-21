"""EX-GC160 addendum: high-precision P26-family feedback integral, Codex review formula (analytic Feynman parameter,
exact product R, 40 digits). Columns: contact, four transverse terms, three transverse + one longitudinal. CVM, our construction."""
import mpmath as mp
mp.mp.dps=40
w=[1,-2,mp.mpf(9)/7,-mp.mpf(2)/7]; a=[0,mp.mpf('.27'),mp.mpf('.72'),mp.mpf('1.35')]
def run(y,mode):
    r=[y+ai for ai in a]
    S=sum(wi*ri*mp.log(ri) for wi,ri in zip(w,r))
    def f(u):
        q=mp.e**u; z=q*q
        R=a[1]*a[2]*a[3]/mp.fprod([z+ri for ri in r])
        l=[mp.log(ri)-2+2*mp.sqrt(1+4*ri/z)*mp.asinh(q/(2*mp.sqrt(ri))) for ri in r]
        L=sum(wi*ri*li for wi,ri,li in zip(w,r,l)); T=(2*L+z*sum(wi*li for wi,li in zip(w,l))/2+S)/3
        g={'c':4/S,'t':4/T,'m':3/T+1/L}[mode]
        return q**4*R/16*g
    h=mp.mpf('0.1'); n=int(26/h)
    return h*sum(f(-16+(k+mp.mpf('0.5'))*h) for k in range(n))
for y in ('0.000001','0.09'):
    print(y,[mp.nstr(run(mp.mpf(y),m),7) for m in 'ctm'])
