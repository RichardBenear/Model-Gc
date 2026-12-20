// Run with node determinant.js. GC129 diagonal metric, 2^3 spatial torus.
// Exterior basis indexed by bit masks. Time Fourier blocks have real d4 by rephasing.
const {log,sqrt,exp,asinh,abs}=Math,N=128
const w=[55,55,55,-594,610,-181].map(x=>x/55)
const pop=x=>x?1+pop(x&(x-1)):0
const list=(n,f)=>Array.from({length:n},(_,i)=>f(i))
const sum=a=>a.reduce((s,x)=>s+x,0)
const mat=()=>list(N,()=>new Float64Array(N))
function logdet(A){
 let v=0
 for(let i=0;i<N;i++){
   let p=i
   for(let k=i+1;k<N;k++)if(abs(A[k][i])>abs(A[p][i]))p=k
   let row=A[p]; A[p]=A[i]; A[i]=row
   v+=log(abs(row[i]))
   for(let k=i+1;k<N;k++){
    let r=A[k],s=r[i]/row[i]
    if(s)for(let j=i+1;j<N;j++)r[j]-=s*row[j]
   }
 }
 return v
}
function block(v,t){
 const M=mat(),Md=mat()
 for(let a=0;a<16;a++){
  const b=a&7
  for(let c=0;c<8;c++){
   let g=exp((2*pop(b)-6*(a>>3))*v[c])
   for(let i=0;i<8;i++)if(!(i&b))for(let j=0;j<8;j++)if(!(j&b))
    M[8*a+(c^i)][8*a+(c^j)]+=g/3**(3-pop(b))/2**pop(i^j)
  }
 }
 for(let a=0;a<16;a++)for(let bit=1;bit<=8;bit*=2)if(!(a&bit)){
   let sign=(-1)**pop(a&(bit-1))
   for(let j=0;j<8;j++)for(let i=0;i<N;i++){
    const y=sign*M[i][8*(a|bit)+j]
    if(bit===8)Md[i][8*a+j]+=t*y
    else {Md[i][8*a+(j^bit)]+=y;Md[i][8*a+j]-=y}
   }
 }
 let W=0
 for(let k=0;k<6;k++){
   let A=mat()
   for(let i=0;i<N;i++)for(let j=0;j<N;j++)A[i][j]=.1*(k+1)*M[i][j]+Md[i][j]-Md[j][i]
   W-=w[k]*logdet(A)
 }
 return W // common log det M cancels
}
function uniform(v,t){
 return -8*sum(list(8,j=>sum(w.map((x,k)=>x*log(12*pop(j)*exp(2*v)+t*t*exp(-6*v)+(.1*(k+1))**2)))))
}
function mean(f,bc){if(typeof bc==='number')return sum(list(bc/2,i=>{
  const u=2*Math.PI*(i+.5)/bc,p=u-.98*Math.sin(u)
  return 2*(1-.98*Math.cos(u))*f(2*Math.sin(p/2)/sqrt((2+Math.cos(p))/3))/bc
 }))
 return bc==='P'?(f(0)+f(sqrt(12)))/2:f(sqrt(3))}
for(let v of [0,-.7,.4])for(let t of [0,sqrt(12),sqrt(3)])
 if(abs(block(Array(8).fill(v),t)-uniform(v,t))>1e-8)throw Error('uniform check')

function gap(v){
 // positive ground state is permutation invariant. Symmetrize the four shells.
 const c=list(3,i=>exp(v[i]+v[i+1]))
 function below(x){
   let p=0
   for(let j=0;j<4;j++){
     let a=1+2*j*(c[j-1]||0)+2*(3-j)*(c[j]||0)-x*exp(-6*v[j])
     if(j)a-=4*j*(4-j)*c[j-1]**2/p
     if(a<=0)return false
     p=a
   }
   return true
 }
 let a=0,b=8
 for(let i=0;i<64;i++){
   const m=(a+b)/2
   if(below(m))a=m
   else b=m
 }
 return 2*asinh(sqrt(a)/2)
}

console.log('bc,shape,depth,raw,lno,trialGap,rawPlusTrial,lnoPlusTrial,gap,rawPlusGap,lnoPlusGap')
for(let bc of ['P','AP',16,32,64])for(let shape of ['site','ramp'])for(let b of (typeof bc==='number'?[.7]:[0,.05,.3,.7,1,1.5])){
 const v=list(8,j=>shape==='site'?(j?b/7:-b):b*(2*pop(j)/3-1))
 const total=mean(t=>block(v,t),bc)
 const raw=total-mean(t=>uniform(0,t),bc)
 const lno=total-sum(v.map(x=>mean(t=>uniform(x,t),bc)))/8
 const trial=2*asinh(.5*sqrt((1+6*exp(v[0]+v[1]))*exp(6*v[0])))
 const E=gap([v[0],v[1],v[3],v[7]])
 console.log([bc,shape,b,raw,lno,trial,raw+trial,lno+trial,E,raw+E,lno+E].join(','))
}