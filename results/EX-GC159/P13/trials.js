// P13. node trials.js > trials.csv. All quantities in step units.
const {exp,cos,sin,PI,asinh,sqrt,min,max,abs}=Math
function trial(n,R){
  const V=n**3,m=n/2+1,A=f=>Array.from({length:m},(_,i)=>f(i))
  const w=A(i=>i===0||i===m-1?1:2)
  const f=A(i=>R===0?+(i===0):exp(-i*i/(2*R*R)))
  const C=A(k=>A(x=>cos(2*PI*k*x/n)))
  const sum=g=>w.reduce((s,b,i)=>s+b*g(i),0)
  const F=A(k=>sum(i=>C[k][i]*f[i]**2)/sum(i=>f[i]**2))
  const L=A(k=>4*sin(PI*k/n)**2)
  // Solve periodic Poisson equation for a trial shape, omitting zero mode.
  let T=A(i=>A(j=>A(k=>i+j+k?F[i]*F[j]*F[k]/(L[i]+L[j]+L[k]):0)))
  for(let a=0;a<3;a++)T=A(j=>A(k=>A(x=>sum(i=>T[i][j][k]*C[i][x])/n)))
  const G=T[0][0][0], data=[]
  const step=i=>i===m-1?i-1:i+1
  let cost=0,residual=0
  for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++){
    const x=T[i][j][k],y=T[step(i)][j][k],z=T[abs(i-1)][j][k]
    const p=f[i]*f[j]*f[k],count=w[i]*w[j]*w[k], a=x/G
    const lap=6*x-y-z-T[i][step(j)][k]-T[i][abs(j-1)][k]-T[i][j][step(k)]-T[i][j][abs(k-1)]
    residual=max(residual,abs(lap-p*p/sum(i=>f[i]**2)**3+1/V))
    for(const [r,b] of [[step(i),y/G],[abs(i-1),z/G]]){
      cost+=1.5*count*(a-b)**2
      data.push([a,b,count*p*p/2,1.5*count*((f[i]-f[r])*f[j]*f[k])**2,i*i+j*j+k*k])
    }
  }
  if(residual>1e-10)throw Error('shape check')
  for(const edge of [0,1,-1]){
    let best=Infinity,out
    for(let h=0;h<=20;h++){
      const d=h/20
      let H=0,B=0,M=0
      for(const [a,b,p,t,s] of data){
        const x=exp(-2*d*a),y=exp(-2*d*b)
        const c=edge===0?sqrt(x*y):edge===1?(x+y)/2:2*x*y/(x+y)
        H+=p+c*t
        const weight=p*exp(6*d*a)
        B+=weight
        M+=weight*s
      }
      const E=cost*d*d/8+2*asinh(sqrt(H/B)/2)
      if(E<best){best=E;out=[n,R,edge,d,E,exp(6*d)/B,sqrt(M/B),G,residual]}
    }
    // Lower bound on peak weight for any minimizer, from one-site upper bound.
    let cap=''
    if(R===0){
      let lo=0,hi=1
      for(let k=0;k<60;k++){
        const t=(lo+hi)/2,g=G-(1-t)*(1-1/V)/6
        let a=0,b=2
        for(let j=0;j<60;j++){
          const x=(a+b)/2
          if(.25*x/g<6/sqrt(4*exp(6*x)+1))a=x
          else b=x
        }
        if(.125*a*a/g+2*asinh(exp(-3*a)/2)>best)lo=t
        else hi=t
      }
      cap=lo
    }
    console.log([...out,cap].join(','))
  }

}
console.log("n,R,edge,depth,upper,peak,rms,Gcenter,residual,peakLower")
for(const n of [8,16,32,64])for(const R of [0,1,2,4])trial(n,R)
