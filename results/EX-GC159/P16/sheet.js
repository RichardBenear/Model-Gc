// P12 occupied scalar on a sheet. Zero transverse momentum. Run with node sheet.js
function gap(eta){
  const n=12, v=Array.from({length:n},(_,i)=>-.7*(Math.max(1-Math.min(i,n-i)/3,0)-.25)/.75)
  const c=v.map((x,i)=>Math.exp((1+2*eta)*(x+v[(i+1)%n])))
  function positive(x){
    const H=v.map((y,i)=>v.map((_,j)=>i===j?1+c[i]+c[(i+n-1)%n]-x*Math.exp(-6*y):
      j===(i+1)%n?-c[i]:i===(j+1)%n?-c[j]:0))
    for(let i=0;i<n;i++){
      if(H[i][i]<=0)return false
      for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)H[j][k]-=H[j][i]*H[i][k]/H[i][i]
    }
    return true
  }
  let a=0,b=2
  for(let i=0;i<60;i++){
    let x=(a+b)/2
    if(positive(x))a=x
    else b=x
  }
  return 2*Math.asinh(Math.sqrt(a)/2)
}
for(let h of [.01,.02])console.log([h,gap(0),(gap(h)-gap(-h))/(2*h),(gap(h)+gap(-h)-2*gap(0))/(h*h)])