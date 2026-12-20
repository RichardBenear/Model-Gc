// EX-GC159-P10. Run with node probes.js. Closed-form sums only.
const {sin, cos, PI, exp, log, abs, max, sqrt} = Math
function profiles(N,P) {
  const a = log(2), rate = q => 4*sin(q/2)**2
  const modes = []
  for(let j=1;j<N/2;j+=2){
    const q=2*PI*j/N
    modes.push([q, rate(q), 8*a*a/(N*N*sin(q/2)**2)])
  }
  const slowRate=rate(2*PI/P)
  const all=[...modes,[2*PI/P,slowRate,a*a/2]]
  function slope(t){
    return all.reduce((v,[q,l,w])=>v+l*w*(1-2*l*t)*exp(-2*l*t),0)
  }
  let t=.001
  while(t<1/slowRate && !(slope(t)<0 && slope(t*1.01)>=0)) t*=1.01
  if(t>=1/slowRate) throw Error("no pause")
  let hi=t*1.01
  for(let i=0;i<50;i++){
    const m=(t+hi)/2
    if(slope(m)<0)t=m
    else hi=m
  }
  const slow=[], mixed=[]
  for(let z=0;z<P;z++){
    slow.push(a*cos(2*PI*z/P)*exp(-slowRate*t))
    mixed.push(slow[z]+modes.reduce((v,[q,l,w])=>v+sqrt(2*w)*sin(q*(z+.5))*exp(-l*t),0))
  }
  return {slow,mixed,t}
}
function check(N,P,width,box=false){
  const {slow,mixed,t}=profiles(N,P)
  const rad=box?N:9*width
  const kernel=Array.from({length:2*rad+1},(_,i)=>box?1:exp(-.5*((i-rad)/width)**2))
  const norm=kernel.reduce((x,y)=>x+y)
  function moments(h){
    const table=h.map(x=>[exp(2*x),exp(-2*x),exp(x),exp(-x)])
    return h.map((_,z)=>{
      const u=[0,0,0,0]
      for(let i=0;i<kernel.length;i++){
        const row=table[((z+i-rad)%P+P)%P]
        for(let j=0;j<4;j++)u[j]+=row[j]*kernel[i]/norm
      }
      return [u[0],u[1],u[2]**2,u[3]**2]
    })
  }
  const M=moments(mixed), S=moments(slow)
  const out={N,P,width:box?'box':width,t,texture:0,gap:0,slowGap:0,center:0,volume:0,slowVolume:0}
  for(let z=0;z<P;z++){
    const m=M[z],s=S[z]
    for(let j=0;j<4;j++){
      out.texture=max(out.texture,abs(m[j]/s[j]-1))
      out.center=max(out.center,abs(m[j]/exp((j%2?-2:2)*slow[z])-1))
    }
    for(let j=0;j<2;j++){
      out.gap=max(out.gap,m[j]/m[j+2]-1)
      out.slowGap=max(out.slowGap,s[j]/s[j+2]-1)
      out.volume=max(out.volume,abs(1-1/sqrt(m[2*j]*m[2*j+1])))
      out.slowVolume=max(out.slowVolume,abs(1-1/sqrt(s[2*j]*s[2*j+1])))
    }
  }
  return out
}
for(const [N,P] of [[8,32],[8,128],[32,512],[8,512],[8,2048]]){
  for(const w of [N/2,N,2*N,0]) console.log(check(N,P,w,!w))
}
