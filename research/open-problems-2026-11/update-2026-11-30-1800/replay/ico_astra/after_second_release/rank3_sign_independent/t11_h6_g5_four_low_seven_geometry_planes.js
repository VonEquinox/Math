'use strict';
const d=require(require('path').resolve(process.argv[2])),P=d.vertices.map(x=>x.map(y=>y.map(BigInt))),Z=[0n,0n],
 a=(u,v)=>[u[0]+v[0],u[1]+v[1]],s=(u,v)=>[u[0]-v[0],u[1]-v[1]],
 m=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d],D=(u,v)=>u.map((x,i)=>s(x,v[i])),
 X=(u,v)=>[[1,2],[2,0],[0,1]].map(([i,j])=>s(m(u[i],v[j]),m(u[j],v[i]))),
 dot=(u,v)=>u.reduce((z,x,i)=>a(z,m(x,v[i])),Z),
 sign=([x,b])=>{let t=2n*x+b;if(!t)return b>0n?1:b<0n?-1:0;if(!b||t*b>0n)return t>0n?1:-1;return (t>0n?1:-1)*(t*t>5n*b*b?1:-1)};
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++)for(let k=j+1;k<30;k++){
 const n=X(D(P[j],P[i]),D(P[k],P[i]));if(n.every(x=>!sign(x)))throw Error('three collinear extreme points');
 let p=0,q=0,z=0;
 P.forEach((x,f)=>{const t=sign(dot(n,D(x,P[i])));if(t>0)p|=1<<f;else if(t<0)q|=1<<f;else z|=1<<f;});
 console.log(i,j,k,p,q,z);
}
