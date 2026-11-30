const fs=require("node:fs");
const P=JSON.parse(fs.readFileSync(process.argv[2]||"ico_mining/ico_exact.json","utf8"));
const centers=(P=>{
const {S,facets}=P,Q=(x,y)=>[x,y],Z=[0,0],A=(p,q)=>[p[0]+q[0],p[1]+q[1]],N=p=>[-p[0],-p[1]],D=(p,q)=>A(p,N(q)), M=(p,q)=>[p[0]*q[0]+p[1]*q[1],p[0]*q[1]+p[1]*q[0]+p[1]*q[1]],zero=x=>x[0]===0&&x[1]===0,
sgn=x=>{const y=2*x[0]+x[1],z=x[1],f=x=>(x>0)-(x<0);if(!y)return f(z);if(!z||f(y)===f(z))return f(y);if(Number.isSafeInteger(y*y+5*z*z))return f(y)*f(y*y-5*z*z);const p=BigInt(y),q=BigInt(z);const w=p*p-5n*q*q;return f(y)*((w>0n)-(w<0n))};
const T=S.map(r=>[M([0,2],A(r[0],r[1])),D(r[1],r[0]),D(r[3],r[2]),D(r[5],r[4])]);
const det3=([a,b,c])=>A(D(M(a[0],D(M(b[1],c[2]),M(b[2],c[1]))),M(a[1],D(M(b[0],c[2]),M(b[2],c[0])))),M(a[2],D(M(b[0],c[1]),M(b[1],c[0]))));
const I=[0,1,2,3],pairings=[[0,1,2,3],[0,2,1,3],[0,3,1,2]];
function dot(a,b){return a.reduce((s,x,i)=>A(s,M(x,b[i])),Z)}
function g(a,b){a=Math.abs(a);b=Math.abs(b);while(b){let d=a%b;a=b;b=d}return a}
function canon(x){
 const p=x.find(y=>!zero(y));if(!p)throw Error("zero center");
 const c=[p[0]+p[1],-p[1]]; const Y=x.flatMap(t=>M(t,c));let gg=Y.reduce(g,0);let k=Y.find(t=>t!==0);gg*=k>0?1:-1;
 return Y.map(y=>y/gg).join(",");
}
const R=new Map(),squares=new Map();let civil=0,ranks=0;
for(let a=0;a<32;a++)for(let b=a+1;b<32;b++)for(let c=b+1;c<32;c++)for(let d=c+1;d<32;d++){
 const u=[a,b,c,d],V=u.map(j=>T[j]),C=I.map(i=>V.map(r=>r[i]));
 let t;
 for(let s=0;s<4;s++){
  const L=C.filter((_,j)=>j!==s);
  const z=I.map(j=>(j&1)?N(det3(L.map(r=>r.filter((_,i)=>i!==j)))):det3(L.map(r=>r.filter((_,i)=>i!==j))));
  if(z.some(x=>!zero(x))){t=z;break;}
 }
 if(!t)throw Error("no 3D rank on four extreme polar normals");
 if(C.some(r=>!zero(dot(r,t))))continue;++ranks;
 if(t.some(zero))throw Error("three native polar points collinear");
 const ab=[];for(let p of pairings){
  const [a,b,c,d]=p;
  if(sgn(t[a])===sgn(t[b])||sgn(t[c])===sgn(t[d]))continue;
  const r=V[a].map((x,i)=>A(M(x,t[a]),M(V[b][i],t[b]))),k=canon(r);
  ab.push(k);if(!R.has(k))R.set(k,new Set());
  R.get(k).add([u[a],u[b]].sort((a,b)=>a-b).join(","));R.get(k).add([u[c],u[d]].sort((a,b)=>a-b).join(","));++civil;
 }
 if(ab.length!==2 || ab[0]===ab[1])throw Error('two distinct edge centers expected');const s=ab.sort().join('|');(squares.get(s)??(squares.set(s,[]),squares.get(s))).push(u);
}
const H={},V=[],line=facets.map(f=>f.length===5);
for(let [C,D]of R){
 let S=[...D].map(x=>x.split(",").map(Number));
 const d=new Set(S.flat());if(d.size!==2*S.length)throw Error("chord share in polar");
 const a=S.map(([x,y])=>line[x]+line[y]).sort((a,b)=>b-a);
 H[S.length]=(H[S.length]||0)+1;
 if(S.length>=3)V.push({n:S.length,maxPent:a.slice(0,3).reduce((a,b)=>a+b),C,S});
}
const DD={};let d4=0;for(let [a,b]of R)if(b.size>=4)++d4;
let hit=0;
for(let [k,F]of squares){
 const [a,b]=k.split('|');const L=new Set(F.flat());
 if(L.size!==4*F.length)throw Error('shared vertex for one calibrated pair');
 if(R.get(a).size<4||R.get(b).size<4)continue;
 DD[F.length]=(DD[F.length]||0)+1;hit++;
}
DD[0]=d4*(d4-1)/2-hit;
return {centerhist:H,phases:[civil,ranks,d4,hit],DD};
})(P);
console.log(JSON.stringify(centers)); if(JSON.stringify([0,1,2,4].map(k=>centers.DD[k]))!==JSON.stringify([29110,540,195,45]))throw Error("different square histogram"); console.log("PASS");

