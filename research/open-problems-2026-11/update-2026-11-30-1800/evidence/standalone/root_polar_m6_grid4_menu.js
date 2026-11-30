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
const R=new Map();let civil=0,ranks=0;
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
 for(let p of pairings){
  const [a,b,c,d]=p;
  if(sgn(t[a])===sgn(t[b])||sgn(t[c])===sgn(t[d]))continue;
  const r=V[a].map((x,i)=>A(M(x,t[a]),M(V[b][i],t[b]))),k=canon(r);
  if(!R.has(k))R.set(k,new Set());
  R.get(k).add([u[a],u[b]].sort((a,b)=>a-b).join(","));R.get(k).add([u[c],u[d]].sort((a,b)=>a-b).join(","));++civil;
 }
}
const H={},V=[],line=facets.map(f=>f.length===5);
for(let [C,D]of R){
 let S=[...D].map(x=>x.split(",").map(Number));
 const d=new Set(S.flat());if(d.size!==2*S.length)throw Error("chord share in polar");
 const a=S.map(([x,y])=>line[x]+line[y]).sort((a,b)=>b-a);
 H[S.length]=(H[S.length]||0)+1;
 if(S.length>=3)V.push({n:S.length,maxPent:a.slice(0,3).reduce((a,b)=>a+b),C,S});
}
return {hist:H,V,civil,ranks};
})(P);
const r=((P,centers)=>{
const {S}=P,A=(a,b)=>[a[0]+b[0],a[1]+b[1]], N=a=>[-a[0],-a[1]], D=(a,b)=>A(a,N(b)), M=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]], z=a=>a[0]===0n&&a[1]===0n, cj=a=>[a[0]+a[1],-a[1]], I=[0,1,2,3], J2=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], J3=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
const cv=a=>a.map(BigInt),sgn=x=>{const y=2n*x[0]+x[1],t=x[1],f=v=>(v>0n)-(v<0n);if(!y)return f(t);if(!t||f(y)===f(t))return f(y);return f(y)*f(y*y-5n*t*t)};
const d2=(u,v,k,l)=>D(M(u[k],v[l]),M(u[l],v[k])),d3=(u,v,w,j)=>A(D(M(u[j[0]],d2(v,w,j[1],j[2])),M(u[j[1]],d2(v,w,j[0],j[2]))),M(u[j[2]],d2(v,w,j[0],j[1])));
const T=S.map(s=>s.map(cv)).map(r=>[M([0n,2n],A(r[0],r[1])),D(r[1],r[0]),D(r[3],r[2]),D(r[5],r[4])]);
const C=centers.V.filter(x=>x.n>=4).map(x=>({...x,X:x.C.split(",").map(BigInt).reduce((a,v,i)=>{if(i%2===0)a.push([v]);else a.at(-1).push(v);return a},[])}));
function coeff(X,u,v){let j=J2.find(([k,l])=>!z(d2(u,v,k,l)));if(!j)throw Error("same pseudopoint");let [k,l]=j,t=d2(u,v,k,l),a=d2(X,v,k,l),b=d2(u,X,k,l);if(I.some(i=>!z(D(M(t,X[i]),A(M(a,u[i]),M(b,v[i]))))))throw Error("bad chord"); if(sgn(a)*sgn(b)!==-1)throw Error("not strict exterior");return [a,t];}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let x=a%b;a=b;b=x}return a;}
function ratio(a,b){const x=M(a,cj(b)),y=M(b,cj(b));if(y[1])throw Error("norm");const g=gcd(gcd(x[0],x[1]),y[0])*(y[0]<0n?-1n:1n);return [...x,y[0]].map(a=>a/g).join(",");}
const mate=C.map(x=>{let a=new Array(32).fill(-1);for(const [p,q]of x.S){a[p]=q;a[q]=p}return a});
let H={},H0={},H1={},Q=[],L=0,max=0,sp=0;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let k=0;k<C.length;k++)if(k!==i&&k!==j){
 let O=[];for(let p=0;p<32;p++){let q=mate[i][p],r=mate[j][p];if(q>=0&&r>=0&&q!==r&&mate[k][q]===r)O.push([p,q,r]);}
 H[O.length]=(H[O.length]||0)+1;
 if(O.length<4)continue;
 if(!J3.every(idx=>z(d3(C[i].X,C[j].X,C[k].X,idx))))continue;
 ++L;
 const G=new Map(); for(const [p,q,r]of O){let [a,b]=coeff(C[i].X,T[p],T[q]),[c,d]=coeff(C[j].X,T[p],T[r]);let key=[sgn(a)*sgn(b),sgn(c)*sgn(d),ratio(M(a,d),M(b,c))].join("/");if(!G.has(key))G.set(key,[]);G.get(key).push([p,q,r]);}
 let top=0,top0=0,good=[];
 for(let [key,O1]of G){top0=Math.max(top0,O1.length);
  let best=0;
  function dfs(j,t,m){if(j===O1.length){best=Math.max(best,t);return;}dfs(j+1,t,m);const b=O1[j].reduce((s,x)=>s|(1n<<BigInt(x)),0n);if(!(m&b))dfs(j+1,t+1,m|b)}
  dfs(0,0,0n);top=Math.max(top,best); if(best>=4)good.push([key,O1]);
 }
 H0[top0]=(H0[top0]||0)+1;H1[top]=(H1[top]||0)+1;
 if(top>max){max=top;}
 if(top>=4)Q.push({i,j,k,good});
 if(good.length)sp+=good.length;
}

const J=[[0,1],[0,2],[1,2]];
const rows=P.vertices.map(v=>[[1n,0n],...v.map(cv)]);
const base=[];
for(const {i,j,k,good}of Q)for(const [,all]of good){
 for(let ii=0;ii<all.length;ii++)for(let jj=ii+1;jj<all.length;jj++)for(let kk=jj+1;kk<all.length;kk++)for(let ll=kk+1;ll<all.length;ll++){
 const O1=[all[ii],all[jj],all[kk],all[ll]];
 if(new Set(O1.flat()).size!==12)continue;
 const signals=[];
 for(let z=0;z<3;z++){
 const [a,b]=J[z],X=C[[i,j,k][z]].X;
 const directions=O1.map(o=>{let [x,y]=coeff(X,T[o[a]],T[o[b]]);return -sgn(x)*sgn(y);});
 if(new Set(directions).size!==1)throw Error("inconsistent orientation");
 signals.push(rows.map(V=>directions[0]*sgn(V.reduce((s,y,i)=>A(s,M(y,X[i])),[0n,0n]))));
 }
 base.push({pts:O1,signals});
 }
}
const permutations=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const menu=new Map;
for(const {pts,signals}of base)for(const p of permutations){
 const points=pts.map(o=>p.map(x=>o[x])).sort((a,b)=>a[0]-b[0]);
 const raw=J.map(([u,v])=>{let a=p[u],b=p[v];let j=J.findIndex(([c,d])=>c===Math.min(a,b)&&d===Math.max(a,b));return signals[j].map(s=>s*(a<b?1:-1));});
 const key=JSON.stringify(points);
 if(menu.has(key)&&JSON.stringify(menu.get(key))!==JSON.stringify(raw))throw Error("same menu, sign conflict");
 menu.set(key,raw);
}

return {baseCount:base.length, menus:[...menu].map(([k,raw])=>({points:JSON.parse(k),raw}))};
})(P,centers);
console.log(JSON.stringify(r));

