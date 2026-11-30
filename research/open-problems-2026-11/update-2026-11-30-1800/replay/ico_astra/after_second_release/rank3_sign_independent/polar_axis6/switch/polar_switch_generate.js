const P=JSON.parse(require("fs").readFileSync(process.argv[2]||"ico_mining/ico_exact.json","utf8"));
const C=(P=>{
const {facets}=P,S=P.S.map(r=>r.map(x=>x.map(BigInt))),Q=(x,y)=>[x,y],Z=[0n,0n],A=(p,q)=>[p[0]+q[0],p[1]+q[1]],N=p=>[-p[0],-p[1]],D=(p,q)=>A(p,N(q)), M=(p,q)=>[p[0]*q[0]+p[1]*q[1],p[0]*q[1]+p[1]*q[0]+p[1]*q[1]],zero=x=>x[0]===0n&&x[1]===0n,
sgn=x=>{const y=2n*x[0]+x[1],z=x[1],f=x=>(x>0n)-(x<0n);if(!y)return f(z);if(!z||f(y)===f(z))return f(y);return f(y)*f(y*y-5n*z*z)};
const T=S.map(r=>[M([0n,2n],A(r[0],r[1])),D(r[1],r[0]),D(r[3],r[2]),D(r[5],r[4])]);
const det3=([a,b,c])=>A(D(M(a[0],D(M(b[1],c[2]),M(b[2],c[1]))),M(a[1],D(M(b[0],c[2]),M(b[2],c[0])))),M(a[2],D(M(b[0],c[1]),M(b[1],c[0]))));
const I=[0,1,2,3],pairings=[[0,1,2,3],[0,2,1,3],[0,3,1,2]];
function dot(a,b){return a.reduce((s,x,i)=>A(s,M(x,b[i])),Z)}
function g(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let d=a%b;a=b;b=d}return a}
function canon(x){
 const p=x.find(y=>!zero(y));if(!p)throw Error("zero center");
 const c=[p[0]+p[1],-p[1]]; const Y=x.flatMap(t=>M(t,c));let gg=Y.reduce(g,0n);let k=Y.find(t=>t!==0n);gg*=k>0n?1n:-1n;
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
const G=((P,centers)=>{
const {S}=P,A=(a,b)=>[a[0]+b[0],a[1]+b[1]], N=a=>[-a[0],-a[1]], D=(a,b)=>A(a,N(b)), M=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]], z=a=>a[0]===0n&&a[1]===0n, cj=a=>[a[0]+a[1],-a[1]], I=[0,1,2,3], J2=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], J3=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
const cv=a=>a.map(BigInt),sgn=x=>{const y=2n*x[0]+x[1],t=x[1],f=v=>(v>0n)-(v<0n);if(!y)return f(t);if(!t||f(y)===f(t))return f(y);return f(y)*f(y*y-5n*t*t)};
const d2=(u,v,k,l)=>D(M(u[k],v[l]),M(u[l],v[k])),d3=(u,v,w,j)=>A(D(M(u[j[0]],d2(v,w,j[1],j[2])),M(u[j[1]],d2(v,w,j[0],j[2]))),M(u[j[2]],d2(v,w,j[0],j[1])));
const T=S.map(s=>s.map(cv)).map(r=>[M([0n,2n],A(r[0],r[1])),D(r[1],r[0]),D(r[3],r[2]),D(r[5],r[4])]);
const C=centers.V.filter(x=>x.n>=5).map(x=>({...x,X:x.C.split(",").map(BigInt).reduce((a,v,i)=>{if(i%2===0)a.push([v]);else a.at(-1).push(v);return a},[])}));
function coeff(X,u,v){let j=J2.find(([k,l])=>!z(d2(u,v,k,l)));if(!j)throw Error("same pseudopoint");let [k,l]=j,t=d2(u,v,k,l),a=d2(X,v,k,l),b=d2(u,X,k,l);if(I.some(i=>!z(D(M(t,X[i]),A(M(a,u[i]),M(b,v[i]))))))throw Error("bad chord"); if(sgn(a)*sgn(b)!==-1)throw Error("not strict exterior");return [a,t];}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let x=a%b;a=b;b=x}return a;}
function ratio(a,b){const x=M(a,cj(b)),y=M(b,cj(b));if(y[1])throw Error("norm");const g=gcd(gcd(x[0],x[1]),y[0])*(y[0]<0n?-1n:1n);return [...x,y[0]].map(a=>a/g).join(",");}
const mate=C.map(x=>{let a=new Array(32).fill(-1);for(const [p,q]of x.S){a[p]=q;a[q]=p}return a});
let H={},H0={},H1={},Q=[],L=0,max=0,sp=0;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let k=0;k<C.length;k++)if(k!==i&&k!==j){
 let O=[];for(let p=0;p<32;p++){let q=mate[i][p],r=mate[j][p];if(q>=0&&r>=0&&q!==r&&mate[k][q]===r)O.push([p,q,r]);}
 H[O.length]=(H[O.length]||0)+1;
 if(O.length<5)continue;
 if(!J3.every(idx=>z(d3(C[i].X,C[j].X,C[k].X,idx))))continue;
 ++L;
 const G=new Map(); for(const [p,q,r]of O){let [a,b]=coeff(C[i].X,T[p],T[q]),[c,d]=coeff(C[j].X,T[p],T[r]);let key=[sgn(a)*sgn(b),sgn(c)*sgn(d),ratio(M(a,d),M(b,c))].join("/");if(!G.has(key))G.set(key,[]);G.get(key).push([p,q,r]);}
 let top=0,top0=0,good=[];
 for(let [key,O1]of G){top0=Math.max(top0,O1.length);
  let best=0;
  function dfs(j,t,m){if(j===O1.length){best=Math.max(best,t);return;}dfs(j+1,t,m);const b=O1[j].reduce((s,x)=>s|(1n<<BigInt(x)),0n);if(!(m&b))dfs(j+1,t+1,m|b)}
  dfs(0,0,0n);top=Math.max(top,best); if(best>=5)good.push([key,O1]);
 }
 H0[top0]=(H0[top0]||0)+1;H1[top]=(H1[top]||0)+1;
 if(top>max){max=top;Q=[];}
 if(top===max)Q.push({i,j,k,good});
 if(good.length)sp+=good.length;
}

const TT=centers.V.map(x=>({...x,X:x.C.split(',').map(BigInt).reduce((a,v,i)=>{if(i%2===0)a.push([v]);else a.at(-1).push(v);return a},[]),mate:x.S.reduce((a,[p,q])=>(a[p]=q,a[q]=p,a),new Array(32).fill(-1))}));
let HH={},K=[], max4=0;
for(const {i,j,k,good}of Q)for(const [key,O1]of good){
 for(let l=0;l<TT.length;l++)if(TT[l].C!==C[i].C&&TT[l].C!==C[j].C){
 let G={};for(const [p,q,r]of O1){const s=TT[l].mate[p];
 if(s<0||s===q||s===r||O1.some(t=>t.includes(s)))continue;
 const [a,b]=coeff(C[i].X,T[p],T[q]),[c,d]=coeff(TT[l].X,T[p],T[s]);
 const key=[sgn(c)*sgn(d),ratio(M(a,d),M(b,c))].join("/");
 (G[key]??=[]).push([p,q,r,s]);
 }
 let best=Math.max(0,...Object.values(G).map(a=>a.length));HH[best]=(HH[best]||0)+1;max4=Math.max(best,max4);
 if(best>=3)K.push({i,j,k,l,G,O1});
 }
}
return {H,H0,H1,L,max,sp,HH,max4,K};

})(P,C);
if(G.sp!==36||G.max4!==2||G.HH[0]!==4968||G.HH[1]!==4140||G.HH[2]!==1800)throw Error("4th extension fails");
const L=((P,ctr)=>{
const {S,vertices,facets}=P, I=[0,1,2,3], J=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], z=x=>x[0]===0n&&x[1]===0n,
A=(a,b)=>[a[0]+b[0],a[1]+b[1]], M=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]], N=a=>[-a[0],-a[1]], D=(a,b)=>A(a,N(b));
function sg(x){const a=2n*x[0]+x[1],b=x[1],s=x=>(x>0n)-(x<0n);if(!a)return s(b);if(!b||s(a)===s(b))return s(a);return s(a)*s(a*a-5n*b*b);}
const W=vertices.map(v=>[[1n,0n],...v.map(u=>u.map(BigInt))]), T=S.map(s=>s.map(v=>v.map(BigInt))).map(s=>[M([0n,2n],A(s[0],s[1])),D(s[1],s[0]),D(s[3],s[2]),D(s[5],s[4])]);
const dot=(u,v)=>u.reduce((s,x,i)=>A(s,M(x,v[i])),[0n,0n]);
const det=(u,v,i,j)=>D(M(u[i],v[j]),M(u[j],v[i])); const L=[];
for(let {n,C,S}of ctr.V){
 const X=C.split(",").map(BigInt).reduce((a,x,i)=>{if(i%2===0)a.push([x]);else a.at(-1).push(x);return a},[]);
 const rows=W.map(w=>sg(dot(w,X))); if(rows.every(x=>!x))throw Error("physical sign all zero");
 const mate=new Array(32).fill(-1);
 for(let [p,q]of S){
  let u=T[p],v=T[q];let [i,j]=J.find(([i,j])=>!z(det(u,v,i,j)));let e=det(u,v,i,j),a=det(X,v,i,j),b=det(u,X,i,j);
  if(I.some(k=>!z(D(M(X[k],e),A(M(u[k],a),M(v[k],b))))))throw Error("bad exact chord center");
  if(sg(a)*sg(b)!==-1)throw Error("not a strict exterior");
  if(sg(a)*sg(e)>0)mate[p]=q;else mate[q]=p;
 }
 for(let sig of [1,-1]){
  const s=rows.map(x=>x*sig);const w=sig===1?mate:mate.reduce((r,x,i)=>{if(x>=0)r[x]=i;return r},new Array(32).fill(-1));
  const F=[1,-1].map(t=>facets.reduce((r,V,j)=>r+(V.every(i=>s[i]*t<=0)?2**j:0),0));
  for(let i=0;i<32;i++)if(w[i]>=0&&(!(F[0]>>>i&1)||!(F[1]>>>w[i]&1)))throw Error("oriented geometry inconsistency");
  L.push({n,C,sig,s,w,F});
 }
}
return L;
})(P,C);
const F=(raw=>{
const P=raw.vertices.map(x=>[[1n,0n],...x.map(y=>y.map(BigInt))]),Z=[0n,0n],A=(p,q)=>[p[0]+q[0],p[1]+q[1]],N=p=>[-p[0],-p[1]],D=(p,q)=>A(p,N(q)),M=(p,q)=>[p[0]*q[0]+p[1]*q[1],p[0]*q[1]+p[1]*q[0]+p[1]*q[1]],zero=p=>p[0]===0n&&p[1]===0n,I=[0,1,2,3];
const T=([a,b,c])=>A(D(M(a[0],D(M(b[1],c[2]),M(b[2],c[1]))),M(a[1],D(M(b[0],c[2]),M(b[2],c[0])))),M(a[2],D(M(b[0],c[1]),M(b[1],c[0]))));
const q=(a,b)=>a.reduce((s,x,i)=>A(s,M(x,b[i])),Z);
const U=new Set,pop=x=>{let n=0;while(x){x&=x-1;++n}return n;};
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++)for(let k=j+1;k<30;k++){
  let L=[P[i],P[j],P[k]];
  const g=I.map((_,a)=>(a&1?N:x=>x)(T(L.map(r=>r.filter((_,b)=>a!==b)))));
  if(!g.some(x=>!zero(x)))throw Error("degenerate three vertices");
  U.add(P.reduce((s,r,t)=>s+(zero(q(g,r))?1<<t:0),0));
}
const hist={},max=Math.max(...[...U].map(pop));
for(let u of U)hist[pop(u)]=(hist[pop(u)]||0)+1;
const E=new Set([0,...P.map((_,i)=>1<<i)]);
for(let f of raw.facets){
 let m=f.reduce((s,x)=>s+(1<<x),0);E.add(m);
}
for(let i=0;i<raw.facets.length;i++)for(let j=i+1;j<raw.facets.length;j++){
 let C=raw.facets[i].filter(x=>raw.facets[j].includes(x));
 if(C.length===2)E.add(C.reduce((m,x)=>m+(1<<x),0));else if(C.length>2)throw Error("overlap");
}
return {hist,max,planes:[...U].sort((a,b)=>a-b),faces:[...E].sort((a,b)=>a-b)};
})(P);
if(L.length!==610||F.max!==10||F.faces.length!==123)throw Error("invalid physical source");
console.error(JSON.stringify({triple5:G.sp,extension:G.HH,primalPlane:F.hist,faces:F.faces.length,centers:L.length}));
console.log(JSON.stringify(L));
