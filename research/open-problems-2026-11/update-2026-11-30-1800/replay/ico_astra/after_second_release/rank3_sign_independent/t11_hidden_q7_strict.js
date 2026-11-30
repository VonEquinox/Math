
const [V0,F,Q,E]=load("ico_pinned_phi_physical_data");
const R=V0.map((_,j)=>j),QF=Q.map(q=>q.reduce((a,i)=>(a|(1<<i))>>>0,0));
const C=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>i>a.length-k?[]:C(a.slice(i+1),k-1).map(y=>[x,...y]));
const bits=z=>R.filter(i=>z>>i&1),pop=z=>{let n=0;for(;z;z&=z-1)n++;return n};
const A=Q.map(q=>[q.filter(f=>F[f].length===3),q.filter(f=>F[f].length===5)]);
const stress=(j,x)=>{const[a,b]=A[j];return x[a[0]]+x[a[1]]-x[b[0]]-x[b[1]]};
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const R0=Array.from({length:32},(_,i)=>i),G0=new Map(),S0=new Map();
function faceRank(D,z){
 const p=1000000007n,J=R0.filter(i=>z>>>i&1),B=new Map();let n=0;
 for(const j of D){
  const r=J.map(i=>A[j][0].includes(i)?1n:A[j][1].includes(i)?p-1n:0n);
  for(let i=0;i<J.length;i++){
   if(!r[i])continue;
   if(!B.has(i)){B.set(i,r);n++;break;}
   const v=B.get(i),a=r[i],b=v[i];
   for(let k=i+1;k<J.length;k++){const y=(r[k]*b-a*v[k])%p;r[k]=y<0n?y+p:y;}
   r[i]=0n;
  }
 }
 return J.length-n;
}
function cone(mask,rev=false){
 const d=R.filter(j=>!(mask>>j&1));
 if(rev)d.reverse();
 const done=[];
 let L=R0.map(j=>[(1<<j)>>>0,R0.map(i=>i===j?1n:0n)]);
 for(;d.length;){
  let q=-1,v=Infinity,C;
  for(let j=0;j<d.length;j++){
   const y=L.map(([m,x])=>stress(d[j],x));let a=0,b=0;
   for(const t of y)if(t>0n)a++;else if(t<0n)b++;
   if(a*b<v){v=a*b;q=j;C=y;if(!v)break;}
  }
  const used=d.splice(q,1)[0],dim=new Map();
  const M=new Map(),P=[],N=[];
  for(let j=0;j<C.length;j++)if(C[j]>0n)P.push(j);else if(C[j]<0n)N.push(j);else M.set(L[j][0],L[j][1]);
  for(const p of P)for(const n of N){
   const [a,x]=L[p],[b,y]=L[n],z=(a|b)>>>0;
   if(M.has(z))continue;
   if(rev){if(!dim.has(z))dim.set(z,faceRank(done,z));if(dim.get(z)!==2)continue;}
   else{let c=0;for(const [m]of L)if(!(m&~z)&&++c>2)break;if(c!==2)continue;}
   const X=R0.map(i=>C[p]*y[i]-C[n]*x[i]),g=X.reduce(gcd,0n);
   if(!g||X.some(u=>u<0n))throw new Error("bad ray");
   M.set(z,X.map(x=>x/g));
  }
  L=[...M];done.push(used);
 }
 return L.map(([m,X])=>{
  const S=R.reduce((t,j)=>stress(j,X)!==0n?t|(1<<j):t,0);
  if(S&~mask)throw new Error("span exception");
  return [m,S,R.reduce((z,j)=>stress(j,X)>0n?z|(1<<j):z,0),R.reduce((z,j)=>stress(j,X)<0n?z|(1<<j):z,0),X];
 });
}
function supports(mask,zero,rev=false){
 let cfg=S0.get(mask);
 if(!cfg){cfg=new Map();S0.set(mask,cfg);}
 if(cfg.has(zero))return cfg.get(zero);
 let c=G0.get(mask);if(!c){c=cone(mask,rev);if(rev){const P=cone(mask,false);const key=x=>JSON.stringify(x.slice().sort((a,b)=>a[0]-b[0]),(_,v)=>typeof v==="bigint"?String(v):v);if(key(c)!==key(P))throw new Error('cone replay '+mask);}G0.set(mask,c)}
 let y=0,z=0;
 for(const [m,s]of c)if(!(m&zero)){y|=s;z=(z|m)>>>0;}
 const r=y===mask?z:0;cfg.set(zero,r);return r;
}
const F0=Array.from({length:8},(_,i)=>
  [...Array(3).keys()].reduce((z,j)=>z|(1<<(2*j+(i>>j&1))),0));
const TF=[[0,1,6,5],[2,3,4],[0,3,2,7,5],[1,4,2,7,6],[0,1,4,3],[5,6,7]];
const F1=F0.map((_,k)=>TF.reduce((z,f,i)=>f.includes(k)?z:z|(1<<i),0));

const parity=Array.from({length:64},(_,s)=>C([0,1,2,3,4,5],3).filter(([a,b,c])=>(s>>a&1)===(s>>c&1)&&(s>>a&1)!==(s>>b&1)).length);
if(parity.some(a=>a%2||a>8))throw new Error("6-axis short cap");
function oldgraph(F0){return F0.map((a,i)=>F0.flatMap((b,j)=>i!==j&&pop(a|b)===4?[j]:[]));}
function trimmed(F0,i){
 const G=oldgraph(F0),W=[...Array(8).keys()].filter(j=>j!==i);
 if(G.some(a=>a.length!==3))throw new Error("old valence");
 const H=G.map((a,j)=>[...new Set([...a.filter(k=>k!==i),...(G[i].includes(j)?G[i].filter(k=>k!==j):[])])]);
 const v=W[0],P=[];
 function go(T,mask){
  if(T.length===7){if(T[1]<T[6]&&H[T[6]].includes(v))P.push(T.map(k=>F0[k]));return}
  for(const j of H[T.at(-1)])if(j!==i&&!(mask>>j&1))go([...T,j],mask|(1<<j));
 }
 go([v],1<<v);return P;
}
const TY=[F0,F1].map(C=>C.flatMap((_,j)=>trimmed(C,j)));
const PP=new Map();
for(let k=0;k<TY.length;k++)for(const C of TY[k])for(const A of [C,C.slice().reverse()])for(let u=0;u<7;u++){
 const r=A.slice(u).concat(A.slice(0,u));
 const a=Array.from({length:6},(_,i)=>r.reduce((z,m,j)=>(m>>i&1)?z|(1<<j):z,0)).sort((a,b)=>a-b);
 const T=Array.from({length:7},(_,i)=>a.reduce((z,m,j)=>(m>>i&1)?z|(1<<j):z,0));
 if(T.some(v=>pop(v)!==3))throw new Error("positive primitive should be a triple");
 const key=a.join(',');
 if(!PP.has(key))PP.set(key,[k,T]);
}
const q0=V0.map(v=>v.map(q=>q.map(BigInt)));
const Z=[0n,0n],add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d],mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const diff=(a,b)=>a.map((x,i)=>sub(x,b[i])),cross=(a,b)=>[[1,2],[2,0],[0,1]].map(([i,j])=>sub(mul(a[i],b[j]),mul(a[j],b[i])));
const dot=(a,b)=>a.reduce((s,x,j)=>add(s,mul(x,b[j])),Z);
const sign=([a,b])=>{const t=2n*a+b;if(!t)return b>0n?1:b<0n?-1:0;if(!b||t*b>0n)return t>0n?1:-1;return (t>0n?1:-1)*(t*t-5n*b*b>0n?1:-1)};
function nativeCycle(mask){
 const I=bits(mask),[a,b,c]=I.map(i=>q0[i]),n=cross(diff(b,a),diff(c,a));
 const W=new Map(I.map(i=>[i,I.filter(j=>{
  if(i===j)return false;
  const T=new Set(I.filter(k=>k!==i&&k!==j).map(k=>sign(dot(n,cross(diff(q0[j],q0[i]),diff(q0[k],q0[i]))))));
  if(T.has(0))throw new Error("degenerate native edge");
  return T.size===1;
 })]));
 if([...W.values()].some(q=>q.length!==2))throw new Error("not cycle");
 const t=Math.min(...I),L=[t,Math.min(...W.get(t))];
 while(L.length<I.length)L.push(W.get(L.at(-1)).find(j=>j!==L.at(-2)));
 if(new Set(L).size!==I.length||!W.get(L.at(-1)).includes(t))throw new Error("not simple");
 return L;
}

function placements(H){
 const L=nativeCycle(H),Q=[];
 for(const [g,S]of PP.values()){
  const E=L.map((v,i)=>[v,S[i]]);
  const Z=Array.from({length:6},(_,i)=>E.reduce((z,[v,k])=>(k>>i&1)?(z|QF[v])>>>0:z,0));
  Q.push({type:g,E,Z});
 }
 return Q;
}
const e0=E[0],PTH=[0,1,2,3,4,5].filter(w=>!e0.includes(w)).flatMap(w=>{
 const a=R.filter(j=>E[j].includes(w)&&E[j].includes(e0[0]));
 const b=R.filter(j=>E[j].includes(w)&&E[j].includes(e0[1]));
 return a.flatMap(x=>b.map(y=>(1<<x)|(1<<y)));
});
function groups(m){
 const P=PTH.filter(z=>!(z&m)),Q=[];
 if(!(m&2))for(const p of P)Q.push([p,2]);
 for(const[a,b]of C(P,2))if(!(a&b))Q.push([a,b]);
 return Q;
}
const I0=[0,1,2,3,4,5];
function cover(E,Z){
 for(const [j,m]of E){
  let y=0;
  for(let i=0;i<6;i++)if(m>>i&1)y=(y|Z[i])>>>0;
  if(y!==((~QF[j])>>>0))return false;
 }
 return true;
}
function panel(H,rev,stats){
 const S=placements(H),G=groups(H),R=[];
 for(const {type,E,Z}of S)for(const[a,b]of G){
  const D=a|b|1;
  stats.initial=(stats.initial??0)+1;
  const M=Z.map(z=>supports(D,z,rev));
  if(M.filter(Boolean).length<3){stats.nonroots=(stats.nonroots??0)+1;continue;}
  const C=Z.map(z=>supports(D^1,(z|QF[0])>>>0,rev));
  if(!C.some(Boolean)){stats.anchor=(stats.anchor??0)+1;continue;}
  const cand=(p)=>I0.map(i=>pop(p)===1?[supports(D^p,Z[i],rev)]:bits(p).map(j=>supports(D^p,(Z[i]|QF[j])>>>0,rev)));
  const A=cand(a),B=cand(b);
  for(const c of I0)if(C[c])for(const u of I0)if(u!==c&&A[u].some(Boolean))for(const v of I0)if(v!==c&&v!==u&&B[v].some(Boolean)){
   if(M.some((r,w)=>!r&&w!==c&&w!==u&&w!==v))continue;
   for(const i of A[u])if(i)for(const j of B[v])if(j){
    const T=M.slice();T[c]=C[c];T[u]=i;T[v]=j;
    stats.native=(stats.native??0)+1;
    if(!cover(E,T))continue;
    R.push([H,type,a,b,c,u,v,E]);
   }
  }
 }
 return R;
}

function* perm(a,L=[]){if(!a.length){yield L;return}for(let i=0;i<a.length;i++)yield* perm(a.filter((_,j)=>i!==j),[...L,a[i]]);}
const SIGS=new Map(),std=[0,1,2,3,4,5],trip=C(std,3);
function signedAxes(E,a,b,c){
 const T=new Set(E.map(x=>x[1])),key=[...[...T].sort((a,b)=>a-b),a,b,c].join(',');
 if(SIGS.has(key))return SIGS.get(key);
 const W=new Map();
 for(const Q of perm(std))for(let sigma=0;sigma<64;sigma++){
  const J=new Set();
  for(const [i,j,k]of trip){
   if((sigma>>i&1)!==(sigma>>j&1)&&(sigma>>i&1)===(sigma>>k&1))J.add((1<<Q[i])|(1<<Q[j])|(1<<Q[k]));
  }
  if(J.size!==8||[...T].some(u=>!J.has(u)))continue;
  const d=std.map(j=>{const x=Q.indexOf(j),q=(sigma>>x&1)?-1:1;return [q,q*x];});
  const f=(i,j)=>d[i][0]*d[j][1]-d[i][1]*d[j][0];
  const N=[[],[],[]];
  for(const k of std){
   const x=f(a,k)*f(c,b),y=f(c,k)*f(a,b);
   N[0].push(Math.sign(x));N[1].push(Math.sign(y-x));N[2].push(-Math.sign(y));
  }
  if(N[0][a]||N[1][b]||N[2][c])throw new Error("axis normalization");
  W.set(JSON.stringify(N),N);
 }
 if(!W.size)throw new Error("no 2D sign configuration");
 const out=[...W.values()];SIGS.set(key,out);
 return out;
}
function alpha(j){const[a,b]=E[0],[u,v]=E[j];if(j===0)return 1;
 if(u===a||v===b)return 1;
 if(v===a||u===b)return -1;
 throw new Error("expected anchor detour edge");
}
const CACHE=new Map();
function marginal(D,Z,P,N){
 const t=[D,Z,P,N].join(':');
 if(CACHE.has(t))return CACHE.get(t);
 let W=G0.get(D);if(!W){W=cone(D,REVERSE);G0.set(D,W);}
 let a=0,b=0,s=0;
 for(const[m,d,p,n]of W)if(!(m&Z)){a|=p;b|=n;s=(s|m)>>>0;}
 const r=!(P&~a)&&!(N&~b)?s:0;
 CACHE.set(t,r);return r;
}
function signedPanel(z,stats){
 const [H,ty,L0,L1,c,a,b,E]=z,D=L0|L1|1;
 const N= exactAxes(E,a,b,c);
 const O=std.map(i=>E.reduce((z,[j,m])=>(m>>i&1)?(z|QF[j])>>>0:z,0)),Q=[];
 for(const i of pop(L0)===2?bits(L0):[null])for(const j of pop(L1)===2?bits(L1):[null]){
  const M=O.slice();M[c]=(M[c]|QF[0])>>>0;
  if(i!==null)M[a]=(M[a]|QF[i])>>>0;
  if(j!==null)M[b]=(M[b]|QF[j])>>>0;
  for(const A of N)for(const e of [-1,1]){
   const W=std.map(k=>{
    let p=0,n=0;
    for(const j of bits(D)){
     const g=L0>>j&1?0:L1>>j&1?1:2;
     const s=A[g][k]*alpha(j)*e;
     if(s>0)p|=1<<j;else if(s<0)n|=1<<j;
    }
    const d=k===a?D^L0:k===b?D^L1:k===c?D^1:D;
    if((p|n)!==d)throw new Error("strict support");
    return [d,M[k],p,n];
   });
   stats.tested=(stats.tested??0)+1;
   const M0=W.map(([d,z,p,n])=>marginal(d,z,p,n));
   if(M0.every(Boolean)&&cover(E,M0))Q.push([z,i,j,A,e,W]);
  }
 }
 return Q;
}

function spatialPanel(rec,stats,reverse=false){
 const [H,F,_new,_hid,a,b]=rec, K=F.concat((1<<a)|(1<<b));
 const x=bits(H).map(j=>[j,K.reduce((z,m,i)=>(m>>j&1)?z:z|(1<<i),0)]);
 if(x.some(q=>pop(q[1])!==3)||new Set(x.map(q=>q[1])).size!==7){
  stats.wrongValence=(stats.wrongValence??0)+1;return [];
 }
 const ZZ=std.map(i=>x.reduce((z,[j,m])=>(m>>i&1)?(z|QF[j])>>>0:z,0));
 const Q=[];
 for(const[a,b]of groups(H)){
  const D=a|b|1;stats.initial=(stats.initial??0)+1;
  const M=ZZ.map(z=>supports(D,z,reverse));
  if(M.filter(Boolean).length<3){stats.nonroots=(stats.nonroots??0)+1;continue;}
  const C=ZZ.map(z=>supports(D^1,(z|QF[0])>>>0,reverse));
  if(!C.some(Boolean)){stats.anchor=(stats.anchor??0)+1;continue;}
  const make=p=>std.map(i=>pop(p)===1?[supports(D^p,ZZ[i],reverse)]:bits(p).map(j=>supports(D^p,(ZZ[i]|QF[j])>>>0,reverse)));
  const A=make(a),B=make(b);
  for(const c of std)if(C[c])for(const u of std)if(u!==c&&A[u].some(Boolean))for(const v of std)if(v!==c&&v!==u&&B[v].some(Boolean)){
   if(M.some((r,w)=>!r&&w!==c&&w!==u&&w!==v))continue;
   for(const i of A[u])if(i)for(const j of B[v])if(j){
    const T=M.slice();T[c]=C[c];T[u]=i;T[v]=j;
    stats.native=(stats.native??0)+1;
    if(!cover(x,T))continue;
    Q.push([H,1,a,b,c,u,v,x]);
   }
  }
 }
 return Q;
}

const Exact=new Map();
const O1=[1n,0n],N1=x=>x.map(y=>-y),nz=x=>x.some(y=>y!==0n);
const determinant=B=>B.length===1?B[0][0]:B[0].reduce((a,w,i)=>add(a,mul([i%2===0?1n:-1n,0n],mul(w,determinant(B.slice(1).map(r=>r.filter((_,j)=>j!==i)))))),Z);
const rat=(p,d=1n)=>{if(!d)throw new Error("denominator");if(d<0n){d=-d;p=N1(p);}const g=gcd(gcd(p[0],p[1]),d);return [p[0]/g,p[1]/g,d/g];};
const addR=([a,b,d],[x,y,e])=>rat([a*e+x*d,b*e+y*d],d*e);
const cmp=([a,b,d],[x,y,e])=>sign([a*e-x*d,b*e-y*d]);
const inv=(a,b)=>rat(mul(a,[b[0]+b[1],-b[1]]),b[0]*b[0]+b[0]*b[1]-b[1]*b[1]);
const full=[0,1,2,3,4,5];
const plane=(F,m)=>{
 const[a,b,c]=bits(F).map(i=>q0[i]),n=cross(diff(b,a),diff(c,a));
 const w=[...n,N1(dot(n,a))],j=bits(m&~F)[0];
 const s=sign(dot(w,[...q0[j],O1]));if(!s)throw new Error("face orientation");
 return s>0?w:w.map(N1);
};
function exactSigns(rec){
 const [m,F,_new,_hide,a,b,_,_d,L,_flags,H]=rec;
 const O=F.map(f=>plane(f,m)),A0=H[0].map(p=>p.map(BigInt)),A1=H[1].map(p=>p.map(BigInt)),[l,r]=L.map(x=>x.map(BigInt));
 const cut=[];
 for(const V of C(O,3)){
  const a=determinant([...V,A0]),b=determinant([...V,A1]);
  if(!nz(b)){if(!nz(a))throw new Error("flat interval geometry");continue;}
  const x=inv(N1(a),b);
  if(cmp(x,l)>0&&cmp(x,r)<0)cut.push(x);
 }
 cut.sort(cmp);const Z0=[l,...cut.filter((x,i)=>!i||cmp(x,cut[i-1])),r],X=[];
 for(let j=0;j+1<Z0.length;j++){
  if(cmp(Z0[j],Z0[j+1])>=0)throw new Error("interval order");
  const[a,b,d]=addR(Z0[j],Z0[j+1]),t=rat([a,b],2n*d);
  const Ht=A0.map((a,i)=>add(mul(a,[t[2],0n]),mul(A1[i],t.slice(0,2))));
  const F0=O.concat([Ht]),B=F0.slice(0,4),p=determinant(B);
  if(!nz(p))throw new Error("known facet basis");
  const G=[...B.map((u,i)=>[4,5].map(j=>N1(determinant(B.map((v,k)=>k===i?F0[j]:v))))),[p,Z],[Z,p]];
  const T=G.map(([a,b])=>G.map(([c,d])=>sign(sub(mul(a,d),mul(b,c)))));
  if(T.some((r,i)=>r.some((x,j)=>!x&&i!==j)))throw new Error("not a generic Gale chart");
  const Y=[Z0[j],Z0[j+1]].map(t=>A0.map((a,i)=>add(mul(a,[t[2],0n]),mul(A1[i],t.slice(0,2)))));
  const open=[j>0||rec[9][0],j+2<Z0.length||rec[9][1]];
  for(let i=0;i<2;i++)if(C(O,3).some(Q=>!nz(determinant([...Q,Y[i]]))))open[i]=true;
  X.push([T,O,Y,open]);
 }
 return X;
}
function exactAxes(E,a,b,c){
 const Q=Exact.get(JSON.stringify(E));
 if(!Q)throw new Error("missing geometry for sign choices");
 const F=new Map();
 for(const T of Q){
  const N=[std.map(k=>T[a][k]*T[c][b]),std.map(k=>T[c][a]*T[k][b]),std.map(k=>-T[c][k]*T[a][b])];
  F.set(JSON.stringify(N),N);
 }
 return [...F.values()];
}
function tables(D){
 const Z=new Set(D.map(u=>JSON.stringify(u[7])));
 const H=load("t11_6443_high7_spatial_hidden_one_exact_intervals").H;
 let n=0;
 for(const rec of H){
  const [m,F,_,_i,a,b]=rec,B=F.concat((1<<a)|(1<<b));
  const E=bits(m).map(j=>[j,B.reduce((z,k,i)=>(k>>j&1)?z:z|(1<<i),0)]);
  const q=JSON.stringify(E);if(!Z.has(q))continue;
  const t=exactSigns(rec).map(x=>x[0]);n+=t.length;
  if(!Exact.has(q))Exact.set(q,[]);
  Exact.get(q).push(...t);
 }
 if(Exact.size!==Z.size)throw new Error("geometry correspondence");
 return n;
}

const CSG=new Map();
function signedGens(D,Z,P,N){
 const t=[D,Z,P,N].join(':');if(CSG.has(t))return CSG.get(t);
 let W=G0.get(D);if(!W){W=cone(D);G0.set(D,W);}
 W=W.filter(r=>!(r[0]&Z));
 const J=bits(D),n=W.length,m=n+J.length,zero=Array(m).fill(0n);
 const R=J.map(j=>W.map(x=>BigInt((P>>j&1)?1:-1)*stress(j,x[4])));
 if(!W.length){CSG.set(t,[]);return [];}
 let L=W.map((q,i)=>{const x=zero.slice();x[i]=1n;return [1n<<BigInt(i),x];});
 for(let h=0;h<J.length;h++){
  const k=n+h,x=zero.slice();x[k]=1n;
  L.push([1n<<BigInt(k),x]);
  const S=L.map(([,v])=>R[h].reduce((x,a,i)=>x+a*v[i],-v[k]));
  const V=new Map(),A=[],B=[];
  for(let i=0;i<L.length;i++)if(S[i]>0n)A.push(i);else if(S[i]<0n)B.push(i);else V.set(...L[i]);
  for(const a of A)for(const b of B){
   const [p,x]=L[a],[q,y]=L[b],u=p|q;
   if(V.has(u))continue;let c=0;
   for(const[p]of L)if(!(p&~u)&&++c>2)break;
   if(c!==2)continue;
   const r=x.map((v,i)=>S[a]*y[i]-S[b]*v),g=r.reduce(gcd,0n);
   if(!g||r.some(x=>x<0n))throw new Error("slack cone");
   V.set(u,r.map(x=>x/g));
  }
  L=[...V];
 }
 let r=0n;
 for(const [m]of L)r|=m;
 for(let h=0;h<J.length;h++)if(!(r>>BigInt(n+h)&1n)){CSG.set(t,[]);return [];}
 const G=new Map();
 for(const[m,x]of L){
  const y=Array(32).fill(0n);
  for(let i=0;i<n;i++)if(x[i])for(let f=0;f<32;f++)y[f]+=x[i]*W[i][4][f];
  const g=y.reduce(gcd,0n);if(!g)throw new Error("projection of coefficient cone was zero");
  const u=y.map(x=>x/g);G.set(u.join(','),u);
 }
 const V=[...G.values()];CSG.set(t,V);return V;
}

const SOL=(()=>{

const [V0,F,Q,E]=load("ico_pinned_phi_physical_data"),V=V0.map(x=>x.map(y=>y.map(BigInt)));

const Z=[0n,0n],O=[1n,0n];
const L=(a,b)=>[a[0]+b[0],a[1]+b[1]],N=a=>a.map(x=>-x),M=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const S=(a,b)=>L(a,N(b)),D=(a,b)=>a.map((x,j)=>S(x,b[j])),dot=(a,b)=>a.reduce((s,x,i)=>L(s,M(x,b[i])),Z);
const cross=(a,b)=>[[1,2],[2,0],[0,1]].map(([i,j])=>S(M(a[i],b[j]),M(a[j],b[i])));
const nz=x=>x[0]!==0n||x[1]!==0n;
const s=([a,b])=>{a=2n*a+b;if(!a)return b>0n?1:b<0n?-1:0;if(!b||a*b>0n)return a>0n?1:-1;return (a>0n?1:-1)*(a*a-5n*b*b>0n?1:-1)};
const C=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>i>a.length-k?[]:C(a.slice(i+1),k-1).map(y=>[x,...y]));
const det=B=>B.length===1?B[0][0]:B[0].reduce((a,w,j)=>L(a,M([j%2===0?1n:-1n,0n],M(w,det(B.slice(1).map(r=>r.filter((_,k)=>k!==j)))))),Z);
const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const fq=(u,d=1n)=>{if(!d)throw new Error("den");if(d<0n){u=N(u);d=-d}const g=gcd(gcd(...u),d);return [u[0]/g,u[1]/g,d/g]};
const radd=([a,b,d],[x,y,e])=>fq([a*e+d*x,b*e+d*y],d*e),rneg=([a,b,d])=>[-a,-b,d],rmul=([a,b,d],[x,y,e])=>fq(M([a,b],[x,y]),d*e);
const rinv=([a,b,d])=>fq([(a+b)*d,-b*d],a*a+a*b-b*b);
const re=(a,b)=>a.every((x,i)=>x===b[i]),rs=([a,b,d])=>s([a,b]);
const FC=[0,1,2,3];
function plane(I,W){
 const[a,b,c]=I.slice(0,3).map(i=>V[i]);let u=cross(D(b,a),D(c,a)),z=N(dot(u,a));
 const j=W.find(k=>!I.includes(k)),f=s(dot([...u,z],[...V[j],O]));
 if(!f)throw new Error("oriented face missing");
 if(f<0){u=u.map(N);z=N(z);}
 return [...u,z];
}
const J=V.map((_,i)=>i),U=F.map(L=>plane(L,J));
const more=Q.map(L=>{
 const B=L.map(i=>U[i]);
 const K=C(FC,3).find(K=>B.some((u,j)=>nz(det(B.filter((_,i)=>i!==j).map(r=>K.map(k=>r[k]))))));
 const v=B.map((u,j)=>M([j%2===0?1n:-1n,0n],det(B.filter((_,i)=>i!==j).map(r=>K.map(k=>r[k])))));
 const signs=L.map(i=>F[i].length===3?1:-1);
 const w=v.map((u,j)=>M(u,[BigInt(signs[j]),0n]));
 if(new Set(w.map(s)).size!==1||!s(w[0]))throw new Error("native not balance");
 return [L,w.map(u=>fq(s(u)>0?u:N(u)))];
});
const chars=Array(32).fill(null);chars[0]=fq(O);
for(let change=true;change;){
 change=false;
 for(const[L,w]of more){
  const i=L.findIndex(j=>chars[j]);if(i<0)continue;const p=rmul(chars[L[i]],rinv(w[i]));
  L.forEach((j,k)=>{const q=rmul(w[k],p);if(!chars[j]){chars[j]=q;change=true;}else if(!re(chars[j],q))throw new Error("model row scale conflict");});
 }
}
if(chars.some(a=>!a))throw new Error("disconnected facets");
for(const[L]of more)for(const c of FC){
 const q=L.reduce((t,j)=>radd(t,rmul(chars[j],fq(F[j].length===3?U[j][c]:N(U[j][c])))),fq(Z));
 if(rs(q))throw new Error("A identity");
}

const is0=x=>!x[0]&&!x[1];

function conicField(G,b){
 const n=G.length,m0=b.length;
 if(G.some(r=>r.length!==m0))throw new Error("bad dimensions");
 const z=fq(Z),u=fq(O),col=(x)=>Array(x).fill(z);
 const take=[],B=[];
 const add=(f,a,b)=>radd(f,rmul(a,b));
 for(let row=0;row<m0;row++){
  const r=REVERSE?m0-1-row:row;
  const v=G.map(x=>x[r]);v.push(b[r]);const W=new Map([[r,u]]);
  for(const[q,a,P]of B){
   const c=rneg(v[q]);if(is0(c))continue;
   for(let k=0;k<=n;k++)v[k]=add(v[k],c,a[k]);
   for(const [j,x]of P)W.set(j,add(W.get(j)??z,c,x));
  }
  const i=v.findIndex((x,j)=>j<n&&!is0(x));
  if(i<0){
   if(is0(v[n]))continue;
   const dir=rs(v[n])<0?u:rneg(u),d=[...W].filter(([,a])=>!is0(a)).map(([j,a])=>[j,rmul(dir,a)]);
   const f=(a,d)=>d.reduce((t,[j,x])=>add(t,x,a[j]),z);
   if(rs(f(b,d))>=0||G.some(x=>!is0(f(x,d))))throw new Error("bad equality Farkas");
   return {yes:false,kind:"affine",rank:take.length,dual:d.map(([j,v])=>[j,v.map(String)])};
  }
  take.push(r);const q=rinv(v[i]);
  B.push([i,v.map(a=>rmul(q,a)),new Map([...W].map(([j,a])=>[j,rmul(q,a)]))]);
 }
 const m=take.length,signs=take.map(i=>rs(b[i])<0?rneg(u):u);
 const T=take.map((f,i)=>[...G.map(r=>rmul(r[f],signs[i])),...take.map((_,j)=>i===j?u:z),rmul(b[f],signs[i])]);
 const basis=take.map((_,j)=>n+j);
 const obj=col(n+m+1);
 for(const r of T)for(let j=0;j<obj.length;j++)obj[j]=radd(obj[j],r[j]);
 for(let j=n;j<n+m;j++)obj[j]=radd(obj[j],rneg(u));
 let pivots=0;
 while(true){
  const y=obj.findIndex((a,i)=>i<n+m&&rs(a)>0);if(y<0)break;
  let k=-1,t=null;
  for(let i=0;i<m;i++)if(rs(T[i][y])>0){
   const v=rmul(T[i][n+m],rinv(T[i][y])),r=!t?-1:rs(radd(v,rneg(t)));
   if(r<0||r===0&&basis[i]<basis[k]){k=i;t=v;}
  }
  if(k<0)throw new Error("unbounded phase1");
  const p=rinv(T[k][y]);for(let j=0;j<=n+m;j++)T[k][j]=rmul(T[k][j],p);
  for(let i=0;i<m;i++)if(i!==k&&!is0(T[i][y])){
   const c=rneg(T[i][y]);for(let j=0;j<=n+m;j++)T[i][j]=add(T[i][j],c,T[k][j]);
  }
  const x=rneg(obj[y]);for(let j=0;j<=n+m;j++)obj[j]=add(obj[j],x,T[k][j]);
  basis[k]=y;if(++pivots>10000)throw new Error("Bland cap");
 }
 const slack=basis.reduce((a,j,i)=>j>=n?radd(a,T[i][n+m]):a,z);
 if(rs(slack)<0)throw new Error("artificial negative");
 if(!is0(slack)){
  const y=take.map((f,k)=>[f,rmul(signs[k],T.reduce((a,t,i)=>basis[i]>=n?radd(a,rneg(t[n+k])):a,z))]);
  const dot=(r,y)=>y.reduce((a,[f,c])=>add(a,c,r[f]),z);
  if(rs(dot(b,y))>=0||G.some(v=>rs(dot(v,y))<0))throw new Error("invalid dual");
  return {yes:false,kind:"capacity",rank:m,pivots,dual:y.filter(([f,x])=>!is0(x)).map(([f,x])=>[f,x.map(String)])};
 }
 const x=col(n);
 basis.forEach((a,j)=>{if(a<n)x[a]=T[j][n+m]});
 if(x.some(a=>rs(a)<0)||b.some((a,j)=>!is0(x.reduce((p,t,i)=>add(p,t,G[i][j]),rneg(a)))))throw new Error("invalid primal witness");
 return {yes:true,rank:m,pivots,x,linear:B.map(([q,v])=>[q,v.slice(0,n)]),tableau:T,basis,take,signs};
}

return {conicField,fq,radd,rneg,rmul,rinv,rs,is0,sourceU:U,native:j=>U.map((a,f)=>rmul(chars[f],fq(dot(a,[...V[j],O])))),native0:U.map((a,f)=>rmul(chars[f],fq(dot(a,[...V[0],O])))),b:U.flatMap((r,f)=>r.map(u=>rmul(chars[f],fq(u))))};
})();
function signature(T,a,b,c){
 const N=[std.map(k=>T[a][k]*T[c][b]),std.map(k=>T[c][a]*T[k][b]),std.map(k=>-T[c][k]*T[a][b])];
 return JSON.stringify(N);
}
function geometric(R){
 const geo=new Map();
 const X=new Set(R.map(v=>JSON.stringify(v[0][7])));
 for(const q of load("t11_6443_high7_spatial_hidden_one_exact_intervals").H){
  const [m,F,_,_i,a,b]=q,B=F.concat((1<<a)|(1<<b));
  const E=bits(m).map(j=>[j,B.reduce((z,k,i)=>(k>>j&1)?z:z|(1<<i),0)]);
  const k=JSON.stringify(E);
  if(!X.has(k))continue;
  const W=exactSigns(q);
  if(!geo.has(k))geo.set(k,[]);
  for(const [S,Q,H,open]of W)geo.get(k).push([S,Q,H,q,open]);
 }
 return geo;
}

const b4=[0,1,2,3];
const rzero=SOL.fq(Z),rone=SOL.fq(O1),rminus=SOL.rneg(rone),fa=SOL.radd,fm=SOL.rmul,fn=SOL.rneg,fi=SOL.rinv,fz=SOL.is0,sg=SOL.rs;
const fs=(a,b)=>fa(a,fn(b));
const in01=t=>sg(t)>=0&&sg(fs(t,rone))<=0;
function frameRank(A){
 return C(b4,A.length).some(t=>nz(determinant(A.map(r=>t.map(j=>r[j])))));
}
function geometricPin(F,H,A){
 let pin=null;
 for(let i=0;i<32;i++){
  const V=F.filter((r,k)=>A[k].some(u=>u[i]!==0n)),w=SOL.sourceU[i];
  if(V.length>=4||!frameRank(V.concat([w])))continue;
  if(!A[5].some(u=>u[i]!==0n))return {bad:"no hidden coefficient"};
  if(V.length>=3)continue;
  for(const I of C(b4,V.length+2)){
   const [a,b]=H.map(h=>determinant(V.concat([w,h]).map(r=>I.map(k=>r[k]))));
   const v=sub(b,a);
   if(!nz(v)){if(nz(a))return {bad:"affine coefficient outside entire pencil"};continue;}
   const x=inv(N1(a),v);
   if(!in01(x)||pin&&cmp(x,pin)!==0)return {bad:"incompatible fitted star parameters"};
   pin=x;
  }
 }
 return {pin};
}
function convMix(H,[a,b,d]){
 const w=[a,b],v=sub([d,0n],w);
 return H[0].map((h,k)=>add(mul(h,v),mul(H[1][k],w)));
}
function hiddenProjection(p,G,which=undefined){
 const r=Array(32).fill(rzero);
 for(let i=0;i<p.length;i++)if(G[i][0]===which&&!fz(p[i])){
  const x=G[i][1];
  for(let k=0;k<32;k++)if(x[k])r[k]=fa(r[k],fm(p[i],SOL.fq([x[k],0n])));
 }
 return r;
}
function pinQuotient(P,G){
 const line=P.linear,n=G.length;
 const inds=new Set(line.map(v=>v[0])),B=[];
 const red=(v)=>{
  const r=v.slice();
  for(const [i,u]of B)if(!fz(r[i])){const t=r[i];for(let k=0;k<32;k++)r[k]=fs(r[k],fm(u[k],t));}
  return r;
 };
 const ins=(v)=>{
  const r=red(v),j=r.findIndex(a=>!fz(a));if(j<0)return;
  const u=fi(r[j]);B.push([j,r.map(x=>fm(x,u))]);
 };
 for(let j=0;j<n;j++)if(!inds.has(j)){
  const w=Array(n).fill(rzero);w[j]=rone;
  for(let h=line.length-1;h>=0;h--){
   const [i,L]=line[h];w[i]=fn(L.reduce((a,v,k)=>k!==i?fa(a,fm(v,w[k])):a,rzero));
  }
  if(line.some(([k,L])=>!fz(L.reduce((a,x,i)=>fa(a,fm(x,w[i])),rzero))))throw new Error("bad homogeneous affine lift direction");
  ins(hiddenProjection(w,G,5));ins(hiddenProjection(w,G,6));
 }
 const x=red(hiddenProjection(P.x,G,5)),y=red(hiddenProjection(P.x,G,6));
 const z=x.map((v,i)=>fa(v,y[i])),i=z.findIndex(v=>!fz(v));
 if(i<0)return {bad:x.some(t=>!fz(t))?"quotient total vanished but parts not":null,dim:B.length};
 const t=fm(y[i],fi(z[i]));
 if(!in01(t)||y.some((u,j)=>!fz(fs(u,fm(t,z[j])))))return {bad:"nonproportional hidden weights in affine quotient",dim:B.length};
 return {pin:t,dim:B.length};
}
function buildTensor(F,H,A){
 const G=[],M=[];
 for(let k=0;k<5+H.length;k++){
  const Q=k<5?F[k]:H[k-5],V=A[Math.min(k,5)];
  for(const v of V){
   G.push(v.flatMap(w=>Q.map(([a,b])=>SOL.fq([w*a,w*b]))));
   M.push([k,v]);
  }
 }
 if(REVERSE){G.reverse();M.reverse();}
 return [SOL.conicField(G,SOL.b),M,G];
}

function exactActive(P,G,target=SOL.b){
 const n=G.length,m=P.take.length,T=P.tableau.map(r=>r.slice()),B=P.basis.slice();
 const z=rzero,one=rone,ng=v=>fn(v),s=sg;
 const pivot=(i,j)=>{
  const c=fi(T[i][j]);
  for(let k=0;k<=n+m;k++)T[i][k]=fm(T[i][k],c);
  for(let r=0;r<m;r++)if(r!==i&&!fz(T[r][j])){
   const p=T[r][j];for(let k=0;k<=n+m;k++)T[r][k]=fs(T[r][k],fm(p,T[i][k]));
  }
  B[i]=j;
 };
 for(let i=0;i<m;i++)if(B[i]>=n){
  if(!fz(T[i][n+m]))throw new Error("positive artificial in feasibility");
  const j=T[i].findIndex((a,k)=>k<n&&!fz(a)&&!B.includes(k));
  if(j<0)throw new Error("phase I selected rows not independent on the original columns");
  pivot(i,j);
 }
 const U=new Set();const boxes=[];
 for(;;){
  for(let i=0;i<m;i++)if(s(T[i][n+m])>0)U.add(B[i]);
  if(U.size===n)break;
  const objective=Array.from({length:n},(_,j)=>U.has(j)?z:one);
  let S=objective.slice();
  for(let j=0;j<n;j++)for(let i=0;i<m;i++)if(!fz(objective[B[i]]))S[j]=fs(S[j],T[i][j]);
  let count=0;
  for(;;){
   const j=S.findIndex(a=>s(a)>0);if(j<0)break;
   let row=-1,v=null;
   for(let i=0;i<m;i++)if(s(T[i][j])>0){
    const t=fm(T[i][n+m],fi(T[i][j])),r=v?sg(fs(t,v)):-1;
    if(r<0||r===0&&B[i]<B[row]){row=i;v=t;}
   }
   if(row<0)throw new Error("active shape cone must be bounded by evaluation at native high vertices");
   const p=S[j];pivot(row,j);
   for(let k=0;k<n;k++)S[k]=fs(S[k],fm(p,T[row][k]));
   if(++count>10000)throw new Error("affine support phase Bland cap");
  }
  const w=B.flatMap((j,i)=>!U.has(j)&&s(T[i][n+m])>0?[j]:[]);
  if(w.length)continue;
  const y=P.take.map((f,k)=>[f,fm(P.signs[k],T.reduce((a,t,i)=>fz(objective[B[i]])?a:fa(a,t[n+k]),z))]);
  const dot=(r)=>y.reduce((a,[f,c])=>fa(a,fm(c,r[f])),z);
  if(!fz(dot(target))||G.some((v,j)=>s(fs(dot(v),objective[j]))<0))throw new Error("wrong exact active-face exposing functional");
  boxes.push(y.filter(([f,c])=>!fz(c)).map(([f,c])=>[f,c.map(String)]));
  break;
 }
 return {idx:[...U].sort((a,b)=>a-b),boxes};
}
function strictCapacity(P,G,M,W){
 if(!P.yes)return {bec:P,reason:null};
 const active=exactActive(P,G),idx=active.idx;
 const H=Array.from({length:6},()=>0);
 for(const j of idx){
  const [k,u]=M[j],g=Math.min(k,5);
  for(const i of bits(W[g][0])){
   const t=stress(i,u);
   if(((W[g][2]>>i&1)?t:-t)<0n)throw new Error('wrong sign generator');
   if(t!==0n)H[g]|=1<<i;
  }
 }
 const bad=H.flatMap((u,i)=>u!==W[i][0]?[[i,W[i][0],u]]:[]);
 if(bad.length)return {reason:"forced zero native amplitude in the full cone fiber",bad,certificate:active.boxes};
 if(idx.length===G.length)return {reason:null,bec:P,M};
 const Q=SOL.conicField(idx.map(i=>G[i]),SOL.b);
 if(!Q.yes)throw new Error("wrong relative support face");
 return {reason:null,bec:Q,M:idx.map(i=>M[i])};
}

function phaseInterval(F,H,A,open,W){
 const skip=p=>open[0]&&fz(p)||open[1]&&fz(fs(p,rone));
 const Q=geometricPin(F,H,A);
 if(Q.bad)return {result:"spanReject",reason:Q.bad};
 if(Q.pin){
  if(skip(Q.pin))return {result:'spanPinAtOpenEnd',pin:Q.pin.map(String)};
  const [w,M0,G0]=buildTensor(F,[convMix(H,Q.pin)],A);
  const a0=strictCapacity(w,G0,M0,W);
  if(a0.reason)return {result:'spanPinStrictRejected',certificate:a0};
  return {result:w.yes?"spanPinFeasible":"spanPinRejected",pin:Q.pin.map(String),capacity:w.yes?null:w};
 }
 const [P,G,raw]=buildTensor(F,H,A);
 if(!P.yes)return {result:P.kind==='affine'?'endpointAffine':'endpointCapacity',certificate:P};
 const c=strictCapacity(P,raw,G,W);
 if(c.reason)return {result:'endpointStrictRejected',certificate:c};
 const p=pinQuotient(c.bec,c.M);
 if(p.bad)return {result:"quotientReject",reason:p.bad,quotientDim:p.dim};
 if(!p.pin)return {result:"openQuotient",quotientDim:p.dim};
 if(skip(p.pin))return {result:'quotientPinAtOpenEnd',pin:p.pin.map(String),quotientDim:p.dim};
 const [Q0,M1,G1]=buildTensor(F,[convMix(H,p.pin)],A);
 const a1=strictCapacity(Q0,G1,M1,W);
 if(a1.reason)return {result:'quotientPinStrictRejected',certificate:a1};
 return {result:Q0.yes?"quotientPinFeasible":"quotientPinRejected",pin:p.pin.map(String),quotientDim:p.dim,capacity:Q0.yes?null:Q0};
}
function testPin(B,v){
 const [u,i,j,N0,e,W]=v,[m,_,L0,L1,c,a,b,E]=u;
 const sig=JSON.stringify(N0),key=JSON.stringify(E);
 const corners=B.get(key).filter(([T,F,H])=>signature(T,a,b,c)===sig);
 const A=W.map(([d,z,p,n])=>signedGens(d,z,p,n));
 if(!corners.length||A.some(g=>!g.length))throw new Error("lost actual cone interval");
 return corners.map(([T,F,H,q,open])=>phaseInterval(F,H,A,open,W));
}

const flowMemo=new Map(),NATIVE_A=A.map(([pos,neg])=>R0.map(k=>BigInt(pos.includes(k)-neg.includes(k))));
const dotInt=(r,x)=>r.reduce((a,v,i)=>v?a+v*x[i]:a,0n);
function eGens(H,J,Z,sg0){
 const key=[H,J,Z,sg0].join(':');if(flowMemo.has(key))return flowMemo.get(key);
 const D=H|J,ab=E[0],rows=R.flatMap(j=>!(D>>j&1)?[NATIVE_A[j]]:[]);
 for(let w=0;w<6;w++)if(!ab.includes(w)){
  const z=Array(32).fill(0n);
  for(const i of bits(H)){
   const h=BigInt((E[i][0]===w)-(E[i][1]===w));
   if(h)for(let f=0;f<32;f++)z[f]+=h*NATIVE_A[i][f];
  }
  if(z.some(Boolean))rows.push(z);
 }
 let L=R0.flatMap(j=>Z>>>j&1?[]:[[(1<<j)>>>0,R0.map(i=>i===j?1n:0n)]]);
 function cut(L,W,eq){
  const T=new Map(),P=[],N=[];
  for(let j=0;j<L.length;j++){
   if(W[j]>0n)P.push(j);else if(W[j]<0n)N.push(j);
   if(eq?W[j]===0n:W[j]>=0n)T.set(L[j][0],L[j][1]);
  }
  for(const i of P)for(const j of N){
   const [a,p]=L[i],[b,q]=L[j],z=(a|b)>>>0;
   if(T.has(z))continue;
   let c=0;for(const [r]of L)if(!(r&~z)&&++c>2)break;
   if(c!==2)continue;
   let t=p.map((u,k)=>W[i]*q[k]-W[j]*u),h=t.reduce(gcd,0n);
   if(!h||t.some(a=>a<0n))throw new Error("bad nonnegative e/f cone");
   T.set(z,t.map(u=>u/h));
  }
  return [...T];
 }
 if(REVERSE)rows.reverse();
 for(;rows.length;){
  let q=-1,score=Infinity,T=[];
  for(let j=0;j<rows.length;j++){
   const z=L.map(([,x])=>dotInt(rows[j],x));
   const a=z.filter(v=>v>0n).length,b=z.filter(v=>v<0n).length;
   if(a*b<score){q=j;score=a*b;T=z;if(!score)break;}
  }
  rows.splice(q,1);L=cut(L,T,true);
 }
 const j=bits(J)[0],p=BigInt(alpha(j)),s=BigInt(sg0);
 for(const k of bits(J))if(k!==j&&L.some(([,x])=>BigInt(alpha(k))*stress(k,x)!==p*stress(j,x)))throw new Error("e/f true detour flow differs");
 L=cut(L,L.map(([,x])=>s*p*stress(j,x)),false);
 let can=0;for(const [m,x]of L){
  if(m&Z||R.some(j=>!(D>>j&1)&&stress(j,x)))throw new Error("native e/f balance");
  for(const j of bits(D))if(stress(j,x))can|=1<<j;
 }
 const V=can===D?L:[];
 flowMemo.set(key,V);return V;
}
function anchor(v,stat,collect=false,fixed=null){
 const options=new Map();
 const [u,_,__,NS,s,W]=v,[H,ty,L0,L1,c,a,b,E]=u;
 const q=s*NS[0][c],C=signedGens(...W[c]);
 const hit0=fixed?[null]:pop(L0)===2?bits(L0):[null],hit1=fixed?[null]:pop(L1)===2?bits(L1):[null];
 for(const p of hit0)for(const u of hit1){
  const G0=eGens(H,L1,fixed?fixed[7]:(QF[0]|(p===null?0:QF[p]))>>>0,q);
  const G1=eGens(H,L0,fixed?fixed[8]:(QF[0]|(u===null?0:QF[u]))>>>0,-q);
  if(!G0.length||!G1.length){stat.binaryCone=(stat.binaryCone??0)+1;continue;}
  const raw=C.concat(G0.map(x=>x[1]),G1.map(x=>x[1])),D=[W[c][0],H|L1,H|L0];
  const G=raw.map(x=>x.map(a=>SOL.fq([a,0n])));
  // exactActive normally verifies exposing functional against SOL.b; pass actual S0 instead.
  const RG=REVERSE?G.slice().reverse():G;
  const R=SOL.conicField(RG,SOL.native0);
  if(!R.yes){stat[R.kind]=(stat[R.kind]??0)+1;continue;}
  const act=exactActive(R,RG,SOL.native0);
  if(REVERSE)act.idx=act.idx.map(i=>G.length-1-i).sort((a,b)=>a-b);
  const begin=[0,C.length,C.length+G0.length,raw.length],K=act.idx.map(x=>[x,raw[x]]);
  let good=true;
  for(let g=0;g<3;g++){
   if(bits(D[g]).some(j=>!K.some(([i,u])=>i>=begin[g]&&i<begin[g+1]&&stress(j,u)!==0n))){good=false;break;}
  }
  if(good){
   stat.feasible=(stat.feasible??0)+1;
   if(!collect)return true;
   const picks=act.idx.filter(i=>i<C.length);
   options.set(picks.join(','),picks);
  }else stat.strict=(stat.strict??0)+1;
 }
 return collect?[...options.values()]:false;
}

function variants(B,v,stat,depth=0){
 const [u,i,j,N0,ee,W]=v,[m,_ty,L0,L1,c,a,b,E]=u;
 const sig=JSON.stringify(N0),key=JSON.stringify(E);
 const corners=B.get(key).filter(([T,F,H])=>signature(T,a,b,c)===sig);
 const A=W.map(([d,z,p,n])=>signedGens(d,z,p,n));
 if(!corners.length||A.some(g=>!g.length))throw new Error("lost input cone interval");
 const opts=anchor(v,stat.anchor,true),R=[],cert=[];
 for(const sc of opts){
  const A1=A.slice();A1[c]=sc.map(i=>A[c][i]);
  for(const [T,F,H,q,open] of corners){
   const result=next(F,H,A1,open,W,depth,stat.phase,[]);R.push(...result.live.map(r=>[sc,r,q]));
   if(!result.live.length&&cert.length<4)cert.push(...result.cert.slice(0,4-cert.length));
  }
 }
 return {R,cert};
}
function next(F,H,A,open,W,depth,st,address){
 const r=phaseInterval(F,H,A,open,W),p=r.result;
 st[p]=(st[p]??0)+1;
 if(!["openQuotient","spanPinFeasible","quotientPinFeasible"].includes(p))return {live:[],cert:[address,r]};
 if(p!=="openQuotient"||!depth)return {live:[[address,p,r.pin??null]],cert:[]};
 const mid=convMix(H,[1n,0n,2n]);
 const M=mid.map(h=>h.map(u=>{if(u%2n!==0n) return u;return u;}));
 // All pairs must use common midpoint scaling. convMix(1/2) returns H0+H1.
 const L=next(F,[H[0],M],A,[open[0],false],W,depth-1,st,[...address,0]);
 const R=next(F,[M,H[1]],A,[false,open[1]],W,depth-1,st,[...address,1]);
 return {live:L.live.concat(R.live),cert:L.cert.concat(R.cert)};
}

function galeBalancedStress(F,h,[a,b,c],L0,L1,ee,d=1n){
 const B=F.slice(0,4),p=determinant(B),F0=F.concat([h]);
 const G=[...B.map((u,i)=>[4,5].map(j=>N1(determinant(B.map((v,k)=>k===i?F0[j]:v))))),[p,Z],[Z,p.map(x=>x*d)]];
 const T=G.map(([a,b])=>G.map(([c,d])=>sub(mul(a,d),mul(b,c))));
 const J=bits(L0|L1|1);
 return std.flatMap(k=>J.map(j=>{
  const [r,s,t]=L0>>j&1?[a,b,c]:L1>>j&1?[b,c,a]:[c,a,b];
  const u=mul(T[s][t],T[r][k]),q=-ee*alpha(j);
  return q>0?u:N1(u);
 }));
}
function jointBernsteinAtoms(F,H,u,ee){
 const [m,ty,L0,L1,c,a,b,E]=u,Y=[a,b,c],BZ=H.map(h=>galeBalancedStress(F,h,Y,L0,L1,ee));
 const BV=galeBalancedStress(F,convMix(H,[1n,0n,2n]),Y,L0,L1,ee,2n);
 // h_l+h_u doubles the second coordinate of each Gale row compared with h(mid);
 // each quadratic product has been multiplied by four, so BV=G(0)+2G_01+G(1).
 const BM=BV.map((v,i)=>sub(v,add(BZ[0][i],BZ[1][i])));
 return [BZ[0],BM,BZ[1]].filter(W=>W.some(nz));
}
function physicalBernstein(F,H,A,u,ee,W,st){
 const [m,ty,L0,L1,c,a,b,E]=u,J=bits(L0|L1|1),m0=SOL.b.length;
 const X=jointBernsteinAtoms(F,H,u,ee),n=6*J.length;
 if(!X.length||X.some(v=>v.length!==n))throw new Error("wrong stress atom length");
 for(const q of X)for(let i=0;i<6;i++)for(let k=0;k<J.length;k++){
  const j=J[k],z=sign(q[i*J.length+k]),expect=W[i][2]>>j&1?1:W[i][3]>>j&1?-1:0;
  if(z&&z!==expect)throw new Error("wrong Bernstein sign '"+z+"' expected '"+expect+"'");
 }
 const rhs=SOL.b.concat(Array(n).fill(rzero)),G=[];
 for(let k=0;k<7;k++){
  const Q=k<5?F[k]:H[k-5],i=Math.min(k,5),P=A[i];
  for(const v of P){
   const q=v.flatMap(w=>Q.map(([a,b])=>SOL.fq([w*a,w*b])));
   q.push(...std.flatMap(h=>J.map(j=>h===i?SOL.fq([stress(j,v),0n]):rzero)));
   G.push(q);
  }
 }
 for(const Q of X)G.push(Array(m0).fill(rzero).concat(Q.map(w=>SOL.fq(N1(w)))));
 const q=SOL.conicField(REVERSE?G.slice().reverse():G,rhs),r=q.yes?"yes":q.kind;
 st[r]=(st[r]??0)+1;
 return r;
}
function coflowBernstein(B,v,st){
 const [u,i,j,N0,ee,W]=v,[m,_ty,L0,L1,c,a,b,E]=u;
 const sig=JSON.stringify(N0),key=JSON.stringify(E);
 const corners=B.get(key).filter(([T,F,H])=>signature(T,a,b,c)===sig);
 const A=W.map(([d,z,p,n])=>signedGens(d,z,p,n));
 if(!corners.length||A.some(g=>!g.length))throw new Error("lost input cone interval");
 const opts=anchor(v,st.anchor,true),P=[];
 for(const sc of opts){
  const A1=A.slice();A1[c]=sc.map(i=>A[c][i]);
  for(const [T,F,H,q,open] of corners)if(physicalBernstein(F,H,A1,u,ee,W,st.Bernstein)==="yes")P.push([sc,q]);
 }
 return P;
}
const rawAll=Array.from({length:11},(_,i)=>i);
function literalLow(l,a,d,e,o){
 const J=bits(l),K=[a,d,e,o],C0=C(K,3);
 return (J.length===1?C0.map(P=>[P]):C0.flatMap(S=>C0.filter(T=>T!==S).map(T=>[S,T]))).map(L=>L.map((x,j)=>[J[j],x.reduce((z,i)=>z|1<<i,0)]));
}
const strictMemo=new Map();
function coneSupportFull(D,Z,P,N){
 const key=[D,Z,P,N].join(',');if(strictMemo.has(key))return strictMemo.get(key);
 const T=signedGens(D,Z,P,N);
 const M=T.reduce((y,u)=>u.reduce((z,x,i)=>x?(z|1<<i)>>>0:z,y),0);
 strictMemo.set(key,M);return M;
}
function literalLowPacking(v,st){
 const [u,i,j,N0,ee,W]=v,[H,ty,L0,L1,c,a,b,E]=u,DD=H|L0|L1|1;
 const V=literalLow(L0,a,6,7,9),X=literalLow(L1,b,6,8,10),G0=[1<<c|1<<7|1<<8],
       DM=W.map(w=>w[0]).concat(DD^(L0|L1),DD^(L0|1),DD^(L1|1),DD^L0,DD^L1);
 const kernels=[63,(1<<a)|(1<<6)|(1<<7)|(1<<9),(1<<b)|(1<<6)|(1<<8)|(1<<10),G0[0]];
 const cohits=C(rawAll,3).flatMap(T=>{
  const S=T.reduce((z,k)=>z|1<<k,0);
  return kernels.some(g=>pop(S&g)===2)?[]:[S];
 });
 const ok=S=>pop(S)>=4||cohits.includes(S);
 const T=[];
 for(const LL of REVERSE?V.slice().reverse():V)for(const RR of REVERSE?X.slice().reverse():X){
  const Z=W.map(w=>w[1]).concat(Array(5).fill(0));
  for(const [j,S]of LL.concat(RR,[[0,G0[0]]]))for(const i of rawAll)if(S>>i&1)Z[i]=(Z[i]|QF[j])>>>0;
  st.tested=(st.tested??0)+1;
  let good=true;
  for(const [j,S]of LL.concat(RR,[[0,G0[0]]])){
   let F=0;
   for(const k of rawAll)if(S>>k&1){
    const [d,_,p,n]=k<6?W[k]:[DM[k],Z[k],0,0];
    const q=k<6?coneSupportFull(d,Z[k],p,n):supports(d,Z[k],REVERSE);
    if(!q){good=false;break;}
    F=(F|q)>>>0;
   }
   if(!good||F!==((~QF[j])>>>0)){good=false;break;}
  }
  if(!good){st.low=(st.low??0)+1;continue;}
  for(const j of R)if(!(DD>>j&1)){
   let uf=0,cor=0;
   for(const k of rawAll){
    const [d,_,p,n]=k<6?W[k]:[DM[k],Z[k],0,0],z=(Z[k]|QF[j])>>>0;
    const q=k<6?coneSupportFull(d,z,p,n):supports(d,z,REVERSE);
    if(!q)continue;
    uf=(uf|q)>>>0;cor|=1<<k;
   }
   if(uf!==((~QF[j])>>>0)||!ok(cor)){good=false;break;}
  }
  if(!good){st.balanced=(st.balanced??0)+1;continue;}
  T.push([LL,RR,Z]);
 }
 return T;
}

function literalLowFullNumeric(B,v,ex,st){
 const [LL,RR,Z]=ex;
 const [u,i,j,N0,ee,W]=v,[m,_ty,L0,L1,c,a,b,E]=u;
 const sig=JSON.stringify(N0),key=JSON.stringify(E);
 const corners=B.get(key).filter(([T,F,H])=>signature(T,a,b,c)===sig);
 const W1=W.map(([d,_z,p,n],i)=>[d,Z[i],p,n]),x=[u,i,j,N0,ee,W1];
 const A=W1.map(z=>signedGens(...z));
 if(A.some(G=>!G.length))throw new Error("low-complete high cone returned inconsistent");
 const opts=anchor(x,st.anchor,true,Z),P=[],fails=[];
 for(const sc of opts){
  const A1=A.slice();A1[c]=sc.map(i=>A[c][i]);
  for(const [T,F,H,q,open]of corners){
   const r=phaseInterval(F,H,A1,open,W1);
   st.phase[r.result]=(st.phase[r.result]??0)+1;
   if(["openQuotient","spanPinFeasible","quotientPinFeasible"].includes(r.result)){
    if(physicalBernstein(F,H,A1,u,ee,W1,st.Bernstein)==="yes")P.push([q,sc,r.result,r.pin??null]);
   }else fails.push(r);
  }
 }
 return {P,fails};
}

function allLowCapacity(B,v,ex,st){
 const [LL,RR,Z]=ex,[u,i,j,N0,ee,W]=v,[m,_ty,L0,L1,c,a,b,E]=u;
 const sig=JSON.stringify(N0),key=JSON.stringify(E),DD=m|L0|L1|1;
 const corners=B.get(key).filter(([T,F,H])=>signature(T,a,b,c)===sig);
 const W1=W.map(([d,z,p,n],i)=>[d,Z[i],p,n]);
 const D=W1.map(w=>w[0]).concat(DD^(L0|L1),m|L1,m|L0,DD^L0,DD^L1);
 const q=ee*N0[0][c];
 const A0=W1.map(w=>signedGens(...w));
 for(const k of [6,7,8,9,10]){
  const p=D[k],Z0=Z[k];
  if(k===7||k===8){
   A0.push(eGens(m,k===7?L1:L0,Z0,k===7?q:-q).map(a=>a[1]));
  }else{
   if(!G0.has(p))G0.set(p,cone(p,REVERSE));
   A0.push(G0.get(p).filter(x=>!(x[0]&Z0)).map(x=>x[4]));
  }
 }
 let P=[],log=[];
 for(const [T,F,H,h,open]of corners){
  let R=A0.map(x=>x.slice()),d=false,r=0;
  const rej=(k,z)=>{st[k]=(st[k]??0)+1;d=true;log.push([h.slice(0,7),k,z??null]);};
  if(R.some(g=>!g.length)){rej("emptyCone");continue;}
  for(;;){
   let changed=false;r++;
   const pick=(g,h)=>{if(h.length<R[g].length){R[g]=h;changed=true;}};
   const rows=LL.concat(RR,[[0,(1<<c)|(1<<7)|(1<<8)]]);
   for(const [j,S]of rows){
    const mapping=[],G=[],b=SOL.native(j);
    for(const k of rawAll)if(S>>k&1)for(let a=0;a<R[k].length;a++){
     mapping.push([k,a]);G.push(R[k][a].map(x=>SOL.fq([x,0n])));
    }
    const p=SOL.conicField(G,b);
    if(!p.yes){rej("low"+p.kind,[j,p]);break;}
    const ac=exactActive(p,G,b).idx, keep=new Set(ac.map(i=>mapping[i].join(':')));
    for(const k of rawAll)if(S>>k&1)pick(k,R[k].filter((_,j)=>keep.has([k,j].join(':'))));
    if(R.some((g,k)=>bits(D[k]).some(j=>!g.some(v=>stress(j,v)!==0n)))){rej("lowStrict",j);break;}
   }
   if(d)break;
   const [p,L,G]=buildTensor(F,H,R.slice(0,6));
   if(!p.yes){rej("high"+p.kind,p);break;}
   const ac=exactActive(p,G).idx, may=Array.from({length:6},()=>new Set());
   for(const j of ac){const [k,x]=L[j];may[Math.min(k,5)].add(x.join(','));}
   for(let k=0;k<6;k++)pick(k,R[k].filter(x=>may[k].has(x.join(','))));
   if(R.some((g,k)=>bits(D[k]).some(j=>!g.some(v=>stress(j,v)!==0n)))){rej("highStrict");break;}
   if(!changed)break;
   if(r>100)throw new Error("finite atom reduction exceeded cap");
  }
  if(d)continue;
  const x=phaseInterval(F,H,R.slice(0,6),open,W1);
  st[x.result]=(st[x.result]??0)+1;
  if(!["openQuotient","spanPinFeasible","quotientPinFeasible"].includes(x.result)){log.push([h.slice(0,7),x.result,x]);continue;}
  if(physicalBernstein(F,H,R.slice(0,6),u,ee,W1,st)==="yes")P.push([h,r,R]);
 }
 return {P,log};
}


function balancedSharedOutsiders(v,ex,result,st){
 const [LL,RR,Z0]=ex,[u,i0,j0,N0,ee,W]=v,[m,_ty,L0,L1,c,a,b,E]=u,DD=m|L0|L1|1;
 const D=W.map(w=>w[0]).concat(DD^(L0|L1),m|L1,m|L0,DD^L0,DD^L1);
 const out=[];
 const R0=REVERSE?R.slice().reverse():R,stOut=REVERSE?LL.concat(RR).reverse():LL.concat(RR);
 for(const [q,r,A]of result.P){
  const M=R.map(j=>A.map((G,k)=>G.filter(v=>v.every((t,f)=>!t||!(QF[j]>>>f&1))))).map(G=>G.map((U,k)=>U.length>0&&bits(D[k]).every(j=>U.some(v=>stress(j,v)!==0n))));
  const F=q[1].map(f=>plane(f,q[0]));
  function compare(j,j0,g){
   const X=F.map(f=>dot(f,[...q0[j],O1])),Y=F.map(f=>dot(f,[...q0[j0],O1])),C=M[j];
   const pure=X.flatMap((x,i)=>sign(x)<0||nz(x)&&!C[i]?[i]:[]);
   if(!pure.length)return null;
   const get=()=>({anchor:j0,j,eligibility:C.flatMap((v,i)=>v?[i]:[]),excludePure:pure.map(i=>[i,X[i].map(String)]),visible:X.map(x=>x.map(String)),anchorVis:Y.map(x=>x.map(String))});
   const outside=rawAll.filter(i=>i>=6&&C[i]);
   if(outside.some(i=>!(g>>i&1)))return null;
   if(outside.length<2)return {...get(),reason:"only one possible exterior, high stress cannot balance"};
   let low=rzero,high=null;
   const setlo=t=>{if(sg(fs(t,low))>0)low=t;};
   const sethi=t=>{if(!high||sg(fs(t,high))<0)high=t;};
   for(let i=0;i<5;i++)if(!(g>>i&1)){
    const a=sign(X[i]),b=sign(Y[i]),eq=!C[i];
    if(!a){if(eq?b!==0:b>0)return {...get(),reason:"zero equality or inequality",contradiction:[i,X[i].map(String),Y[i].map(String),eq]};continue;}
    const t=inv(Y[i],X[i]);
    if(eq||a>0)setlo(t);if(eq||a<0)sethi(t);
   }
   if(high&&(sg(high)<=0||sg(fs(high,low))<0))return {...get(),reason:"visible affine coefficient intervals disjoint",low:low.map(String),high:high.map(String)};
   return null;
  }
  let trace=null;
  for(const [j0,g]of stOut){
   if(pop(g&63)!==1||pop(g>>6)!==2)continue;
   for(const j of R0)if(!(DD>>j&1)){
    const z=compare(j,j0,g);if(z){trace=z;break;}
   }
   if(trace)break;
  }
  if(!trace)return null;
  out.push(trace);
 }
 return out;
}
