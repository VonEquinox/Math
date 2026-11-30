
const PNU=Array.from({length:11},(_,i)=>i),mPNU=x=>x.reduce((s,i)=>s|1<<i,0),
PNU_Geo=new Map(),PNU_Mom=new Map(),PNU_Anchor=E[0]; let PNU_AFF={};
function pnuField(m){
 if(PNU_Geo.has(m))return PNU_Geo.get(m);
 const V=nativeCycle(m),I=V.slice(0,3),U=I.map(j=>q0[j]),D=U.map(x=>diff(x,U[0]));
 const [i,j]=C([0,1,2],2).find(([i,j])=>nz(sub(mul(D[1][i],D[2][j]),mul(D[1][j],D[2][i]))));
 const z=(d,v)=>sub(mul(d[i],v[j]),mul(d[j],v[i]));
 const Ed=V.map((a,k)=>{
  const b=V[(k+1)%V.length],c=V[(k+2)%V.length],x=q0[a],d=diff(q0[b],x);
  const w=I.map(p=>z(d,diff(q0[p],x))),r=sign(z(d,diff(q0[c],x)));
  if(!r)throw Error("native edge collinear");
  return [(1<<a)|(1<<b),r>0?w:w.map(N1)];
 });
 const Y=I.map(j=>SOL.native(j)),b=R0.flatMap(f=>Y.map(x=>x[f]));
 const out={Ed,b,I,V,m};PNU_Geo.set(m,out);return out;
}
function pnuChart(m,keep,S){
 const P=pnuField(m),zero=keep.map(i=>S.reduce((s,[j,n])=>m>>j&1&&!(n>>i&1)?s|(1<<j):s,0));
 const G=zero.map(m=>P.Ed.filter(([e])=>!(m&~e)));
 if(G.some(g=>!g.length))throw Error("old source form may not expose plane edge signs");
 const K=G.filter(u=>u.length===1).map(x=>x[0][1]);
 if(C(K,3).some(g=>!nz(determinant(g))))return null;
 return {P,G,keep};
}
function pnuMoment(D,Z,M,rev){
 const key=[D,Z,...M,...M.flatMap(m=>PNU_AFF[m]??[])].join(',');if(PNU_Mom.has(key))return PNU_Mom.get(key);
 if(!G0.has(D))G0.set(D,cone(D,rev));
 let W=G0.get(D).filter(x=>!(x[0]&Z)).map(x=>[x[0],x[4]]);
 for(const m of rev?M.slice().reverse():M)for(const S of (PNU_AFF[m]??[])){
  const E0=bits(m&D).map(i=>[i,BigInt(Number((S>>E[i][0])&1)-Number((S>>E[i][1])&1))]).filter(x=>x[1]!==0n);
  if(!E0.length)continue;
  const a=W.map(([m,v])=>E0.reduce((s,[i,k])=>s+k*stress(i,v),0n)),P=[],N=[],R=new Map();
  W.forEach(([z,v],i)=>{if(a[i]>0n)P.push(i);else if(a[i]<0n)N.push(i);else R.set(z,v);});
  for(const i of P)for(const j of N){
   const [u,x]=W[i],[v,y]=W[j],f=(u|v)>>>0;if(R.has(f))continue;
   let c=0;for(const [m]of W)if(!(m&~f)&&++c>2)break;
   if(c!==2)continue;
   const z=x.map((q,h)=>a[i]*y[h]-a[j]*q),g=z.reduce(gcd,0n);
   if(!g||z.some(t=>t<0n))throw Error("bad exact individual K6 flow");
   R.set(f,z.map(v=>v/g));
  }
  W=[...R];
 }
 const V=W.map(x=>x[1]);PNU_Mom.set(key,V);return V;
}
function pnuOne(A,B,M,Z,D,S,La,Lb,Lgroup,stat,rev){
 const P=[[A,La],[B,Lb]].filter(([m])=>pop(m)>=3).map(([m,L])=>pnuChart(m,L,S));
 if(P.some(p=>!p)){stat.dep++;return null;}
 const W=PNU.map(i=>pnuMoment(D[i],Z[i],M,rev)),strict=()=>W.every((g,i)=>bits(D[i]).every(j=>g.some(x=>stress(j,x)!==0n)));
 const reject=(k,p)=>{stat[k]=(stat[k]??0)+1;if(!stat.example[k])stat.example[k]=p??null;return null;};
 if(!strict())return reject("empty");
 const high=P.reduce((m,x)=>m|x.P.m,0),Y=S.filter(([j])=>!(high>>j&1));
 let i=0;
 for(;;){
  let change=false;i++;
  const trim=(J,T)=>{
   for(const k of J){const A=W[k].filter(x=>T.has(k)&&T.get(k).has(x.join(',')));
    if(A.length<W[k].length){W[k]=A;change=true;}
   }
  };
  for(const [j,m]of rev?Y.slice().reverse():Y){
   const J=PNU.filter(i=>m>>i&1),G=[],L=[],rhs=SOL.native(j);
   for(const i of J)for(const x of W[i]){G.push(x.map(u=>SOL.fq([u,0n])));L.push([i,x]);}
   if(rev){G.reverse();L.reverse();}
   const t=SOL.conicField(G,rhs);
   if(!t.yes)return reject("low"+t.kind,[j,t]);
   const T=new Map();
   for(const i of exactActive(t,G,rhs).idx){const [k,v]=L[i];if(!T.has(k))T.set(k,new Set());T.get(k).add(v.join(','));}
   trim(J,T);
   if(!strict())return reject("lowStrict",j);
  }
  for(const Q of rev?P.slice().reverse():P){
   const {P:B,G,keep}=Q,V=[],L=[];
   for(let i=0;i<keep.length;i++)for(const [m,h]of G[i])for(const x of W[keep[i]]){
    V.push(x.flatMap(u=>h.map(([a,b])=>SOL.fq([a*u,b*u]))));L.push([keep[i],x,m]);
   }
   if(rev){V.reverse();L.reverse();}
   const t=SOL.conicField(V,B.b);
   if(!t.yes)return reject("high"+t.kind,[B.m,t]);
   const T=new Map(),maybe=PNU.map(()=>0);
   for(const i of exactActive(t,V,B.b).idx){const [k,x,m]=L[i];if(!T.has(k))T.set(k,new Set());T.get(k).add(x.join(','));maybe[k]|=B.m^m;}
   trim(keep,T);if(!strict())return reject("highStrict",B.m);
   if(S.some(([j,m])=>B.m>>j&1&&keep.some(k=>m>>k&1&&!(maybe[k]>>j&1))))return reject("highHeight",B.m);
  }
  if(!change)break;if(i>200)throw Error("exact active atoms failed finite termination");
 }
 const DD=S.reduce((m,[j])=>m|1<<j,0);
 for(const j of R)if(!(DD>>j&1)){
  const G=W.map(p=>p.filter(x=>x.every((u,i)=>!u||!(QF[j]>>>i&1))));
  const K=PNU.filter(i=>G[i].length&&bits(D[i]).every(j=>G[i].some(x=>stress(j,x)!==0n)));
  const B=C(K,3).concat(C(K,4)).filter(V=>!Lgroup.some(m=>V.filter(i=>!(m>>i&1)).length===1));
  const O=G.map(g=>g.reduce((m,x)=>x.reduce((s,u,i)=>u?(s|1<<i)>>>0:s,m),0));
  if(!B.some(L=>L.reduce((s,k)=>(s|O[k])>>>0,0)===((~QF[j])>>>0)))return reject("native",j);
 }
 return {rays:W.map(x=>x.length),passes:i};
}
function pnuRun(G,mode,rev){
 const P=rev?G.slice().reverse():G,L=[],stat={dep:0,example:{}};
 for(const v of P){
  let args;
  if(mode===53){
   const [a,b,t,tag,S,Z,D,La,Lb]=v;
   args=[a,b,[a,b,1,2],Z,D,S,La,Lb,[0,1,2,3].map(g=>mPNU(PNU.filter(i=>tag[i]>>g&1)))];
  }else{
   const [a,b,l,Z,D,S]=v,sets=[[0,1,2,6,7],[0,3,4,8,9],[1,3,5,10],[2,4,5]];
   args=[a,b,[a,b,l,1],Z,D,S,sets[0],sets[1],sets.map(mPNU)];
  }
  const r=pnuOne(...args,stat,rev);
  if(r)L.push([v,r]);
  if(G0.size>950){G0.clear();S0.clear();PNU_Mom.clear();}
 }
 return {out:{tested:G.length,left:L.length,stat},L};
}



function highQ5Ratio(m,K,S,root,a,b){
 const F=pnuChart(m,K,S);
 if(!F||F.G.some(x=>x.length!==1))return null;
 const Z=F.G.map(x=>x[0][1]),lookup=i=>K.indexOf(i);
 const B=(i,j)=>{
  i=lookup(i);j=lookup(j);
  if(i<0||j<0||i===j)return [0n,0n];
  const k=determinant(Z.filter((_,r)=>r!==i&&r!==j));
  return ((i+j)%2?1:-1)*(i<j?1:-1)>0?k:N1(k);
 };
 return [mul(B(root,b),B(a,0)),mul(B(b,0),B(root,a))];
}
function q5ExactRawAnchor(A,B,S,La,Lb){
 const U=RO.map(m=>Array.from({length:11},(_,i)=>i).filter(i=>m>>i&1));
 const hi=(c,L)=>c.find(i=>i>0&&L.includes(i));
 const a=highQ5Ratio(A,La,S,hi(U[2],La),hi(U[0],La),hi(U[1],La)),
  b=highQ5Ratio(B,Lb,S,hi(U[2],Lb),hi(U[0],Lb),hi(U[1],Lb));
 if(!a||!b||[...a,...b].some(c=>!nz(c)))return false;
 const e=(RO[0]&RO[1]&1536)!==0,dl=sub(mul(a[0],b[1]),mul(a[1],b[0]));
 return e?!nz(dl):nz(dl);
}
function pnuT55(W,rev=false){
 const tested=W.length,left=[],stat={dep:0,example:{}};
 for(const [A,B,lo,Z,D,S,La,Lb,M]of rev?W.slice().reverse():W){
  if(pop(A)===5&&pop(B)===5&&!q5ExactRawAnchor(A,B,S,La,Lb)){stat.anchorRatio=(stat.anchorRatio??0)+1;continue;}
  const F=[],edges=lo.slice(0,2).map(j=>E[j]);
  for(let i=0;i<6;i++)if(!F.some(m=>m>>i&1)){
   let m=1<<i;
   for(let k=0;k<2;k++)for(const [a,b]of edges)if((m>>a&1)||(m>>b&1))m|=1<<a|1<<b;
   F.push(m);
  }
  const Z=Array.from({length:6},(_,i)=>1<<i);
  PNU_AFF={[A]:apr(lo)&&(RO[0]&RO[1]&H55Mask[1])?Z:F,[B]:apr(lo)&&(RO[0]&RO[1]&H55Mask[0])?Z:F};
  const W=pnuOne(A,B,[A,B],Z,D,S,La,Lb,M,stat,rev);
  if(W)left.push({A,B,lo,Z,D,S,La,Lb,M,W});
  if(G0.size>3500){G0.clear();S0.clear();PNU_Mom.clear();}
 }
 return {tested,left,stat};
}