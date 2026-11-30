function g6SixAngle(r,X,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),L=bits(r.m),{D,Z,T,mode,special,groups,owner}=r,ix=L.map(e=>T.indexOf(e)),
   role=ix.map(i=>owner[i]),Plane=I.map(i=>Math.max(0,i-1)),
   ep=e=>[Number(e>=3),2+e%3],E=groups.map(t=>[...new Set(t.flatMap(ep))]),
   gp=I.map(f=>groups.findIndex(a=>a.includes(f))),
   hv=I.map(g=>owner[g===0?0:g+1]),rho=I.map(f=>hv[gp[f]]);
 if(owner[0]!==owner[1])throw Error('one actual exceptional raw root');
 const both=mode.every(Boolean),
   w=both?I.map(()=>1):I.map(f=>special.includes(f)&&f!==special[mode.find(k=>k)-1]?-1:1);
 const live=X.high,H=r.H.filter(([j])=>live.includes(j)),S6=r.sig,
  F=repeatFlowGate(L,role),d0=KflowBasis(L)[0].length,
  pairs=C(I,2).filter(([i,j])=>role[i]!==role[j]);
 if(F.status!=='exact'&&F.status!=='higherCycleDim')return {kind:'coflow',words:[]};
 const key=[rho.join(),w.join()].join(';');
 let AT=G6AtlasGeom.get(key);
 if(!AT){
  AT=G6AtlasOrd.filter(({d,t,V})=>V.some(v=>{
   return [0,1,2].every(j=>{
    const a=rho[j],b=rho[j+3],u=d[a][b];
    if(a!==b)return v[a]===-w[j+3]*u&&v[b]===-w[j]*u;
    if(v[a])return false;
    return w[j]===w[j+3]||d.every((x,i)=>v[i]===w[j]*x[a]);
   });
  }));
  G6AtlasGeom.set(key,AT);
 }
 const G=D.map((m,i)=>{
  let q=G0.get(m);
  if(!q){q=cone(m,rev);G0.set(m,q);}
  q=q.filter(x=>!(x[0]&Z[i]));
  return T.map(e=>q.reduce((a,b)=>a|(b[2]>>e&1?1:0)|(b[3]>>e&1?2:0),0));
 });
 const PD=I.map((_,r)=>T.reduce((s,e,j)=>s|(D[r]>>e&1?1<<j:0),0)),
   gsig=(u,e,a)=>A[e][a>0?0:1].some(f=>u>>>f&1),M=new Map(),W=new Map();
 function matching(t){
  if(M.has(t))return M.get(t);
  const N=new Map();
  function find(j,S){
   for(const q of H[j][1])if(t>>q&1&&!S.has(q)){
    S.add(q);if(!N.has(q)||find(N.get(q),S)){N.set(q,j);return true;}
   }
   return false;
  }
  const y=H.some((_,i)=>find(i,new Set())&&N.size>=5);
  M.set(t,y);return y;
 }
 for(const {d,t}of rev?AT.slice().reverse():AT){
  if(!matching(t))continue;
  const ext=I.map((_,e)=>J.map(i=>{
   if(E[Plane[e]].includes(i))return 0;
   const B=I.filter(f=>ep(f).includes(i)&&ep(f).some(y=>E[Plane[e]].includes(y))).map(f=>-w[f]*d[owner[e]][rho[f]]);
   if(!B.length||!B[0]||B.some(y=>y!==B[0]))return 2;
   return B[0];
  }));
  if(ext.some(x=>x.includes(2)))continue;
  const B=I.map(e=>[-1,1].filter(b=>{
   if(I.some(i=>i!==owner[e]&&!(G[i][e]&(b*d[owner[e]][i]>0?1:2))))return false;
   return J.every(i=>!ext[e][i]||gsig(X.P[i],T[e],b*ext[e][i]));
  }));
  if(B.some(x=>!x.length))continue;
  for(const b of B.reduce((x,y)=>x.flatMap(a=>y.map(z=>a.concat(z))),[[]])){
   if(!S6.includes(b[0]*b[1]))continue;
   const q=pairs.map(([i,j])=>b[ix[i]]*b[ix[j]]*d[role[i]][role[j]]);
   if(F.status==='exact'&&!F.words.has(q.join()))continue;
   if(F.status==='higherCycleDim'&&!g6WedgeSignNecessary(L,role,q))continue;
   const H=I.map(i=>I.reduce((s,e)=>s|(b[e]*d[owner[e]][i]>0?1<<e:0),0)),
    P=H.map(x=>T.reduce((s,e,j)=>s|(x>>j&1?1<<e:0),0));
   if(D.some((x,i)=>!strictGS(x,Z[i],P[i])))continue;
   const qH=H.reduce((s,x,i)=>s+x*2**(6*i),0),
    qE=ext.reduce((s,L,e)=>s+L.reduce((s,x,i)=>s+(x*b[e]>0?2**(5*e+i):0),0),0),
    key=[t,qH,qE].join();
   if(!W.has(key))W.set(key,[t,qH,qE]);
  }
 }
 return {kind:W.size?'open':'geometry',words:[...W.values()],flow:d0,types:AT.length};
}
const G6AtlasOrd=atlasG6Ghost(6),G6AtlasGeom=new Map(),G6HighSpace=new Map();
function g6WedgeSignNecessary(L,P,sg){
 const key=[L.join(),P.join(),sg.join()].join(';');if(G6HighSpace.has(key))return G6HighSpace.get(key);
 const I=[0,1,2,3,4,5],Q=C(I,2),S=KflowBasis(L),d=S[0].length,J=Array.from({length:d},(_,i)=>i),H=C(J,2),G=[],Z=[];
 let ptr=0;
 for(const [i,j]of Q){
  const c=H.map(([a,b])=>S[i][a]*S[j][b]-S[i][b]*S[j][a]);
  if(P[i]===P[j]){G.push(c);Z.push(false);}
  else{G.push(c.map(v=>v*sg[ptr]));Z.push(true);ptr++;}
 }
 const V=H.flatMap((_,i)=>[-1,1].map(s=>G.map(a=>[BigInt(s*a[i]),0n,1n])));
 for(let i=0;i<G.length;i++)if(Z[i])V.push(G.map((_,j)=>i===j?rminus:rzero));
 const Q0=SOL.conicField(V,Z.map(x=>x?rone:rzero)).yes;
 if(G6HighSpace.size>16000)G6HighSpace.clear();
 G6HighSpace.set(key,Q0);return Q0;
}
