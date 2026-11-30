function q6SixHigh(r,native,angle,rev){
 const J=[0,1,2,3,4,5],Q=C(J,3),T=r.T,cb=new Map(),out=new Map(),
  B={tests:0,rank:0,empty:0,ratio:0,cover:0,numSign:0,markFaces:0,duplicates:0},I=J.slice(0,5);
 const abs=x=>x<0n?-x:x,cmp=(x,y)=>{if(!x[0]||!y[0])return x[0]?-1:y[0]?1:0;const c=x[1]*y[0]-y[1]*x[0];return c>0n?1:c<0n?-1:0;};
 function ranges(V){
  let lo=null,hi=null;
  for(const x of V){
   const p=[abs(stress(T[0],x)),abs(stress(T[1],x))];
   if(!p[0]&&!p[1])continue;
   if(!lo||cmp(p,lo)<0)lo=p;
   if(!hi||cmp(p,hi)>0)hi=p;
  }
  return lo?[lo,hi]:null;
 }
 function intersect(X){
  let lo=[1n,0n],hi=[0n,1n];
  for(const p of X)if(p){if(cmp(lo,p[0])<0)lo=p[0];if(cmp(hi,p[1])>0)hi=p[1];}
  return !lo[0]||!hi[1]||cmp(lo,hi)>0?null:[lo,hi];
 }
 const rawCells=(i,z,p)=>{
  const k=[i,z,p].join();
  if(cb.has(k))return cb.get(k);
  const R=signedGens(r.D[i],z,p,r.D[i]^p),o=R.reduce((s,v)=>v.reduce((t,x,k)=>x?(t|1<<k)>>>0:t,s),0),
    rg=r.D[i]>>T[0]&1?ranges(R):null;
  const x={o,rg};cb.set(k,x);return x;
 };
 function face(W){
  if(W.length<4)return true;
  const L=W.slice().sort((a,b)=>a[0]-b[0]),F=g6FaceConstraints(L.map(([j,k])=>j));
  if(!F)return true;
  const m=(1<<L.length)-1;
  return J.every(i=>{const z=L.reduce((s,[j,k],r)=>Q[k].includes(i)?s:s|1<<r,0);return z!==m&&F.has(z);});
 }
 class Cap extends Error{}
 let capped=false;
 try{
 for(const [t,h,e,Z,W,_r]of rev?native.pack.slice().reverse():native.pack){
  const P=J.map(i=>{
   const w=Math.floor(h/2**(6*i))%64;
   return T.reduce((s,j,k)=>w>>k&1?s|1<<j:s,0);
  });
  B.numSign++;
  const C0=Q.map((_,i)=>W.filter(([j,w])=>w.includes(i)).map(([j])=>j)),
   ex=I.map(i=>(angle.P[i]&~Z[6+i])>>>0),req=J.map(()=>0);
  for(const i of J)if(i>=2||r.mode[i]){
   const k=r.owner[i],u=r.E[i].reduce((s,i)=>s|ex[i],0);
   req[k]=(req[k]|(~QF[T[i]]&~u))>>>0;
  }
  const base=J.map(i=>rawCells(i,Z[i],P[i]));
  if(base.some((x,i)=>!x.o||(req[i]&~x.o))){B.empty++;continue;}
  if(!intersect(base.map(x=>x.rg))){B.ratio++;continue;}
  function choose(S,t,C,Z1,V,U){
   if(t===5){
    const W=S.slice().sort((a,b)=>a[0]-b[0]),key=JSON.stringify(W),r0=intersect(V.map(x=>x.rg)).map(x=>{
     const g=gcd(x[0],x[1]);return x.map(v=>(v/g).toString());
    });
    const state=[h,e,Z1.concat(Z.slice(6)),r0];
    if(!out.has(key))out.set(key,{W,ST:new Map()});
    const L=out.get(key).ST,sw=JSON.stringify(state);if(!L.has(sw))L.set(sw,state);else B.duplicates++;
    if(out.size>18000)throw new Cap();
    return;
   }
   const i=C[t];
   for(const j of rev?C0[i].slice().reverse():C0[i]){
    if(U>>j&1)continue;
    if(++B.tests>6000000)throw new Cap();
    const W=S.concat([[j,i]]);
    if(!face(W)){B.rank++;continue;}
    const Z2=Z1.slice(),X=V.slice();
    for(const k of Q[i]){Z2[k]=(Z2[k]|QF[j])>>>0;X[k]=rawCells(k,Z2[k],P[k]);}
    if(Q[i].some(k=>!X[k].o||(req[k]&~X[k].o))){B.empty++;continue;}
    if(!intersect(X.map(q=>q.rg))){B.ratio++;continue;}
    if(W.some(([j,i])=>Q[i].reduce((s,k)=>(s|X[k].o)>>>0,0)!==((~QF[j])>>>0))){B.cover++;continue;}
    choose(W,t+1,C,Z2,X,U|1<<j);
   }
  }
  const D=Q.flatMap((_,i)=>C0[i].length?[i]:[]);
  for(const C1 of C(D,5)){
   const V=C1.slice().sort((i,j)=>C0[i].length-C0[j].length||i-j);
   choose([],0,V,Z.slice(0,6),base,0);
  }
 }
 }catch(e){if(!(e instanceof Cap))throw e;capped=true;}
 return {status:capped?'cap':out.size?'open':'closed',charts:out.size,stats:B,marks:capped?[]:[...out.values()].map(({W,ST})=>[W,[...ST.values()]])};
}
