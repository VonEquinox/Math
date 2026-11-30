function g6SpecialNativeMarked(r,PX,rev){
 const T=r.T,I=Array.from({length:11},(_,i)=>i),J=I.slice(0,6),K=I.slice(0,5),N=I.slice(6),Tri=C(J,3),
  mask=x=>x.reduce((s,i)=>s|1<<i,0),ep=f=>[6+Number(f>=3),8+f%3],
  ex=J.map(f=>mask(ep(f))),H=new Set(PX.high),target=T.map((e,i)=>mask(r.ext[i].map(g=>6+g).concat(i===0&&r.mode===0?[]:[r.owner[i]]))),
  tau0=r.Z.concat(r.exposure).map(x=>x>>>0),
  tp=Tri.map(mask),tol=new Map(tp.map((m,i)=>[m,i])),
  cand=C(I,3).concat(C(I,4)).filter(x=>{
   const s=mask(x);
   return s<64?x.length===3:Boolean(s&192)&&Boolean(s&1792);
  }).map(x=>[mask(x),x]),live=[],
  tall={tested:0,pri:0,badNative:0,high:0,pair:0,steps:0,mandatory:0,tests:0},badlist={};
 const mark=r.five.map(([j,k])=>[j,tp[k]]),fixed=new Map(T.map((j,k)=>[j,target[k]]).concat(mark)),
 needed=r.five.reduce((s,[j,k])=>s|1<<k,0),geomCache=new Map();
 function geometry(j,m){
  if(m>=64||fixed.has(j))return true;
  const k=j+':'+m;if(geomCache.has(k))return geomCache.get(k);
  const V=mark.concat([[j,m]]).sort((a,b)=>a[0]-b[0]),F=g6FaceConstraints(V.map(([j])=>j));
  const ok=!F||J.every(i=>F.has(V.reduce((s,[j,m],k)=>m>>i&1?s:s|1<<k,0)));
  geomCache.set(k,ok);return ok;
 }
 for(const [j,m]of mark)for(const i of J)if(m>>i&1)tau0[i]=(tau0[i]|QF[j])>>>0;
 const pp=r.pack.filter(([t,P,u,z,W])=>(t&needed)===needed&&r.five.every(([j,k])=>W.some(([e,ks])=>e===j&&ks.includes(k))));

 if(rev)pp.reverse();
 function match(F){
  const R=new Map();
  function aug(j,S){
   for(const i of F[j][1])if(!S.has(i)){
    S.add(i);if(!R.has(i)||aug(R.get(i),S)){R.set(i,j);return true;}
   }
   return false;
  }
  return F.some((_,j)=>aug(j,new Set())&&R.size>=6);
 }
 const B=I.map(()=>new Map());
 const lookup=(i,z,P,u)=>{
  const key=i<6?z+':'+P[i]:z+':'+u.map(v=>v[i-6]).join();
  if(B[i].has(key))return B[i].get(key);
  let t=0;
  if(i<6)t=signedGens(r.D[i],z,P[i],r.D[i]^P[i]).reduce((m,x)=>x.reduce((s,v,f)=>v?(s|1<<f)>>>0:s,m),0);
  else{
   t=(PX.P[i-6]&~z)>>>0;
   if(u.some((x,e)=>x[i-6]&&!A[T[e]][x[i-6]>0?0:1].some(f=>t>>>f&1)))t=0;
  }
  B[i].set(key,t);return t;
 };
 for(const [t,P,u,preZ,preW,preReq]of pp){
  tall.tested++;
  const p=K.map(e=>mask(I.filter(i=>i<6?P[i]>>T[e]&1:u[e][i-6]>0))),
   q=K.map(e=>mask(I.filter(i=>i<6?(r.D[i]>>T[e]&1)&&!(P[i]>>T[e]&1):u[e][i-6]<0)));
  const zero=tau0.map((z,i)=>(z|preZ[i])>>>0);
  if(I.some(i=>!lookup(i,zero[i],P,u))){tall.pri++;continue;}
  const C0=cand.filter(([m,x])=>(m>=64||(t>>tol.get(m)&1))&&K.every(e=>Boolean(m&p[e])===Boolean(m&q[e])));
  const req=preReq.slice();
  let failed=false,M=[],W;
  for(;;){
   tall.steps++;M=[];
   let change=false;
   const seen=J.map(()=>0),where=J.map(()=>-1);
   for(const j of rev?R.slice().reverse():R){
    const a=I.map(i=>lookup(i,(zero[i]|QF[j])>>>0,P,u)),Z=(~QF[j])>>>0,L0=T.indexOf(j), 
     C=fixed.has(j)?C0.filter(([m])=>m===fixed.get(j)):C0;
    const V=C.filter(([m,I])=>!(req[j]&~m)&&I.every(i=>a[i])&&I.reduce((s,i)=>(s|a[i])>>>0,0)===Z&&geometry(j,m));
    tall.tests+=C.length;
    if(!V.length){tall.badNative++;badlist[j]=(badlist[j]??0)+1;failed=true;break;}
    const N=V.map(([m])=>m),b=N.reduce((s,x)=>s&x,2047),missed=N.reduce((s,x)=>s|J.reduce((t,k)=>((x&ex[k])===ex[k])?t|1<<k:t,0),0);
    for(const k of J)if(missed>>k&1){seen[k]++;where[k]=j;}
    for(const i of I)if(b>>i&1){
     const y=(zero[i]|QF[j])>>>0;if(y!==zero[i]){zero[i]=y;change=true;tall.mandatory++;}
    }
    M.push([j,N]);
   }
   if(failed)break;
   if(seen.some(x=>!x)){tall.pair++;failed=true;break;}
   for(const k of J)if(seen[k]===1){
    const j=where[k],u=(req[j]|ex[k]);
    if(u!==req[j]){req[j]=u;change=true;}
   }
   W=M.filter(([j])=>H.has(j)).map(([j,V])=>[j,V.filter(u=>u<64).map(u=>tol.get(u))]).filter(([j,V])=>V.length);
   if(!match(W)){tall.high++;failed=true;break;}
   if(!change)break;
  }
  if(!failed)live.push([t,P,u,zero,W,req,M]);
 }
 return {status:live.length?'open':'terminal',tally:tall,number:live.length,badlist,pack:live};
}