
function testLowRelay(raw,base,P,keep,rev=false,replay=null){
 const m=raw.m,T=raw.T,L=bits(m),I=[0,1,2,3,4,5],J=I.slice(0,5),tw=C(I,3),
  owns=T.map(e=>base.low.findIndex(z=>z>>e&1)),U=I.filter(i=>!base.low[i]&&raw.five.some(([j,k])=>tw[k].includes(i))),
  Z=base.Z.slice(),marks=raw.five.map(([j,k])=>[j,tw[k]]),S5=J.map(i=>P[i]),shape=base.D.map(x=>bits(x));
 if(owns.includes(-1))throw Error("No actual rooted label for a low target");
 for(const [j,C]of marks)for(const k of C)Z[k]=(Z[k]|QF[j])>>>0;
 const R=I.map(i=>cone(base.D[i],rev).filter(v=>!(v[0]&Z[i])&&keep[i].includes(v[0]))),O=R.map(x=>x.reduce((v,z)=>(v|z[0])>>>0,0));
 if(R.some((r,i)=>(base.low[i]||U.includes(i))&&!r.length))return {status:"structuralGamma"};
 const gates=[],old=[];
 for(const [j,C]of marks){
  const S=SOL.native(j);
  const at=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,C.filter(i=>O[i]>>>f&1)]);
  if(at.some(([,w])=>!w.length))return {status:"structuralHighFacet"};
  for(const i of C){
   const E=at.filter(([,w])=>w.length===1&&w[0]===i).map(([f])=>f);
   for(const f of E.slice(1))gates.push([i,E[0],f,S[E[0]],S[f]]);
  }
 }
 const u0=32*T.length,n=u0+1+gates.length,b=Array(n).fill(rzero),G=[],tags=[];
 b[u0]=rone;
 const col=()=>Array(n).fill(rzero);
 for(const i of J)for(const f of R0)if(S5[i]>>>f&1){
  const v=col();
  for(const k of J)if(i===Number(k>=3)||i===2+k%3)v[32*k+f]=rone;
  G.push(v);tags.push([i,null,null]);
 }
 const setrow=(q,k,v)=>{
  gates.forEach(([i,f,g,sf,sg],j)=>{
   if(i===k)q[u0+1+j]=fs(fm(sf,[v[g],0n,1n]),fm(sg,[v[f],0n,1n]));
  });
 };
 for(const e of J){
  const k=owns[e];
  for(const r of R[k]){
   const v=r[4],c=col();v.forEach((x,f)=>c[e*32+f]=[x,0n,1n]);setrow(c,k,v);
   G.push(c);tags.push([5+e,k,v]);
  }
  const c=col();SOL.native(T[e]).forEach((x,f)=>c[e*32+f]=fn(x));c[u0]=rone;
  G.push(c);tags.push([11+e,null,null]);
 }
 for(const k of U)for(const r of R[k]){
  const v=r[4],c=col();c[u0]=[v.reduce((s,x)=>s+x,0n),0n,1n];setrow(c,k,v);
  G.push(c);tags.push([17+k,k,v]);
 }
 const need=Array.from({length:10},(_,i)=>i).concat(J.map(i=>11+i),U.map(i=>17+i));
 if(rev){G.reverse();tags.reverse();}
 const dy=y=>y.map(([i,v])=>[i,v.map(BigInt)]),dot=(v,y)=>y.reduce((s,[j,a])=>fa(s,fm(v[j],a)),rzero);

 const rmask=v=>v.reduce((m,u,i)=>u?((m|1<<i)>>>0):m,0);
 function statusOpen(idx,boxes){
  const S=new Set(idx),live=I.map(i=>{
   const Ks=need.filter(k=>tags.some(([j,r])=>j===k&&r===i));
   return keep[i].filter(m=>Ks.every(k=>tags.some(([j,r,v],q)=>j===k&&r===i&&rmask(v)===m&&S.has(q)))).sort((a,b)=>a-b);
  });
  return {status:'open',live,boxes};
 }
 if(replay?.status==='open'){
  const bad=new Set();
  for(const y0 of replay.boxes){
   const y=dy(y0);
   if(!fz(dot(b,y))||G.some(x=>sg(dot(x,y))<0))throw Error("bad relay low exposed face");
   G.forEach((x,i)=>{if(sg(dot(x,y))>0)bad.add(i);});
  }
  return statusOpen(G.map((v,i)=>i).filter(i=>!bad.has(i)),replay.boxes);
 }
 if(replay){
  if(replay.status==="capacity"||replay.status==="affine"){
   const y=dy(replay.certificate.dual);
   if(sg(dot(b,y))>=0||G.some(q=>sg(dot(q,y))<0))throw Error("invalid exact proof dual");
  }else if(replay.status==="scaleOrRawZero"||replay.status==="requiredStressZero"){
   const bad=new Set();
   for(const y0 of replay.certificate){
    const y=dy(y0);
    if(!fz(dot(b,y))||G.some(q=>sg(dot(q,y))<0))throw Error("invalid exact exposed face");
    G.forEach((q,j)=>{if(sg(dot(q,y))>0)bad.add(j);});
   }
   if(replay.status==="scaleOrRawZero"){
    if(!replay.missing?.length||replay.missing.some(k=>!need.includes(k)||tags.some(([i],j)=>i===k&&!bad.has(j))))throw Error("shape not proven zero");
   }else{
    const [i,k,e]=replay.cut;
    if(!need.includes(i)||!shape[k].includes(e)||tags.some(([j,k0,v],s)=>j===i&&(k0!==k||stress(e,v)!==0n&&!bad.has(s))))throw Error("native stress not proven zero");
   }
  }else throw Error("not a completed elimination receipt");
  return "PASS";
 }
 const p=SOL.conicField(G,b);
 if(!p.yes)return {status:p.kind,certificate:p,rows:n,columns:G.length};
 const a=exactActive(p,G,b),X=new Set(a.idx.map(i=>tags[i][0])),miss=need.filter(i=>!X.has(i));
 if(miss.length)return {status:"scaleOrRawZero",missing:miss,certificate:a.boxes};
 for(const i of J.map(i=>5+i).concat(U.map(i=>17+i))){
  const root=tags.find(x=>x[0]===i)[1];
  for(const e of shape[root])if(!a.idx.some(j=>tags[j][0]===i&&stress(e,tags[j][2])!==0n))return {status:"requiredStressZero",cut:[i,root,e],certificate:a.boxes};
 }
 return statusOpen(a.idx,a.boxes);
}