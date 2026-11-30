function testHighRelayCover(c,B,keep,rev,replay){
 const I=[0,1,2,3,4,5],T=C(I,3),u=c.five;
 if(u.length!==6)throw Error("six marks required");
 const J=u.map(([j])=>j),V=highAffineG6(J),Q=I.map(i=>u.reduce((a,[_,k],j)=>T[k].includes(i)?a|1<<j:a,0));
 if(Q.some(x=>!x))throw Error("six genuine high axes must all be used");
 const aff=!!V,
  E=I.map(i=>aff?V.filter(([x])=>!(x&~Q[i])):I.flatMap(j=>Q[i]>>j&1?[[1<<j,I.map(k=>k===j?rone:rzero)]]:[])),
  Z=B.Z.slice();
 for(const [j,k]of u)for(const i of T[k])Z[i]=(Z[i]|QF[j])>>>0;
 const M=I.map(i=>cone(B.D[i],rev).filter(x=>!(x[0]&Z[i])&&keep[i].includes(x[0]))),G=[],tags=[];
 for(const i of I)for(const [m,y]of E[i])for(const r of M[i]){
  G.push(y.flatMap(q=>r[4].map(u=>fm(q,[u,0n,1n]))));tags.push([i,m,r[1],r[0]]);
 }
 if(rev){G.reverse();tags.reverse();}
 const RHS=J.flatMap(j=>SOL.native(j)),dot=(r,y)=>y.reduce((s,[j,a])=>fa(s,fm(r[j],a)),rzero),
  dy=y=>y.map(([i,v])=>[i,v.map(BigInt)]);
 if(E.some((r,i)=>r.reduce((m,[n])=>m|n,0)!==Q[i]))throw Error("expected exact affine face chart");

 function statusOpen(idx,boxes){
  const live=I.map(i=>{
   const M=new Map();
   for(const j of idx){const [k,q,s,m]=tags[j];if(k===i)M.set(m,(M.get(m)??0)|q);}
   return [...M].filter(([m,v])=>v===Q[i]).map(([m])=>m).sort((a,b)=>a-b);
  });
  return {status:'open',live,boxes};
 }
 if(replay?.status==='open'){
  const bad=new Set();
  for(const y0 of replay.boxes){
   const y=dy(y0);
   if(!fz(dot(RHS,y))||G.some(x=>sg(dot(x,y))<0))throw Error("bad relay high exposed face");
   G.forEach((x,i)=>{if(sg(dot(x,y))>0)bad.add(i);});
  }
  return statusOpen(G.map((v,i)=>i).filter(i=>!bad.has(i)),replay.boxes);
 }
 if(replay){
  if(replay.status==="affine"||replay.status==="capacity"){
   const y=dy(replay.certificate.dual);
   if(sg(dot(RHS,y))>=0||G.some(x=>sg(dot(x,y))<0))throw Error('bad high cone Farkas');
  }else if(replay.status==="missingContact"||replay.status==="nonzeroStress"){
   const bad=new Set();
   for(const y0 of replay.certificate){
    const y=dy(y0);
    if(!fz(dot(RHS,y))||G.some(x=>sg(dot(x,y))<0))throw Error('bad high exposure');
    G.forEach((x,i)=>{if(sg(dot(x,y))>0)bad.add(i)});
   }
   const [i,j]=replay.miss;
   if(replay.status==="missingContact"){
    if(!(Q[i]>>j&1)||tags.some(([k,m],o)=>k===i&&m>>j&1&&!bad.has(o)))throw Error('required atom invariant');
   }else if(!(B.D[i]>>j&1)||tags.some(([k,m,v],o)=>k===i&&v>>j&1&&!bad.has(o)))throw Error('required stress invariant');
  }else throw Error('cannot replay nonterminal');
  return 'PASS';
 }
 const A=SOL.conicField(G,RHS);
 if(!A.yes)return {status:A.kind,affinePhysical:aff,certificate:A};
 const D=exactActive(A,G,RHS),Ax=I.map(i=>[0,0]);
 for(const j of D.idx){const [i,m,s]=tags[j];Ax[i][0]|=m;Ax[i][1]|=s;}
 for(const i of I){
  const p=Q[i]&~Ax[i][0],q=B.D[i]&~Ax[i][1];
  if(p)return {status:'missingContact',miss:[i,I.find(j=>p>>j&1)],certificate:D.boxes};
  if(q)return {status:'nonzeroStress',miss:[i,bits(q)[0]],certificate:D.boxes};
 }
 return statusOpen(D.idx,D.boxes);
}