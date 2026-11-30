const ghCache=new Map();
function highAffineG6(J){
 const k=J.join();if(ghCache.has(k))return ghCache.get(k);
 const A=J.map(j=>q0[j]),I=J.map((_,i)=>i),V=new Map();let span=false;
 for(const [i,j,k]of C(I,3)){
  const n=cross(diff(A[j],A[i]),diff(A[k],A[i])),r=A.map(x=>dot(n,diff(x,A[i]))),sg=r.map(sign);
  if(sg.every(x=>!x))continue;
  span=true;
  if(sg.includes(1)&&sg.includes(-1))continue;
  const m=sg.reduce((s,x,i)=>x?s|1<<i:s,0);
  if(!V.has(m))V.set(m,r.map(x=>SOL.fq(sg.includes(1)?x:N1(x))));
 }
 const X=span?[...V]:null; ghCache.set(k,X);return X;
}
function testQ6HighFive(c,B,rev,replay){
 const I=[0,1,2,3,4,5],T=C(I,3),u=c.five;
 if(u.length!==5)throw Error("five marks required");
 const I5=I.slice(0,5),J=u.map(([j])=>j),V=highAffineG6(J),Q=I.map(i=>u.reduce((a,[_,k],j)=>T[k].includes(i)?a|1<<j:a,0));
 if(V&&Q.some(x=>!x))throw Error("spanning five genuine marks must use six axes");
 const aff=!!V,
  E=I.map(i=>aff?V.filter(([x])=>!(x&~Q[i])):I5.flatMap(j=>Q[i]>>j&1?[[1<<j,I5.map(k=>k===j?rone:rzero)]]:[])),
  Z=B.Z.slice();
 for(const [j,k]of u)for(const i of T[k])Z[i]=(Z[i]|QF[j])>>>0;
 const M=I.map(i=>cone(B.D[i],rev).filter(x=>!(x[0]&Z[i]))),G=[],tags=[];
 for(const i of I)for(const [m,y]of E[i])for(const r of M[i]){
  G.push(y.flatMap(q=>r[4].map(u=>fm(q,[u,0n,1n]))));tags.push([i,m,r[1]]);
 }
 if(rev){G.reverse();tags.reverse();}
 const RHS=J.flatMap(j=>SOL.native(j)),dot=(r,y)=>y.reduce((s,[j,a])=>fa(s,fm(r[j],a)),rzero),
  dy=y=>y.map(([i,v])=>[i,v.map(BigInt)]);
 if(E.some((r,i)=>r.reduce((m,[n])=>m|n,0)!==Q[i]))throw Error("expected exact affine face chart");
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
  if(!Q[i])continue;
  const p=Q[i]&~Ax[i][0],q=B.D[i]&~Ax[i][1];
  if(p)return {status:'missingContact',miss:[i,I.find(j=>p>>j&1)],certificate:D.boxes};
  if(q)return {status:'nonzeroStress',miss:[i,bits(q)[0]],certificate:D.boxes};
 }
 return {status:'open',affinePhysical:aff,rays:E.map(x=>x.length),active:D.idx.length};
}