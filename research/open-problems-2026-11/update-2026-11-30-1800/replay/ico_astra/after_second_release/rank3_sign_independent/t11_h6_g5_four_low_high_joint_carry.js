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
function testHighG5Four(c,B,rev,replay,cheap=false){
 const I=[0,1,2,3,4,5],T=C(I,3),u=c.marks;
 if(u.length!==7)throw Error("seven marks required");
 const I7=Array.from({length:7},(_,i)=>i);
 const J=u.map(([j])=>j),V=highAffineG6(J),Q=I.map(i=>u.reduce((a,[_,k],j)=>T[k].includes(i)?a|1<<j:a,0));
 if(Q.some(x=>!x))throw Error("six genuine high axes must all be used");
 const aff=!!V,
  E=I.map(i=>aff?V.filter(([x])=>!(x&~Q[i])):I7.flatMap(j=>Q[i]>>j&1?[[1<<j,I7.map(k=>k===j?rone:rzero)]]:[])),
  Z=B.Z.slice();
 for(const [j,k]of u)for(const i of T[k])Z[i]=(Z[i]|QF[j])>>>0;
 const all=(1<<J.length)-1;
 // For a full dimensional high chart, positivity of each factor contribution
 // implies its affine evaluator support is contained in the positive evaluations
 // of the original slack row. This forces extra individual raw zeros exactly.
 for(const f of R0){
  const rhs=I7.reduce((m,k)=>QF[J[k]]>>>f&1?m:m|1<<k,0);
  for(const i of I)if(!E[i].some(([t])=>!(t&~rhs)))Z[i]=(Z[i]|1<<f)>>>0;
 }
 const M=I.map(i=>cone(B.D[i],rev).filter(x=>!(x[0]&Z[i]))),G=[],tags=[];
 const pre=['shapeZero',null]; const u0=I.find(i=>!M[i].length);
 if(u0===undefined){
  for(const i of I){
   const st=M[i].reduce((m,x)=>m|x[1],0);
   if(B.D[i]&~st){pre[0]='shapeStress';pre[1]=[i,bits(B.D[i]&~st)[0]];break;}
  }
 }else pre[1]=[u0];
 if(pre[1]){
  if(replay&&(replay.status!==pre[0]||String(replay.miss)!==String(pre[1])))throw Error('different elementary zero');
  return replay?'PASS':{status:pre[0],miss:pre[1],affinePhysical:aff};
 }
 const OR=M.map(g=>g.reduce((m,x)=>(m|x[0])>>>0,0));
 for(const f of R0){
  const rhs=I7.reduce((m,k)=>QF[J[k]]>>>f&1?m:m|1<<k,0),
   cov=I.reduce((m,i)=>!(OR[i]>>>f&1)?m:E[i].reduce((a,[t])=>t&~rhs?a:a|t,m),0);
  if(cov!==rhs){
   const miss=[f,rhs&~cov];
   if(replay&&(replay.status!=='elementaryCover'||String(replay.miss)!==String(miss)))throw Error('different elementary cover');
   return replay?'PASS':{status:'elementaryCover',miss,affinePhysical:aff};
  }
 }
 if(replay&&['shapeZero','shapeStress','elementaryCover'].includes(replay.status))throw Error('unrecognized elementary exclusion');
 if(cheap)return {status:'cheapOpen',affinePhysical:aff,extraZeros:Z};

 for(const i of I)for(const [m,y]of E[i])for(const r of M[i]){
  G.push(y.flatMap(q=>r[4].map(u=>fm(q,[u,0n,1n]))));tags.push([i,m,r[1],r[4]]);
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
  const p=Q[i]&~Ax[i][0],q=B.D[i]&~Ax[i][1];
  if(p)return {status:'missingContact',miss:[i,I7.find(j=>p>>j&1)],certificate:D.boxes};
  if(q)return {status:'nonzeroStress',miss:[i,bits(q)[0]],certificate:D.boxes};
 }
 // All exact-active gamma/evaluator terms. The common H-ray direction is
 // the sum across evaluator buckets in a true rank-one source decomposition.
 const L=D.idx,W0=[];
 for(const [_,v]of A.linear){
  const t=L.map(i=>v[i]);
  for(const [j,w]of W0){const s=t[j];if(!fz(s))for(let i=0;i<t.length;i++)t[i]=fs(t[i],fm(s,w[i]));}
  const j=t.findIndex(x=>!fz(x));if(j<0)continue;
  const p=fi(t[j]);W0.push([j,t.map(x=>fm(x,p))]);
 }
 const Q1=I.map(i=>R0.map(f=>{
  const t=L.map(j=>tags[j][0]===i?[tags[j][3][f],0n,1n]:rzero);
  const v=L.reduce((s,j,k)=>fa(s,fm(A.x[j],t[k])),rzero);
  for(const [j,w]of W0){const s=t[j];if(!fz(s))for(let h=0;h<t.length;h++)t[h]=fs(t[h],fm(s,w[h]));}
  return t.every(fz)?v.map(String):null;
 }));
 return {status:'open',affinePhysical:aff,rays:E.map(x=>x.length),active:D.idx.length,rank:W0.length,fixed:Q1};
}