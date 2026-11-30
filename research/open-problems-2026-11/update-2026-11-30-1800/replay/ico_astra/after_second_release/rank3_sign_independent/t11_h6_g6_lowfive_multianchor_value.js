function g6MultiCoupled(c,B,P,rev,replay,requestedCount=2){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),T=c.T,tw=C(I,3),targets=c.five.map(([j])=>j),O=c.five.map(([j,k])=>[j,tw[k]]),
  V=highAffineG6(targets),pos=I.map(i=>O.reduce((s,[j,L],k)=>s|(L.includes(i)?1<<k:0),0)),
  E=I.map(i=>V?V.filter(([r,x])=>!(r&~pos[i])):I.flatMap(j=>pos[i]>>j&1?[[1<<j,I.map(k=>k===j?rone:rzero)]]:[]));
 const owner=T.map(e=>B.low.findIndex(u=>u>>e&1)),Z=B.Z.slice();
 for(const [j,L]of O)for(const i of L)Z[i]=(Z[i]|QF[j])>>>0;
 const R=I.map(i=>cone(B.D[i],rev).filter(r=>!(r[0]&Z[i]))),S=R.map(r=>r.reduce((s,x)=>(s|x[0])>>>0,0));
 const idx=J.slice().sort((e,f)=>R[owner[e]].length*E[owner[e]].length-R[owner[f]].length*E[owner[f]].length||e-f),
  choice=idx.filter((e,t)=>idx.slice(0,t).every(f=>owner[e]!==owner[f])).slice(0,requestedCount).sort((a,b)=>a-b),
  anchors=replay?.anchors??choice; 
 if(!anchors.length||anchors.some(a=>!J.includes(a))||new Set(anchors).size!==anchors.length)throw Error('bad physical anchors');
 const H=T.length*32,F=H+anchors.length*6*32,tests=[],b0=[],atoms=[],tags=[];
 for(const [j,L]of O){
  const v=SOL.native(j),W=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,L.filter(i=>S[i]>>>f&1)]);
  if(W.some(([,c])=>!c.length))throw Error('expected actual chart support');
  for(const i of L){
   const u=W.filter(([,c])=>c.length===1&&c[0]===i).map(([f])=>f);
   for(const f of u.slice(1))tests.push([i,f,u[0],v[u[0]],v[f]]);
  }
 }
 const b=Array(F+1+tests.length).fill(rzero);b[F]=rone;
 const col=()=>Array(b.length).fill(rzero);
 function push(v,k,i=-1,w=0,s=0,h=-1){atoms.push(v);tags.push([k,i,w,s,h]);}
 function hi(c,a,v,w){w.forEach((t,j)=>v.forEach((x,f)=>c[H+192*a+32*j+f]=fm(t,[x,0n,1n])));}
 for(const i of J)for(const f of R0)if(P[i]>>>f&1){
  const q=col();for(const e of J)if(i===Number(e>=3)||i===2+e%3)q[e*32+f]=rone;
  push(q,i);
 }
 for(const e of J){
  const i=owner[e],a=anchors.indexOf(e);
  for(const r of R[i]){
   const v=r[4];
   for(const [m,w]of a<0?[[0,null]]:E[i]){
    const q=col();v.forEach((x,f)=>q[e*32+f]=[x,0n,1n]);
    if(a>=0)hi(q,a,v,w);
    for(let j=0;j<tests.length;j++){
     const [v0,f,g,s,t]=tests[j];if(v0===i)q[F+1+j]=fs(fm(s,[v[f],0n,1n]),fm(t,[v[g],0n,1n]));
    }
    push(q,5+e,i,m,r[1],a);
   }
  }
  const q=col();SOL.native(T[e]).forEach((x,f)=>q[e*32+f]=fn(x));q[F]=rone;push(q,11+e);
 }
 for(let a=0;a<anchors.length;a++){
  for(const i of I)if(i!==owner[anchors[a]])for(const [m,w]of E[i])for(const r of R[i]){
   const q=col();hi(q,a,r[4],w);push(q,-1,i,m,r[1],a);
  }
  const q=col();targets.forEach((e,j)=>SOL.native(e).forEach((x,f)=>q[H+192*a+32*j+f]=fn(x)));q[F]=rone;push(q,23+a);
 }
 const need=J.concat(J.map(e=>5+e),J.map(e=>11+e),anchors.map((e,i)=>23+i)),
  dy=y=>y.map(([i,v])=>[i,v.map(BigInt)]),dot=(r,y)=>y.reduce((s,[j,a])=>fa(s,fm(r[j],a)),rzero);
 if(rev){atoms.reverse();tags.reverse();}
 if(replay){
  if(replay.status==="affine"||replay.status==="capacity"){
   const y=dy(replay.certificate.dual);
   if(sg(dot(b,y))>=0||atoms.some(v=>sg(dot(v,y))<0))throw Error("invalid multianchor Farkas");
  }else{
   const bad=new Set();
   for(const a of replay.certificate){
    const y=dy(a);if(!fz(dot(b,y))||atoms.some(v=>sg(dot(v,y))<0))throw Error("invalid multianchor exposure");
    atoms.forEach((v,j)=>{if(sg(dot(v,y))>0)bad.add(j);});
   }
   const [u,v,w]=replay.miss;
   if(replay.status==="scale"){
    if(!need.includes(u)||tags.some(([k],j)=>k===u&&!bad.has(j)))throw Error("missing certified multianchor category");
   }else if(replay.status==="high-contact"){
    if(!(pos[u]>>v&1)||w<0||w>=anchors.length||tags.some(([k,i,m,s,h],j)=>i===u&&h===w&&m>>v&1&&!bad.has(j)))throw Error("missing certified multianchor contact");
   }else throw Error("not applicable");
  }
  return 'PASS';
 }
 const x=SOL.conicField(atoms,b),meta={anchors,affinePhysical:!!V,rows:b.length,cols:atoms.length};
 if(!x.yes)return {status:x.kind,certificate:x,...meta};
 const A=exactActive(x,atoms,b),L=new Set(A.idx.map(i=>tags[i][0])),bad=need.find(k=>!L.has(k)); 
 if(bad!==undefined)return {status:'scale',miss:[bad],certificate:A.boxes,...meta};
 const seen=anchors.map(()=>I.map(()=>0));
 for(const q of A.idx){
  const [k,i,m,s,h]=tags[q];
  if(h>=0)seen[h][i]|=m;
 }
 for(let a=0;a<anchors.length;a++)for(const i of I)for(const j of I)if((pos[i]&~seen[a][i])>>j&1)return {status:'high-contact',miss:[i,j,a],certificate:A.boxes,...meta};
 return {status:'open',active:A.idx.length,...meta};
}