function g6Coupled(c,B,P,rev,replay,opt=0){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),T=c.T,tw=C(I,3),targets=c.five.map(([j])=>j),O=c.five.map(([j,k])=>[j,tw[k]]),
  V=highAffineG6(targets),pos=I.map(i=>O.reduce((s,[j,L],k)=>s|(L.includes(i)?1<<k:0),0)),
  E=I.map(i=>V?V.filter(([r,x])=>!(r&~pos[i])):I.flatMap(j=>pos[i]>>j&1?[[1<<j,I.map(k=>k===j?rone:rzero)]]:[]));
 const owner=T.map(e=>B.low.findIndex(u=>u>>e&1)),options=J.filter(e=>E[owner[e]].length===1);
 if(!options.length)return {status:'noAnchor',affinePhysical:!!V};
 if(replay&&(!Number.isInteger(replay.anchor)||!options.includes(replay.anchor)))throw Error('invalid chosen exact anchor');
 const anchor=replay?.anchor??options[Math.min(opt,options.length-1)],k0=owner[anchor],Z=B.Z.slice();
 for(const [j,L]of O)for(const i of L)Z[i]=(Z[i]|QF[j])>>>0;
 const R=I.map(i=>cone(B.D[i],rev).filter(r=>!(r[0]&Z[i]))),S=R.map(r=>r.reduce((s,x)=>(s|x[0])>>>0,0)),
   atoms=[],tags=[],test=[];
 for(const [j,I]of O){
  const v=SOL.native(j),W=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,I.filter(i=>S[i]>>>f&1)]);
  if(W.some(([,c])=>!c.length))throw Error('unexpected missing actual supported marked cell');
  for(const i of I){
   const u=W.filter(([,c])=>c.length===1&&c[0]===i).map(([f])=>f);
   for(const f of u.slice(1))test.push([i,f,u[0],v[u[0]],v[f]]);
  }
 }
 const H=T.length*32,L=H+6*32,b=Array(L+1+test.length).fill(rzero);
 const col=()=>Array(b.length).fill(rzero);
 b[L]=rone;
 function push(v,k,i=null,w=0,s=0){atoms.push(v);tags.push([k,i,w,s]);}
 for(const i of J)for(const f of R0)if(P[i]>>>f&1){
  const u=col();for(const e of J)if(i===Number(e>=3)||i===2+e%3)u[e*32+f]=rone;
  push(u,i);
 }
 for(const e of J){
  const m=owner[e];
  for(const r of R[m]){
   const c=col(),v=r[4];
   v.forEach((x,f)=>c[e*32+f]=[x,0n,1n]);
   if(e===anchor){
    const [mask,w]=E[m][0];w.forEach((t,j)=>v.forEach((x,f)=>c[H+32*j+f]=fm(t,[x,0n,1n])));
   }
   for(let j=0;j<test.length;j++){
    const [i,f,g,s,t]=test[j];if(i===m)c[L+1+j]=fs(fm(s,[v[f],0n,1n]),fm(t,[v[g],0n,1n]));
   }
   push(c,5+e,m,e===anchor?E[m][0][0]:0,r[1]);
  }
  const c=col();SOL.native(T[e]).forEach((x,f)=>c[e*32+f]=fn(x));c[L]=rone;push(c,11+e);
 }
 for(const i of I)if(i!==k0)for(const [mask,g]of E[i])for(const r of R[i]){
  const c=col(),v=r[4];
  g.forEach((t,j)=>v.forEach((x,f)=>c[H+32*j+f]=fm(t,[x,0n,1n])));
  push(c,17+i,i,mask,r[1]);
 }
 const q=col();
 targets.forEach((e,j)=>SOL.native(e).forEach((x,f)=>q[H+32*j+f]=fn(x)));q[L]=rone;push(q,23);
 const need=J.concat(J.map(e=>5+e),J.map(e=>11+e),[23]),high=(k,i)=>k>=17&&k<23||k===5+anchor&&i===k0,
  dot=(r,y)=>y.reduce((s,[j,a])=>fa(s,fm(r[j],a)),rzero),to=y=>y.map(([i,v])=>[i,v.map(BigInt)]);
 if(rev){atoms.reverse();tags.reverse();}
 if(replay){
  if(replay.status==="affine"||replay.status==="capacity"){
   const y=to(replay.certificate.dual);
   if(sg(dot(b,y))>=0||atoms.some(v=>sg(dot(v,y))<0))throw Error('invalid joint exact Farkas');
  }else{
   const bad=new Set();
   for(const a of replay.certificate){
    const y=to(a);if(!fz(dot(b,y))||atoms.some(v=>sg(dot(v,y))<0))throw Error('invalid joint exact exposure');
    atoms.forEach((x,j)=>{if(sg(dot(x,y))>0)bad.add(j);});
   }
   const [u,v]=replay.miss;
   if(replay.status==='scale'){
    if(!need.includes(u)||tags.some(([k],j)=>k===u&&!bad.has(j)))throw Error('missing required exact scale');
   }else if(replay.status==='high-contact'){
    if(!(pos[u]>>v&1)||tags.some(([k,i,m],j)=>i===u&&high(k,i)&&m>>v&1&&!bad.has(j)))throw Error('missing required exact high contact');
   }else throw Error('not certified');
  }
  return 'PASS';
 }
 const sol=SOL.conicField(atoms,b),meta={anchor,affinePhysical:!!V,optionCount:options.length,rows:b.length,cols:atoms.length};
 if(!sol.yes)return {status:sol.kind,certificate:sol,...meta};
 const DD=exactActive(sol,atoms,b),X=new Set(DD.idx.map(i=>tags[i][0])),lost=need.find(i=>!X.has(i));
 if(lost!==undefined)return {status:"scale",miss:[lost],certificate:DD.boxes,...meta};
 const covered=I.map(()=>0);
 for(const a of DD.idx){const [k,i,m]=tags[a];if(high(k,i))covered[i]|=m;}
 for(const i of I)for(const j of I)if((pos[i]&~covered[i])>>j&1)return {status:"high-contact",miss:[i,j],certificate:DD.boxes,...meta};
 return {status:'open',...meta,active:DD.idx.length};
}