function q6MarkedJoint(c,p,s,rev,replay){
 const [sid,tr,wH,wE,Z,choices,range]=s,I=[0,1,2,3,4,5],J=I.slice(0,5),T=c.T,D=c.D,owner=c.owner,
  M=I.filter(i=>i>=2||c.mode[i]),U=I.filter(i=>!M.some(e=>owner[e]===i)),q=I.map(i=>Math.max(0,i-1)),
  Ep=f=>[Number(f>=3),2+f%3],X=c.groups.map(r=>[...new Set(r.flatMap(Ep))]),pr=c.mode.indexOf(0),
  many=pr<0?[]:c.E[pr].filter(i=>c.E[pr].filter(j=>(i<2)===(j<2)).length===2),tw=C(I,3),
  hm=I.map(i=>{const h=Math.floor(wH/2**(6*i))%64;return T.reduce((s,j,k)=>h>>k&1?s|1<<j:s,0);}),
  es=I.map(e=>J.map(i=>X[q[e]].includes(i)?0:wE>>(5*e+i)&1?1:-1)),start=Z.slice();
 const marks=c.five.map(([j,k])=>[j,tw[k]]);
 for(const [j,Q]of marks)for(const i of Q)start[i]=(start[i]|QF[j])>>>0;
 const H=I.map(i=>signedGens(D[i],start[i],hm[i],D[i]^hm[i]));
 if(H.some(x=>!x.length))return {status:'shapeGammaZero',sid};
 const P=H.map(v=>v.reduce((m,x)=>x.reduce((u,a,f)=>a?(u|1<<f)>>>0:u,m),0)),Gates=[];
 for(const [j,Q]of marks){
  const F=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,Q.filter(i=>P[i]>>>f&1)]),y=SOL.native(j);
  if(F.some(([,Q])=>!Q.length))return {status:'highFacet',sid};
  for(const i of Q){
   const B=F.filter(([,R])=>R.length===1&&R[0]===i).map(([f])=>f);
   B.slice(1).forEach(f=>Gates.push([i,B[0],f,y[B[0]],y[f]]));
  }
 }
 const shape=[],atoms=[],need=[],rho=range.map(q=>q.map(BigInt)),scalar=(a,b)=>a[0]*b[1]-a[1]*b[0],at=(j,f)=>A[j][0].includes(f)?1n:A[j][1].includes(f)?-1n:0n,
  get=(u,j)=>u.src==='E'?at(j,u.f):u.src==='H'?stress(j,u.V):0n;
 function rule(F,ineq=false,strict=false){shape.push({F,ineq,strict});}
 for(const i of [1,2,3,4])for(const j of R)if(!(c.m>>j&1))
  rule(u=>u.src!=='E'?0n:u.i===0?-get(u,j):u.i===i?(i===1?1n:-1n)*get(u,j):0n);
 for(const e of I){
  for(const i of X[q[e]]){
   rule(u=>u.src==='E'&&u.i===i?get(u,T[e]):0n);
   if(many.includes(i))rule(u=>u.src==='E'&&u.i===i&&u.part===0?get(u,T[e]):0n);
  }
  for(const f of I)if(q[e]!==q[f]&&owner[e]===owner[f])for(const b of c.groups[q[e]]){
   const l=Ep(b);rule(u=>u.src==='E'&&l.includes(u.i)?get(u,T[f]):0n);
  }
  for(const i of J)if(es[e][i]){
   const d=BigInt(es[e][i]);rule(u=>u.src==='E'&&u.i===i?d*get(u,T[e]):0n,true,true);
  }
 }
 function addBand(F,s0,s1){
  const [lo,hi]=rho,S0=BigInt(s0),S1=BigInt(s1);
  const ff=(u,g)=>g[0]*S1*get(u,T[1])-g[1]*S0*get(u,T[0]);
  if(hi[0]&&!scalar(lo,hi)){rule(u=>F(u)?ff(u,lo):0n);return;}
  if(lo[1])rule(u=>F(u)?ff(u,lo):0n,true);
  if(hi[0])rule(u=>F(u)?-ff(u,hi):0n,true);
 }
 for(const i of J)if(es[0][i])addBand(u=>u.src==='E'&&u.i===i,es[0][i],es[1][i]);
 const gammaDesc=[];
 for(const e of M)gammaDesc.push([owner[e],e,5+e]);
 for(const i of U)gammaDesc.push([i,-1,17+i]);
 for(const [i,e,cat]of gammaDesc)if(D[i]>>T[0]&1){
  addBand(u=>u.src==='H'&&u.cat===cat,hm[i]>>T[0]&1?1:-1,hm[i]>>T[1]&1?1:-1);
 }
 const ni=193+shape.length+Gates.length,b=Array(ni).fill(rzero);b[192]=rone;
 function encode(u){
  const y=Array(ni).fill(rzero);
  if(u.src==='E'){
   for(const j of I)if(c.E[j].includes(u.i)&&(j!==pr||u.part!==1))y[32*j+u.f]=rone;
  }else if(u.src==='H'){
   if(u.e>=0)u.V.forEach((x,f)=>y[32*u.e+f]=[x,0n,1n]);else y[192]=[u.V.reduce((s,x)=>s+x,0n),0n,1n];
   Gates.forEach(([i,f,g,a,b],j)=>{if(i===u.i)y[193+shape.length+j]=fs(fm(a,[u.V[g],0n,1n]),fm(b,[u.V[f],0n,1n]));});
  }else if(u.src==='T'){
   SOL.native(T[u.e]).forEach((x,f)=>y[32*u.e+f]=fn(x));y[192]=rone;
  }else if(u.src==='slack'){y[193+u.i]=rminus;return y;}
  for(let j=0;j<shape.length;j++){const p=shape[j].F(u);if(p)y[193+j]=[p,0n,1n];}
  return y;
 }
 for(const i of J){
  need.push(i);
  for(const f of R0)if(p.P[i]>>>f&1&&!(start[6+i]>>>f&1))
   for(const part of many.includes(i)?[0,1]:[-1])atoms.push({src:'E',cat:i,i,part,f});
 }
 for(const [i,e,cat]of gammaDesc){
  need.push(cat);
  H[i].forEach(V=>atoms.push({src:'H',cat,i,e,V}));
 }
 for(const e of I){const cat=11+e;atoms.push({src:'T',cat,e});need.push(cat);}
 shape.forEach(({ineq,strict},i)=>{if(ineq)atoms.push({src:'slack',cat:100+i,i});if(strict)need.push(100+i);});
 if(rev)atoms.reverse();
 const G=atoms.map(encode),dot=(r,y)=>y.reduce((s,[j,a])=>fa(s,fm(r[j],a)),rzero),
  to=y=>y.map(([j,v])=>[j,v.map(BigInt)]),
  category=(status,miss)=>status==='category'?q=>q.cat===miss[0]:status==='fraction'?q=>q.src==='E'&&q.i===miss[0]&&q.part===miss[1]:status==='hStress'?q=>q.src==='H'&&q.cat===miss[0]&&stress(miss[1],q.V)!==0n:null;
 if(replay){
  if(replay.status==='affine'||replay.status==='capacity'){
   const y=to(replay.certificate.dual);
   if(sg(dot(b,y))>=0||G.some(x=>sg(dot(x,y))<0))throw Error('bad q6 joint Farkas');
  }else{
   const f=category(replay.status,replay.miss),bad=new Set();
   if(!f)throw Error('bad q6 replay type');
   const [a,b0]=replay.miss;
   if(replay.status==='category'&&!need.includes(a))throw Error('invented category');
   if(replay.status==='fraction'&&(!many.includes(a)||b0!==0&&b0!==1))throw Error('invented fractional primitive');
   if(replay.status==='hStress'&&!gammaDesc.some(([i,e,cat])=>cat===a&&D[i]>>b0&1))throw Error('invented H stress');
   for(const v of replay.certificate){
    const y=to(v);if(!fz(dot(b,y))||G.some(u=>sg(dot(u,y))<0))throw Error('bad q6 exposure');
    G.forEach((x,i)=>{if(sg(dot(x,y))>0)bad.add(i);});
   }
   if(atoms.some((x,i)=>f(x)&&!bad.has(i)))throw Error('not actually forced zero');
  }
  return 'PASS';
 }
 const p0=SOL.conicField(G,b),meta={sid,rows:b.length,columns:G.length};
 if(!p0.yes)return {status:p0.kind,certificate:p0,...meta};
 const a=exactActive(p0,G,b),active=a.idx.map(i=>atoms[i]),f=(status,miss)=>({status,miss,certificate:a.boxes,...meta});
 for(const i of need)if(!active.some(category('category',[i])))return f('category',[i]);
 for(const i of many)for(const j of [0,1])if(!active.some(category('fraction',[i,j])))return f('fraction',[i,j]);
 for(const [i,e,c]of gammaDesc)for(const j of bits(D[i]))if(!active.some(category('hStress',[c,j])))return f('hStress',[c,j]);
 return {status:'open',active:a.idx.length,...meta};
}
