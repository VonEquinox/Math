// Four actual outside native equations at once, shared common-height gauges.
function jointG5Four(r,mark,s,rev,replay,fixed=null){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),L=I.slice(0,4),T=r.T,D=r.D,owner=r.owner,
  M=L.filter(i=>r.mode[i]),U=I.filter(i=>!M.some(e=>owner[e]===i)),
  ep=f=>[Number(f>=3),2+f%3],X=r.B.map(a=>[...new Set(a.flatMap(ep))]),
  pr=r.mode.indexOf(0),many=pr<0?[]:r.ext[pr].filter(i=>r.ext[pr].filter(j=>(i<2)===(j<2)).length===2),
  tw=C(I,3),start=s?s[4].slice():r.Z.concat(r.exposure),marks=(mark??[]).map(([j,k])=>[j,tw[k]]),
  hs=I.map(i=>s?T.reduce((m,j,k)=>m|(Math.floor(s[1]/16**i)>>k&1?1<<j:0),0):0),
  es=L.map(e=>J.map(i=>X[e].includes(i)?0:s?((s[3]>>(5*e+i)&1)?2:(s[2]>>(5*e+i)&1)?1:-1):2));
 if(r.mode.filter(v=>!v).length>1||pr>=0&&many.length!==2)throw Error('literal pure chart malformed');
 for(const [j,C]of marks)for(const i of C)start[i]=(start[i]|QF[j])>>>0;
 if(fixed)for(const i of I)for(const f of R0)if(fixed[i][f]&&Number(fixed[i][f][0])===0&&Number(fixed[i][f][1])===0)start[i]=(start[i]|1<<f)>>>0;
 const H=I.map(i=>s?signedGens(D[i],start[i],hs[i],D[i]^hs[i]):cone(D[i],rev).filter(x=>!(x[0]&start[i])).map(x=>x[4]));
 if(H.some(x=>!x.length))return {status:'shapeGammaZero'};
 const raw=(x)=>Array.isArray(x)?x:[x,0n,1n],
  qstress=(j,x)=>fa(fa(raw(x[A[j][0][0]]),raw(x[A[j][0][1]])),fn(fa(raw(x[A[j][1][0]]),raw(x[A[j][1][1]])))),
  fq=i=>fixed&&fixed[i].every(Boolean)?fixed[i].map(x=>x.map(BigInt)):null;
 const e0=I.map(fq);
 for(const i of I)if(e0[i]){
  const x=e0[i];if(x.every(fz)||x.some((v,f)=>sg(v)<0||!fz(v)&&(start[i]>>>f&1))
  ||R.some(j=>Boolean(r.D[i]>>j&1)===fz(qstress(j,x))))return {status:'shapeFixedZero'};
  H[i]=[x];
 }
 const P=H.map(a=>a.reduce((m,v)=>v.reduce((z,x,f)=>!fz(raw(x))?(z|1<<f)>>>0:z,m),0)),V=J.map(i=>(r.P[i]&~start[6+i])>>>0),Gate=[];
 function nativeGate(j,Q,other=0){
  const N=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,Q.filter(i=>P[i]>>>f&1)]),y=SOL.native(j);
  if(N.some(([f,x])=>!x.length&&!(other>>>f&1)))return false;
  for(const i of Q){
   const F=N.filter(([f,x])=>!(other>>>f&1)&&x.length===1&&x[0]===i).map(([f])=>f);
   for(const f of F.slice(1))Gate.push([i,F[0],f,y[F[0]],y[f]]);
  }
  return true;
 }
 for(const [j,Q]of marks)if(!nativeGate(j,Q))return {status:'highMissingFacet'};
 for(const e of L)if(!nativeGate(T[e],r.mode[e]?[owner[e]]:[],r.ext[e].reduce((m,i)=>(m|V[i])>>>0,0)))return {status:'lowMissingFacet'};
 if(fixed)for(const i of I)if(!e0[i]){
  const F=R0.filter(f=>fixed[i][f]&&(Number(fixed[i][f][0])!==0||Number(fixed[i][f][1])!==0));
  const t=f=>fixed[i][f].map(BigInt);
  for(const f of F.slice(1))Gate.push([i,F[0],f,t(F[0]),t(f)]);
 }
 const shape=[],atoms=[],need=[],at=(j,f)=>A[j][0].includes(f)?1n:A[j][1].includes(f)?-1n:0n,
  used=J.map(i=>L.some(e=>r.ext[e].includes(i)));
 function add(F,ineq=false){shape.push({F,ineq});}
 for(const i of J.slice(1))for(const j of R)if(!(r.m>>j&1))
  add(u=>u.src!=='E'?0n:u.i===0?-at(j,u.f):u.i===i?(i===1?1n:-1n)*at(j,u.f):0n);
 // Any normalized red difference or red+blue sum lies in the actual
 // six-dimensional raw span, not merely in a preimage modulo the visible A.
 if(e0.every(Boolean)){
  const G=[],ann=[];
  for(const f of R0){
   const row=e0.map(v=>v[f]),dep=R0.map(i=>i===f?rone:rzero);
   for(const [j,w,z]of G){
    const c=row[j];if(fz(c))continue;
    for(let k=0;k<6;k++)row[k]=fs(row[k],fm(c,w[k]));
    for(const i of R0)dep[i]=fs(dep[i],fm(c,z[i]));
   }
   const j=row.findIndex(v=>!fz(v));
   if(j<0){ann.push(dep);continue;}
   const x=fi(row[j]);G.push([j,row.map(v=>fm(v,x)),dep.map(v=>fm(v,x))]);
  }
  if(G.length!==6||ann.length!==26)return {status:'shapeRankBelow6'};
  if(ann.some(v=>e0.some(w=>!fz(v.reduce((s,c,i)=>fa(s,fm(c,w[i])),rzero)))))throw Error('wrong spanning annihilator');
  for(const i of J.slice(1))for(const v of ann)
   add(u=>u.src!=='E'?rzero:u.i===0?fn(v[u.f]):u.i===i?(i===1?v[u.f]:fn(v[u.f])):rzero);
 }
 for(const e of L){
  for(const i of X[e]){
   add(u=>u.src==='E'&&u.i===i?at(T[e],u.f):0n);
   if(many.includes(i))add(u=>u.src==='E'&&u.i===i&&u.part===0?at(T[e],u.f):0n);
  }
  for(const f of L)if(e!==f&&r.actualLine.some(C=>C.includes(e)&&C.includes(f)))for(const b of r.B[e]){
   const p=ep(b);add(u=>u.src==='E'&&p.includes(u.i)?at(T[f],u.f):0n);
  }
  for(const i of J)if(Math.abs(es[e][i])===1){
   const d=BigInt(es[e][i]);add(u=>u.src==='E'&&u.i===i?d*at(T[e],u.f):0n,true);
  }
 }
 const gamma=M.map(e=>[owner[e],e,5+e]).concat(U.map(i=>[i,-1,17+i])),
  off=32*L.length,ni=off+1+shape.length+Gate.length,b=Array(ni).fill(rzero);
 b[off]=rone;const loc=off+1;
 for(const i of J){
  need.push(i);for(const f of R0)if(V[i]>>>f&1)for(const part of many.includes(i)?[0,1]:[-1])atoms.push({src:'E',cat:i,i,part,f});
 }
 for(const [i,e,cat]of gamma){need.push(cat);for(const V of H[i])atoms.push({src:'H',cat,i,e,V});}
 for(const e of L){const cat=11+e;atoms.push({src:'T',cat,e});need.push(cat);}
 shape.forEach(({ineq},i)=>{if(ineq){atoms.push({src:'slack',cat:100+i,i});need.push(100+i);}});
 if(rev)atoms.reverse();
 function enc(u){
  const y=Array(ni).fill(rzero);
  if(u.src==='E'){
   for(const j of L)if(r.ext[j].includes(u.i)&&(j!==pr||u.part!==1))y[j*32+u.f]=rone;
   // Bounds missing entirely unused exterior labels too; homogeneous scaling remains safe.
   if(!used[u.i])y[off]=rone;
  }else if(u.src==='H'){
   if(u.e>=0)u.V.forEach((x,f)=>y[u.e*32+f]=raw(x));
   else y[off]=u.V.reduce((s,x)=>fa(s,raw(x)),rzero);
   Gate.forEach(([i,f,g,a,b],j)=>{if(i===u.i)y[loc+shape.length+j]=fs(fm(a,raw(u.V[g])),fm(b,raw(u.V[f])));});
  }else if(u.src==='T'){SOL.native(T[u.e]).forEach((x,f)=>y[u.e*32+f]=fn(x));y[off]=rone;}
  else {y[loc+u.i]=rminus;return y;}
  for(let i=0;i<shape.length;i++){const q=shape[i].F(u);if(q)y[loc+i]=raw(q);}
  return y;
 }
 const G=atoms.map(enc),dot=(r,y)=>y.reduce((a,[j,v])=>fa(a,fm(r[j],v)),rzero),dy=y=>y.map(([j,v])=>[j,v.map(BigInt)]),
  has=(s,m)=>s==='category'?(u=>u.cat===m[0]):s==='fraction'?(u=>u.src==='E'&&u.i===m[0]&&u.part===m[1]):s==='hStress'?(u=>u.src==='H'&&u.cat===m[0]&&!fz(qstress(m[1],u.V))):s==='extStress'?(u=>u.src==='E'&&u.i===m[0]&&at(T[m[1]],u.f)!==0n):null,
  needs=need.map(i=>['category',[i]]).concat(many.flatMap(i=>[0,1].map(f=>['fraction',[i,f]])),
    gamma.flatMap(([i,e,c])=>bits(D[i]).map(j=>['hStress',[c,j]])),
    J.flatMap(i=>L.filter(j=>es[j][i]===2).map(j=>['extStress',[i,j]])));
 if(replay){
  if(replay.status==='affine'||replay.status==='capacity'){
   const y=dy(replay.certificate.dual);
   if(sg(dot(b,y))>=0||G.some(x=>sg(dot(x,y))<0))throw Error('bad g5 low joint Farkas');
  }else{
   if(!needs.some(([k,m])=>k===replay.status&&String(m)===String(replay.miss)))throw Error('impossible exposure condition');
   const P=has(replay.status,replay.miss),N=new Set();
   for(const x of replay.certificate){
    const y=dy(x);if(!fz(dot(b,y))||G.some(g=>sg(dot(g,y))<0))throw Error('bad g5 low joint exposure');
    G.forEach((g,i)=>{if(sg(dot(g,y))>0)N.add(i);});
   }
   if(atoms.some((x,i)=>P(x)&&!N.has(i)))throw Error('false g5 low zero');
  }
  return 'PASS';
 }
 const v=SOL.conicField(G,b),meta={rows:b.length,columns:G.length};
 if(!v.yes)return {status:v.kind,certificate:v,...meta};
 const z=exactActive(v,G,b),active=z.idx.map(i=>atoms[i]);
 for(const [status,miss]of needs)if(!active.some(has(status,miss)))return {status,miss,certificate:z.boxes,...meta};
 return {status:'open',active:z.idx.length,...meta};
}
