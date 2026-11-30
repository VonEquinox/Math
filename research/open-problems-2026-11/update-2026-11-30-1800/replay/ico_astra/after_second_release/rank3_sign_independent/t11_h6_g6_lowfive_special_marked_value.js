function g6SpecialMarkedValue(r,rec,rev,replay,extra=null){
 const I=[0,1,2,3,4,5],E=I.slice(0,5),T=r.T,L=bits(r.m),P=r.owner,D=r.D,mode=r.mode,
  ep=f=>[Number(f>=3),2+f%3],G=r.cellGroups.map(F=>[...new Set(F.flatMap(ep))]),
  M=E.filter(i=>i!==0||mode),Z=r.Z.concat(r.exposure).map(x=>x>>>0);
 if(extra?.pack.length)for(let i=0;i<11;i++)Z[i]=(Z[i]|extra.pack.reduce((m,v)=>(m&v[3][i])>>>0,0xffffffff))>>>0;
 const TW=C(I,3),marks=r.five.map(([j,k])=>[j,TW[k]]),gate=[];
 for(const [j,K]of marks)for(const i of K)Z[i]=(Z[i]|QF[j])>>>0;
 const U=I.filter(i=>!M.some(e=>P[e]===i)&&marks.some(([j,K])=>K.includes(i)));
 const H=I.map(i=>cone(D[i],rev).filter(u=>!(u[0]&Z[i]))),
  many=mode===0?r.ext[0].filter(i=>r.ext[0].filter(j=>(i<2)===(j<2)).length===2):[],
  policy=(i,f)=>Boolean(rec.P[i]>>>f&1)&&!(Z[6+i]>>>f&1);
 if(mode===0&&many.length!==2)throw Error('rank-two actual three-exterior primitive');
 const HS=H.map(y=>y.reduce((s,[m])=>(s|m)>>>0,0));
 for(const [j,K]of marks){
  const V=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,K.filter(i=>HS[i]>>>f&1)]),u=SOL.native(j);
  if(V.some(([f,idx])=>!idx.length))return {status:'missingMarkedFacet'};
  for(const i of K){
   const F=V.filter(([f,idx])=>idx.length===1&&idx[0]===i).map(([f])=>f);
   for(const f of F.slice(1))gate.push([i,F[0],f,u[F[0]],u[f]]);
  }
 }
 const restr=[];
 for(const i of [1,2,3,4])for(const u of R)if(!(r.m>>u&1))restr.push({u,s:[[-1,0],[i===1?1:-1,i]],part:-1});
 for(const e of E){
  for(const i of G[e]){
   restr.push({u:T[e],s:[[1,i]],part:-1});
   if(many.includes(i))restr.push({u:T[e],s:[[1,i]],part:0});
  }
  for(const h of E)if(h!==e&&P[h]===P[e])for(const f of r.cellGroups[e])restr.push({u:T[h],s:ep(f).map(i=>[1,i]),part:-1});
 }
 const N=161+restr.length+gate.length,b=Array(N).fill(rzero),G0=[],tag=[];
 b[160]=rone;
 const vec=()=>Array(N).fill(rzero),put=(v,cat,owner,part=0,mag=0)=>{G0.push(v);tag.push([cat,owner,part,mag]);};
 for(const i of E)for(const f of R0)if(policy(i,f)){
  const B=many.includes(i)?[0,1]:[-1];
  for(const h of B){
   const q=vec();
   for(const j of E)if(r.ext[j].includes(i)&&(j!==0||h!==1))q[j*32+f]=rone;
   for(let j=0;j<restr.length;j++){
    const {u,s,part}=restr[j];if(part>=0&&part!==h)continue;
    let x=0;
    for(const [c,k]of s)if(k===i)x+=c*(A[u][0].includes(f)?1:A[u][1].includes(f)?-1:0);
    if(x)q[161+j]=[BigInt(x),0n,1n];
   }
   put(q,i,i,h,f);
  }
 }
 const hrow=(u,i,x)=>{
  gate.forEach(([k,f,g,t,s],j)=>{
   if(i===k)u[161+restr.length+j]=fs(fm(t,[x[g],0n,1n]),fm(s,[x[f],0n,1n]));
  });
 };
 for(const i of U)for(const [s,v,p,n,x]of H[i]){
  const q=vec();q[160]=[x.reduce((a,b)=>a+b,0n),0n,1n];hrow(q,i,x);
  put(q,17+i,i,0,v);
 }
 for(const e of M){
  if(P[e]<0)throw Error('literal low owned H');
  for(const [s,v,p,n,x]of H[P[e]]){
   const q=vec();x.forEach((x,f)=>q[e*32+f]=[x,0n,1n]);
   hrow(q,P[e],x);put(q,5+e,P[e],0,v);
  }
 }
 for(const e of E){
  const q=vec();SOL.native(T[e]).forEach((v,i)=>q[e*32+i]=fn(v));q[160]=rone;put(q,11+e,-1);
 }
 if(rev){G0.reverse();tag.reverse();}
 const need=E.concat(M.map(i=>5+i),E.map(i=>11+i),U.map(i=>17+i)),dot=(v,y)=>y.reduce((s,[j,c])=>fa(s,fm(v[j],c)),rzero),dy=y=>y.map(([j,v])=>[j,v.map(BigInt)]);
 const criterion=(status,miss)=>status==='category'?([c])=>c===miss[0]:status==='fraction'?([c,i,v])=>c===miss[0]&&v===miss[1]:status==='Hstress'?([c,i,v,m])=>c===miss[0]&&(m>>miss[1]&1):status==='extStress'?([c,i,v,f])=>c===miss[0]&&Q[T[miss[1]]].includes(f):null;
 if(replay){
  if(replay.status==='affine'||replay.status==='capacity'){
   const y=dy(replay.certificate.dual);
   if(sg(dot(b,y))>=0||G0.some(g=>sg(dot(g,y))<0))throw Error('bad special value Farkas');
  }else{
   const cond=criterion(replay.status,replay.miss),bad=new Set();
   if(!cond)throw Error('wrong special replay');
   for(const w of replay.certificate){
    const y=dy(w);if(!fz(dot(b,y))||G0.some(g=>sg(dot(g,y))<0))throw Error('bad special exact exposure');
    G0.forEach((g,j)=>{if(sg(dot(g,y))>0)bad.add(j);});
   }
   const [l,j]=replay.miss;
   if(replay.status==='category'&&!need.includes(l))throw Error('imaginary mandatory');
   if(replay.status==='fraction'&&(!many.includes(l)||j!==0&&j!==1))throw Error('imaginary strict split');
   if(replay.status==='Hstress'&&(!M.includes(l-5)||!(D[P[l-5]]>>j&1)))throw Error('imaginary H stress');
   if(replay.status==='extStress'&&(!E.includes(l)||!E.includes(j)||G[j].includes(l)))throw Error('imaginary ext stress');
   if(tag.some((a,k)=>cond(a)&&!bad.has(k)))throw Error('unsupported category removal');
  }
  return 'PASS';
 }
 const p=SOL.conicField(G0,b),meta={rows:b.length,cols:G0.length};
 if(!p.yes)return {status:p.kind,certificate:p,...meta};
 const q=exactActive(p,G0,b),tags=q.idx.map(i=>tag[i]),f=(status,miss)=>({status,miss,certificate:q.boxes,...meta});
 for(const i of need)if(!tags.some(([k])=>i===k))return f('category',[i]);
 for(const i of many)for(const j of [0,1])if(!tags.some(c=>criterion('fraction',[i,j])(c)))return f('fraction',[i,j]);
 for(const i of M)for(const j of bits(D[P[i]]))if(!tags.some(c=>criterion('Hstress',[5+i,j])(c)))return f('Hstress',[5+i,j]);
 for(const i of E)for(const j of E)if(!G[j].includes(i)&&!tags.some(c=>criterion('extStress',[i,j])(c)))return f('extStress',[i,j]);
 return {status:'open',active:q.idx.length,...meta};
}
