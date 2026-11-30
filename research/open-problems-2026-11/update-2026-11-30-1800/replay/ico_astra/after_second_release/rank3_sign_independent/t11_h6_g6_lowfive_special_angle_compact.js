function atlasG6Ghost(n){
 const U=Array.from({length:n},(_,i)=>i),J=U.slice(0,6),
  perm=(V)=>!V.length?[[]]:V.flatMap((x,i)=>perm(V.slice(0,i).concat(V.slice(i+1))).map(a=>[x,...a])),
  tri=C(J,3),det=(a,b)=>a[0]*b[1]-a[1]*b[0],out=[];
 for(const q of perm(U.slice(1))){
  const ord=[0,...q],p=U.map(j=>ord.indexOf(j)),Ax=U.map(i=>i===0?[1,0]:[2*n+1-2*p[i],1]),
   base=Ax.map(a=>Ax.map(b=>Math.sign(det(a,b)))),rim=ord.map(i=>Ax[i]).concat(ord.map(i=>Ax[i].map(x=>-x))),
   V0=rim.concat(rim.map((a,i)=>a.map((x,j)=>x+rim[(i+1)%rim.length][j]))).map(v=>Ax.map(a=>Math.sign(det(a,v))));
  for(let s=0;s<(1<<(n-1));s++){
   const W=U.map(i=>i===0||s>>(i-1)&1?1:-1),d=U.map(i=>U.map(j=>W[i]*W[j]*base[i][j])),
    t=tri.reduce((v,[a,b,c],i)=>d[a][b]===d[b][c]&&d[a][b]===d[c][a]?v|1<<i:v,0);
   if(pop(t)>=6)out.push({d,t,V:V0.map(v=>v.map((x,i)=>x*W[i]))});
  }
 }
 return out;
}
function runG6SpecialAngle(L0,rev,HASH){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),phi={6:atlasG6Ghost(6),7:atlasG6Ghost(7)},geom=new Map(),caches=new Map(),ST={};
 const inc=k=>ST[k]=(ST[k]??0)+1,ep=f=>[Number(f>=3),2+f%3];
 function makeGeom(role,mode,groups){
  const q=role.map(x=>x<0?6:x),L=I.map(e=>groups.findIndex(g=>g.includes(e))),R=L.map(i=>q[i]),
   key=[q.join(),mode,L.join()].join(';');
  if(geom.has(key))return geom.get(key);
  const w=[],c=groups[0],pq=mode===0?[[1,-1],[-1,1]]:mode===1?[[1,1],[1,-1]]:[[1,1],[-1,1]];
  for(const {d,t,V}of phi[role.includes(-1)?7:6])for(const p of pq){
   const s=I.map(f=>f===c[0]?p[0]:f===c[1]?p[1]:1);
   const consistent=V.some(v=>[0,1,2].every(j=>{
    const a=R[j],b=R[j+3],u=d[a][b];
    if(a!==b)return v[a]===-s[j+3]*u&&v[b]===-s[j]*u;
    if(v[a])return false;
    if(s[j]===s[j+3])return true;
    return d.every((r,i)=>v[i]===s[j]*r[a]);
   }));
   if(consistent)w.push({d,t,s});
  }
  const X={q,L,R,w};
  geom.set(key,X);
  return X;
 }
 function maskSign(u,e,t){
  return A[e][t>0?0:1].some(k=>u>>>k&1);
 }
 for(const r of rev?L0.slice().reverse():L0){
  inc('input');if(geom.size>7)geom.clear();if(CertSignedReplay.size>20000)CertSignedReplay.clear();
  const {m,T,owner,D,Z,cellGroups,Y,exposure,H}=r, K=makeGeom(owner,r.mode,cellGroups),L=bits(m),
   s0=coflowGateG6(L,L.map(j=>K.q[T.indexOf(j)]));
  if(!s0){inc('coflow');continue;}
  const ids=L.map(j=>T.indexOf(j)),raw=cellGroups.map(X=>[...new Set(X.flatMap(ep))]),
   ext=J.map(i=>(~exposure[i])>>>0),
   key=[m,...D,...Z].join(';');
  let sign=caches.get(key);
  if(!sign){
   sign=D.map((d,i)=>{
    const V=cone(d,rev).filter(x=>!(x[0]&Z[i]));
    return T.map(e=>V.reduce((q,r)=>q|(r[2]>>e&1?1:0)|(r[3]>>e&1?2:0),0));
   });
   // This cache must respect native T order when chart rows use a different coordinate ordering.
   sign=sign.map(X=>Object.fromEntries(T.map((e,i)=>[e,X[i]])));
   caches.set(key,sign);
  }
  const match=new Map(),out=new Map();
  function ok(t){
   if(match.has(t))return match.get(t);
   const J=new Map();
   function aug(j,Z){
    for(const k of H[j][1])if(t>>k&1&&!Z.has(k)){
     Z.add(k);if(!J.has(k)||aug(J.get(k),Z)){J.set(k,j);return true;}
    }
    return false;
   }
   const h=H.some((_,i)=>aug(i,new Set())&&J.size>=6);
   match.set(t,h);return h;
  }
  for(const {d,t,s}of rev?K.w.slice().reverse():K.w){
   if(!ok(t))continue;
   const aa=J.map((e,j)=>J.map(i=>{
    if(raw[j].includes(i))return 0;
    const f=I.filter(f=>ep(f).includes(i)&&ep(f).some(q=>raw[j].includes(q)));
    if(!f.length)throw Error("complete K2,3 ext neighborhood");
    const sg=f.map(f=>-s[f]*d[K.q[j]][K.R[f]]);
    if(!sg[0]||!sg.every(a=>a===sg[0]))return 2;
    return sg[0];
   }));
   if(aa.some(E=>E.includes(2)))continue;
   const val=J.map(i=>[-1,1].filter(a=>{
    if(!I.every(j=>j===owner[i]||(sign[j][T[i]]&(a*d[K.q[i]][j]>0?1:2))))return false;
    return J.every(j=>!aa[i][j]||maskSign(ext[j],T[i],a*aa[i][j]));
   }));
   if(val.some(x=>!x.length))continue;
   for(const b of val.reduce((x,y)=>x.flatMap(q=>y.map(t=>q.concat(t))),[[]])){
    if(!s0.W.has(s0.P.map(([i,j])=>b[ids[i]]*b[ids[j]]*d[K.q[ids[i]]][K.q[ids[j]]]).join()))continue;
    const sg=I.map(i=>J.reduce((p,j)=>b[j]*d[K.q[j]][i]>0?p|1<<T[j]:p,0));
    if(D.some((v,i)=>!strictGS(v,Z[i],sg[i])))continue;
    const u=aa.map((r,i)=>r.map(q=>q*b[i]));
    const label=JSON.stringify([t,sg,u]);if(!out.has(label))out.set(label,[t,sg,u]);
   }
  }
  if(!out.size){inc('angle_or_shape');continue;}
  inc('kept');const P=[...out.values()];ST.words=(ST.words??0)+P.length;
  console.log(JSON.stringify({m,T,groups:r.groups,special:r.special,rawH:r.rawH,mode:r.mode,words:P.length,digest:HASH(P)}));
 }
 console.log(JSON.stringify({summary:ST,cache:geom.size,wordCounts:[phi[6].length,phi[7].length]}));
}
