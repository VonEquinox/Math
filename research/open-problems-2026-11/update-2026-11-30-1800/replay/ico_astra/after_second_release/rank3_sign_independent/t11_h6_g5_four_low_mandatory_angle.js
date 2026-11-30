const H6G5AngleCanonical=new Map(),H6G5AngleGeom=new Map();
function g5FourAngles(r,b,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,4),R5=I.slice(0,5),T=r.T,D=r.D,ZZ=r.Z,L=bits(r.m),ep=f=>[Number(f>=3),2+f%3],
  X=r.B.map(x=>[...new Set(x.flatMap(ep))]),G=I.map(f=>r.B.findIndex(a=>a.includes(f))),
  q=r.owner.map(i=>i<0?6:i),rr=G.map(i=>i<0?-1:q[i]),k0=[rr.join(),r.mode.join()].join(';'),ns=q.includes(6)?7:6,
  H=r.H.filter(([j])=>b.high.includes(j)),activeSp=J.filter(i=>r.B[i].length===2);
 if(ns===7&&r.owner.filter(i=>i<0).length!==1)throw Error('one actual virtual root at most');
 let V=H6G5AngleGeom.get(k0);
 if(!V){
  if(!H6G5AngleCanonical.has(ns))H6G5AngleCanonical.set(ns,atlasG6Ghost(ns).filter(x=>pop(x.t)===8));
  V=[];
  const lattice=activeSp.map(i=>{
   if(r.mode[i]===0)return [[1,-1],[-1,1]];
   if(activeSp.length===2)return [[1,1]];
   return r.mode[i]===1?[[1,1],[1,-1]]:[[1,1],[-1,1]];
  });
  for(const p of lattice.reduce((s,k)=>s.flatMap(u=>k.map(q=>u.concat([q]))),[[]])){
   const w=I.map(f=>G[f]<0?0:r.B[G[f]].length===1?1:p[activeSp.indexOf(G[f])][r.B[G[f]].indexOf(f)]);
   for(const {d,t,V:L}of H6G5AngleCanonical.get(ns)){
    if(!L.some(v=>[0,1,2].every(j=>{
     const a=rr[j],b=rr[j+3];if(a<0||b<0)return true;
     const u=d[a][b];
     if(a!==b)return v[a]===-w[j+3]*u&&v[b]===-w[j]*u;
     if(v[a])return false;
     return w[j]===w[j+3]||d.every((x,i)=>v[i]===w[j]*x[a]);
    })))continue;
    V.push({d,t,w});
   }
  }
  if(H6G5AngleGeom.size>30)H6G5AngleGeom.clear();
  H6G5AngleGeom.set(k0,V);
 }
 const Q=KflowBasis(L),IX=L.map(j=>T.indexOf(j)),pairs=C(J,2);
 if(Q[0].length!==2)throw Error('four native rows must be exact rank two in flow');
 const ds=pairs.map(([i,j])=>Math.sign(Q[i][0]*Q[j][1]-Q[i][1]*Q[j][0]));
 if(pairs.some(([i,j],k)=>Boolean(ds[k])===(q[IX[i]]===q[IX[j]])))throw Error('mismatch physical equality');
 const signs=D.map((d,i)=>{
  let W=G0.get(d);if(!W){W=cone(d,rev);G0.set(d,W);}
  return T.map(e=>W.filter(x=>!(x[0]&ZZ[i])).reduce((m,x)=>m|(x[2]>>e&1?1:0)|(x[3]>>e&1?2:0),0));
 });
 const K=new Map(),out=new Map();
 function can(t){
  if(K.has(t))return K.get(t);
  const N=new Map();
  function aug(i,Z){
   for(const j of H[i][1])if(t>>j&1&&!Z.has(j)){
    Z.add(j);
    if(!N.has(j)||aug(N.get(j),Z)){N.set(j,i);return true;}
   }
   return false;
  }
  const u=H.some((_,i)=>aug(i,new Set())&&N.size>=7);
  K.set(t,u);return u;
 }
 function possibleMandatory(d,w){
  let all=0,shift=0;
  for(const [a,b]of C([0,1,2],2)){
   const E=[a,b,a+3,b+3],p=E.filter(f=>rr[f]>=0);
   const dg=(f,g)=>w[f]*w[g]*d[rr[f]][rr[g]];
   // If two adjacent transport edges already cancel, the corresponding
   // four-exterior support could not be a primitive at all.
   if(!C(p,2).some(([f,g])=>rr[f]===rr[g]&&w[f]!==w[g]&&ep(f).some(i=>ep(g).includes(i)))){
    for(const f of E){
     const q=p.filter(g=>g!==f);
     const ok2=C(q,2).some(([g,h])=>rr[g]===rr[h]&&w[g]!==w[h]);
     const ok3=C(q,3).some(([g,h,i])=>{const s=dg(g,h);return s&&s===dg(h,i)&&s===dg(i,g);});
     if(!ok2&&!ok3)all|=1<<(6*shift+f);
    }
   }
   shift++;
  }
  return all;
 }
 for(const {d,t,w}of rev?V.slice().reverse():V){
  if(!can(t))continue;
  const must=possibleMandatory(d,w);
  const VA=J.map(e=>R5.map(i=>{
   if(X[e].includes(i))return 0;
   const x=I.filter(f=>rr[f]>=0&&ep(f).includes(i)&&ep(f).some(j=>X[e].includes(j))).map(f=>-w[f]*d[q[e]][rr[f]]);
   return !x.length?2:x[0]&&x.every(u=>u===x[0])?x[0]:3;
  }));
  if(VA.some(i=>i.includes(3)))continue;
  const Y=J.map(i=>[-1,1].filter(u=>{
   if(!I.every(j=>j===r.owner[i]||(signs[j][i]&(u*d[q[i]][j]>0?1:2))))return false;
   return R5.every(j=>!VA[i][j]||VA[i][j]===2?true:A[T[i]][u*VA[i][j]>0?0:1].some(f=>b.P[j]>>>f&1));
  }));
  if(Y.some(x=>!x.length))continue;
  for(const y of Y.reduce((P,Q)=>P.flatMap(p=>Q.map(q=>p.concat(q))),[[]])){
   const w=pairs.map(([i,j])=>y[IX[i]]*y[IX[j]]*d[q[IX[i]]][q[IX[j]]]);
   if(![1,-1].some(s=>w.every((v,k)=>v===s*ds[k])))continue;
   const p0=I.map(i=>J.reduce((s,e)=>s|(y[e]*d[q[e]][i]>0?1<<e:0),0)),
    P0=p0.map(u=>T.reduce((m,j,e)=>m|(u>>e&1?1<<j:0),0));
   if(D.some((d,i)=>!strictGS(d,ZZ[i],P0[i])))continue;
   const H=p0.reduce((s,x,i)=>s+x*2**(4*i),0),
    EE=J.reduce((s,i)=>s+VA[i].reduce((s,v,k)=>s+(v!==2&&v*y[i]>0?2**(5*i+k):0),0),0),
    zz=J.reduce((s,i)=>s+VA[i].reduce((s,v,k)=>s+(v===2?2**(5*i+k):0),0),0),
    key=[t,H,EE,zz].join();
   if(!out.has(key))out.set(key,[t,H,EE,zz,must]);else out.get(key)[4]|=must;
  }
 }
 return {status:out.size?'open':'terminal',pack:[...out.values()]};
}
