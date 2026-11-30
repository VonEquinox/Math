
function positiveJointFive(raw,V,rev=false,replay=null){
 const m=raw.m,T=raw.T,L=bits(m),I=C(L,3),E6=Array.from({length:6},(_,i)=>i),E5=E6.slice(0,5),Z=E6.map((_,i)=>QF[T[i]]),D=E6.map(i=>m^(1<<T[i])),
  v0=raw.five.map(([j,k])=>[j,I[k].map(x=>T.indexOf(x))]),
  PP=[T.slice(0,3),T.slice(3),...Array.from({length:3},(_,j)=>[T[j],T[3+j]])],U=D.map((d,i)=>[...bits(d)]);
 for(const [j,R]of v0)for(const i of R)Z[i]=(Z[i]|QF[j])>>>0;
 const R=D.map((d,i)=>cone(d,rev).filter(u=>!(u[0]&Z[i]))),O=R.map(c=>c.reduce((m,a)=>(m|a[0])>>>0,0));
 if(R.some(a=>!a.length))return {status:"noShape"};
 const X=E5.flatMap((i)=>R0.flatMap(f=>PP[i].some(j=>QF[j]>>>f&1)?[]:[[i,f]])).filter((_,i)=>V.includes(i)),
  Q=[],M1=v0.map(([j,R])=>{
   const N=R0.filter(f=>!(QF[j]>>>f&1)).map(f=>[f,R.filter(i=>O[i]>>>f&1)]);
   if(N.some(([,v])=>!v.length))throw Error("already excluded necessary union");
   const S=SOL.native(j);
   for(const i of R){
    const q=N.filter(([,J])=>J.length===1&&J[0]===i).map(([f])=>f);
    for(const b of q.slice(1))Q.push([i,q[0],b,S[q[0]],S[b]]);
   }
   return N.length;
  });
 const n=193+Q.length,blank=n=>Array(n).fill(rzero),G=[],J=[];
 const uses=(k,x)=>i=>k===Number(i>=3)||k===2+i%3;
 for(const [g,f]of X){
  const x=blank(n);
  for(const i of E6)if(uses(g,f)(i))x[32*i+f]=rone;
  J.push([g,null]);G.push(x);
 }
 for(const [j,i]of T.map((j,i)=>[j,i])){
  for(const r of R[i]){
   const x=blank(n),v=r[4];
   v.forEach((a,f)=>x[i*32+f]=[a,0n,1n]);
   Q.forEach(([k,a,b,sa,sb],p)=>{
    if(i===k)x[193+p]=fs(fm(sa,[v[b],0n,1n]),fm(sb,[v[a],0n,1n]));
   });
   J.push([5+i,v]);G.push(x);
  }
  const y=blank(n);SOL.native(j).forEach((r,f)=>y[i*32+f]=fn(r));y[192]=rone;
  J.push([11+i,null]);G.push(y);
 }
 const rhs=blank(n);rhs[192]=rone;
 if(rev){G.reverse();J.reverse();}

 if(replay){
  const rows=y=>y.map(([i,v])=>[i,v.map(BigInt)]),dot=(v,y)=>y.reduce((s,[j,a])=>fa(s,fm(v[j],a)),rzero);
  if(replay.status==="capacity"||replay.status==="affine"){
   const y=rows(replay.cert.dual);
   if(sg(dot(rhs,y))>=0||G.some(g=>sg(dot(g,y))<0))throw Error("bad exact positive-model Farkas");
  }else if(replay.status==="scaleOrRawZero"||replay.status==="requiredStressZero"){
   const Z=replay.cert.map(rows),forced=new Set();
   for(const y of Z){
    if(!fz(dot(rhs,y))||G.some(g=>sg(dot(g,y))<0))throw Error("bad exact active-face dual");
    G.forEach((g,i)=>{if(sg(dot(g,y))>0)forced.add(i);});
   }
   if(replay.status==="scaleOrRawZero"){
    if(!replay.missing?.length||replay.missing.some(i=>J.some(([j],k)=>i===j&&!forced.has(k))))throw Error("label not forced zero");
   }else{
    const a=replay.slot,r=replay.row;
    if(!U[a].includes(r)||J.some(([j,v],k)=>j===5+a&&stress(r,v)!==0n&&!forced.has(k)))throw Error("low stress not forced zero");
   }
  }else throw Error("no terminal value certificate to replay "+replay.status);
  return {result:"PASS exact row dual",status:replay.status,rows:n,cols:G.length};
 }
 const p=SOL.conicField(G,rhs);
 if(!p.yes)return {status:p.kind,cert:p};
 const a=exactActive(p,G,rhs),K=a.idx,Y=new Set(K.map(i=>J[i][0]));
 if(Y.size!==17)return {status:"scaleOrRawZero",missing:Array.from({length:17},(_,i)=>i).filter(i=>!Y.has(i)),cert:a.boxes};
 for(const i of E6){
  const j=U[i].find(j=>!K.some(k=>J[k][0]===5+i&&stress(j,J[k][1])!==0n));
  if(j!==undefined)return {status:"requiredStressZero",slot:i,row:j,cert:a.boxes};
 }
 return {status:"live",rows:n,cols:G.length,active:a.idx.length};
}