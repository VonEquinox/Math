
function KflowBasis(L){
 const P=Array.from({length:6},(_,i)=>i),root=i=>i===P[i]?i:root(P[i]),tree=[],extra=[];
 for(const j of L){
  const [a,b]=E[j],u=root(a),v=root(b);
  if(u===v)extra.push(j);else{tree.push(j);P[u]=v;}
 }
 function path(a,b,used){
  if(a===b)return [];
  for(const j of tree)if(!used.includes(j)&&E[j].includes(a)){
   const i=E[j][0]===a?1:0,c=E[j][i],r=path(c,b,used.concat(j));
   if(r)return [[j,i===1?1:-1],...r];
  }
  return null;
 }
 const col=extra.map(j=>{
  const [a,b]=E[j],r=path(b,a,[]);
  if(!r)throw Error("tree cycle error");
  return new Map([[j,1],...r]);
 });
 const S=L.map(j=>col.map(m=>m.get(j)??0));
 for(let v=0;v<6;v++)for(let k=0;k<col.length;k++)if(L.reduce((s,j,l)=>s+S[l][k]*(Number(E[j][0]===v)-Number(E[j][1]===v)),0))throw Error("basis not a literal circulation");
 return S;
}
function K4flowWords(L){
 const Q=KflowBasis(L),d=Q[0].length;
 if(d!==3)return null;
 const I=Array.from({length:6},(_,i)=>i),v=C(I,2),norm=(a,b)=>[
   a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],
  dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),N=v.map(([i,j])=>norm(Q[i],Q[j]));
 if(N.some(x=>!x.some(Boolean)))return new Set();
 if(!C(N,3).some(([a,b,c])=>dot(a,norm(b,c))))throw Error("nongeneric cycle normals are not full rank");
 const out=new Set();
 for(const [a,b]of C(N,2)){
  const r=norm(a,b);if(!r.some(Boolean))continue;
  for(const n of N)if(!dot(n,r)){
   const t=norm(n,r);
   for(const i of [-1,1])for(const j of [-1,1])for(const k of [-1,1]){
    const s=N.map(v=>Math.sign(i*dot(v,r)||j*dot(v,t)||k*dot(v,n)));
    if(s.some(a=>!a))throw Error("bad tangent sign word");
    out.add(s.join());
   }
  }
 }
 return out;
}
function orientWords6(){
 const I=Array.from({length:6},(_,i)=>i),perm0=a=>!a.length?[[]]:a.flatMap((x,i)=>perm0(a.filter((_,j)=>i!==j)).map(z=>[x,...z])),out=[];
 for(const a of perm0(I.slice(1)))for(let s=0;s<32;s++){
  const p=I.map(i=>i===0?-1:a.indexOf(i)),w=[1,...I.slice(1).map(j=>s>>(j-1)&1?1:-1)],
   d=I.map(i=>I.map(j=>i===j?0:Math.sign(p[j]-p[i])*w[i]*w[j])),
   T=C(I,3).map(([i,j,k])=>d[i][j]===d[j][k]&&d[j][k]===d[k][i]);
  if(T.filter(Boolean).length>=5){
   const Ax=I.map(i=>i===0?[1,0]:[7-2*p[i],1]),order=[0,...a],rr=order.map(i=>Ax[i]).concat(order.map(i=>Ax[i].map(x=>-x))),
    X=rr.map((x,i)=>x.map((y,j)=>y+rr[(i+1)%12][j])),V=X.map(v=>I.map(i=>Math.sign(Ax[i][0]*v[1]-Ax[i][1]*v[0])*w[i]));
   if(V.some(a=>a.includes(0)))throw Error("one sample on ray");
   out.push({d,T,V});
  }
 }
 return out;
}
function g7OrientGate(c,reverse=false){
 const m=c.m,L=bits(m),I=Array.from({length:6},(_,i)=>i),a=I.slice(0,5),word=orientWords6(),K=I.map(i=>L.map((j,k)=>k===i?0:1<<j).reduce((s,x)=>s|x,0)),
  p0=a=>!a.length?[[]]:a.flatMap((x,i)=>p0(a.filter((_,j)=>i!==j)).map(z=>[x,...z])),
  W=C(I.slice(1),2).flatMap(q=>{const a=[0,...q],b=I.filter(j=>!a.includes(j));return p0(b).map(b=>a.concat(b));});
 const sing=[];
 for(const f of I){
  const pos=I.filter(e=>e!==f),J=new Set();
  for(let w=0;w<32;w++){
   const p=pos.reduce((m,e,j)=>w>>j&1?m|1<<e:m,0),r=L.reduce((m,u,k)=>p>>k&1?m|1<<u:m,0);
   if(signedGens(K[f],QF[L[f]],r,K[f]^r).length)J.add(p);
  }
  sing.push(J);
 }
 const posWords=word.filter(o=>{
  const F=c.dates.map(([j,p])=>p.filter(k=>o.T[k])).filter(r=>r.length),m=Array(20).fill(-1);
  if(F.length<5)return false;
  const go=(q,s)=>F[q].some(k=>!s[k]&&(s[k]=1)&&(m[k]<0||go(m[k],s))&&(m[k]=q)>=0);
  let n=0;
  for(const j of F.keys())if(go(j,Array(20).fill(0))&&++n>=5)return true;
  return false;
 });
 const Q=[],FV=K4flowWords(L),pairs=C(I,2);
 for(const {d,T,V}of posWords){
  for(let p=0;p<64;p++){
   const flip=I.map(i=>p>>i&1?1:-1);
   if(!I.every(f=>{
    let m=0;for(const e of I)if(d[e][f]*flip[e]>0)m|=1<<e;
    return sing[f].has(m);
   }))continue;
   if(FV&&!FV.has(pairs.map(([i,j])=>d[i][j]*flip[i]*flip[j]).join()))continue;
   Q.push({d,T,V,flip});
  }
 }
 const out={m,flowWords:FV?.size??null,word:word.length,qual:posWords.length,signed:Q.length,live:[],noQ:0};
 for(const t of reverse?W.slice().reverse():W){
  const U=t.map(i=>L[i]),line=[U.slice(0,3),U.slice(3),...Array.from({length:3},(_,i)=>[U[i],U[3+i]])];
  const Z=line.map(T=>T.reduce((m,j)=>(m|QF[j])>>>0,0)),
   dom=(i,j,s)=>A[j][s>0?0:1].some(f=>!(Z[i]>>>f&1));
  const Q1=Q.filter(({d,V,flip})=>V.some(q=>[0,1,2].every(j=>{
    const a=t[j],b=t[j+3],sg=-d[a][b];
    return q[a]===sg&&q[b]===sg;
  }))&&I.every(e=>{
    const j=t[e],u=Number(e>=3),v=e%3;
    return dom(1-u,L[j],-d[j][t[3*(1-u)+v]]*flip[j])&&
     [0,1,2].every(k=>k===v||dom(2+k,L[j],-d[j][t[3*u+k]]*flip[j]));
  }));
  if(Q1.length)out.live.push([t,Q1.length]);else out.noQ++;
 }
 return out;
}
function orthNormalSpan(K,n){
 const A=[],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),gd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;};
 const reduce=(a)=>{
  for(const [j,b]of A)if(a[j]){
   const [u,v]=[a[j],b[j]],w=a.map((x,k)=>v*x-u*b[k]),g=w.reduce(gd,0);
   a=g?w.map(x=>x/g):w;
  }
  return a;
 };
 for(const z of K){
  const v=reduce(z),j=v.findIndex(Boolean);
  if(j>=0)A.push([j,v]);
 }
 return {rank:A.length,has:w=>reduce(w).every(x=>!x)};
}
function projectW3(Z){
 const I=[[1,0,0],[0,1,0],[0,0,1]],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),
  c=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],X=Z.filter(v=>v.some(Boolean));
 if(!X.length)return I;
 const a=X[0],b=X.find(u=>c(a,u).some(Boolean));
 if(b){const d=c(a,b);return X.some(x=>dot(x,d))?[]:[d];}
 const W=I.map(u=>c(a,u)).filter(x=>x.some(Boolean)),y=W.find(x=>c(x,W[0]).some(Boolean));
 return [W[0],y];
}
function strictChiroWords(N){
 const k=N[0].length,dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),q=new Set(),unit=[-1,1],
  cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 if(!N.length)throw Error("no distinct determinant signs");
 const put=seq=>{const w=N.map(v=>Math.sign(seq.reduce((s,x)=>s||dot(x,v),0)));if(w.includes(0))throw Error("zero angular wall");q.add(w.join());};
 if(k===1){for(const a of unit)put([[a]]);return q;}
 if(k===2){
  for(const a of N)for(const i of unit)for(const j of unit)put([[-a[1]*i,a[0]*i],a.map(x=>j*x)]);
  return q;
 }
 if(k===3){
  const A=[];
  for(const a of N)if(!orthNormalSpan(A,3).has(a))A.push(a);
  if(A.length<3)return strictChiroWords(N.map(n=>A.map(a=>dot(n,a))));
  for(const [a,b]of C(N,2)){
   const r=cross(a,b);if(!r.some(Boolean))continue;
   for(const n of N)if(!dot(n,r)){
    const t=cross(n,r);
    for(const i of unit)for(const j of unit)for(const k of unit)put([r.map(x=>i*x),t.map(x=>j*x),n.map(x=>k*x)]);
   }
  }
 }
 return q;
}
function repeatFlowGate(L,role){
 const S=KflowBasis(L),d=S[0].length,I=[0,1,2,3,4,5],K=Array.from({length:d},(_,i)=>i),
  pairs=C(I,2),N=pairs.map(([i,j])=>C(K,2).map(([a,b])=>S[i][a]*S[j][b]-S[i][b]*S[j][a])),
  Z=N.filter((v,i)=>role[pairs[i][0]]===role[pairs[i][1]]),Q=N.filter((v,i)=>role[pairs[i][0]]!==role[pairs[i][1]]),
  cut=orthNormalSpan(Z,N[0].length);
 if(Q.some(u=>cut.has(u)))return {status:"forcedParallel"};
 if(d===2){
  if(Z.some(z=>z[0]!==0))return {status:"rankTwoRepeatInconsistent"};
  return {status:"exact",words:strictChiroWords(Q),pairs:pairs.filter(([i,j])=>role[i]!==role[j])};
 }
 if(d===3){
  const W=projectW3(Z),Y=Q.map(v=>W.map(u=>u.reduce((s,x,i)=>s+x*v[i],0)));
  if(!W.length||Y.some(v=>!v.some(Boolean)))return {status:"noCommonPlane"};
  return {status:"exact",words:strictChiroWords(Y),pairs:pairs.filter(([i,j])=>role[i]!==role[j])};
 }
 return {status:"higherCycleDim",d};
}

const CertSignedReplay=new Map();
function strictGS(D,Z,P){
 const key=[D,Z,P].join();
 if(CertSignedReplay.has(key))return CertSignedReplay.get(key);
 const J=bits(D),G0=cone(D,REVERSE).filter(r=>!(r[0]&Z)),S=[];
 const all=G0.map(r=>J.map(j=>[BigInt(P>>j&1?1:-1)*stress(j,r[4]),0n,1n]));
 for(let i=0;i<J.length;i++)all.push(J.map((_,j)=>[i===j?-1n:0n,0n,1n]));
 const x=SOL.conicField(all,J.map(()=>rone)),r=x.yes;
 CertSignedReplay.set(key,r);return r;
}
function repeatGroupWord(data,act,word){
 const m=data.whole,L=bits(m),I=[0,1,2,3,4,5],role=L.map(j=>data.low.findIndex(x=>x>>j&1));
 if(role.includes(-1))throw Error("actual H owner missing");
 const F=repeatFlowGate(L,role),c=F.words??null;
 if(F.status!=="higherCycleDim"&&!c)return {m,repeat:data.repeat,flow:F.status,roles:act.map(x=>({...x,W:[]})),possible:0};
 const signs=data.D.map((m,i)=>{
  const G=cone(m).filter(x=>!(x[0]&data.Z[i]));
  return L.map(j=>G.reduce((m,x)=>{const s=stress(j,x[4]);return m|(s>0n?1:s<0n?2:0);},0));
 });
 const aSign=(sg,i,j)=>Boolean(signs[i][j]&(sg>0?1:2));
 const Q=[];
 for(const {d,T,V}of word){
  const P=I.map(i=>[-1,1].filter(s=>I.every(j=>j===role[i]||aSign(s*d[role[i]][j],j,i))));
  if(P.some(x=>!x.length))continue;
  for(const b of P.reduce((G,M)=>G.flatMap(c=>M.map(x=>c.concat(x))),[[]])){
   if(c&&!c.has(F.pairs.map(([i,j])=>d[role[i]][role[j]]*b[i]*b[j]).join()))continue;
   Q.push({d,T,V,b});
  }
 }
 const out={m,repeat:data.repeat,flow:F.status,nFlow:F.words?.size??null,possible:Q.length,roles:[]};
 for(const a of act){
  const t=a.T.map(j=>L.indexOf(j)),ext=a.P;
  const r=t.map(i=>role[i]),key=(i,j,s)=>A[j][s>0?0:1].some(f=>ext[i]>>>f&1),
   M=[],M0=Q.filter(({d,T,V,b})=>V.some(z=>[0,1,2].every(j=>{
    const h=r[j],k=r[j+3],s=-d[h][k];
    return s!==0&&z[h]===s&&z[k]===s;
   }))&&I.every(e=>{
    const u=Number(e>=3),v=e%3,i=t[e],j=L[i],q=b[i],r0=r[e];
    return key(1-u,j,-q*d[r0][r[3*(1-u)+v]])&&[0,1,2].every(w=>w===v||key(2+w,j,-q*d[r0][r[3*u+w]]));
   }));

  const M1=M0.filter(({d,T,V,b})=>I.every(i=>{
   const pos=L.reduce((m,j,k)=>b[k]*d[role[k]][i]>0?m|1<<j:m,0);
   return strictGS(data.D[i],data.Z[i],pos);
  }));
  const W=[...new Set(M1.map(q=>q.T.reduce((m,x,i)=>x?m|1<<i:m,0)))].sort((a,b)=>a-b);

  const P=[...new Set(M1.map(({d,T,b})=>{
   const mask=T.reduce((s,x,i)=>x?s|1<<i:s,0);
   const sign=I.reduce((u,j)=>u+2**(6*j)*I.reduce((v,e)=>b[e]*d[role[e]][j]>0?v|1<<e:v,0),0);
   return mask+","+sign;
  }))].map(w=>w.split(",").map(Number));
  out.roles.push({...a,W,pack:P,nStrict:M1.length});


 }
 return out;
}