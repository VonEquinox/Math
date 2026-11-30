
const tagsR5=Array.from({length:11},(_,i)=>(31>>i&1)|((481>>i&1)<<1)|RO.reduce((m,n,g)=>m|((n>>i&1)<<(g+2)),0)),idxR5=Array.from({length:11},(_,i)=>i),poolR5=[0,1,2,3,4].map(g=>idxR5.filter(i=>tagsR5[i]>>g&1)),maskR5=poolR5.map(h55m),memoR5=new Map();
const loSwR5=new Map();
function starR5(m){if(!loSwR5.has(m))loSwR5.set(m,bits(m).reduce((s,j)=>(s|QF[j])>>>0,0));return loSwR5.get(m);}
function layoutR5(m,g){
 if(memoR5.size>380)memoR5.clear();
 const key=[m,g].join();if(memoR5.has(key))return memoR5.get(key);
 const q=pop(m),J=q>2?nativeCycle(m):bits(m),M=new Map();
 for(let p=Math.max(3,q);p<=5;p++){
  const I=Array.from({length:p},(_,i)=>i);
  for(const P of C(I.slice(1),q-1)){
   const V=[0,...P],F=I.map(k=>h55m(V.flatMap((x,j)=>k===x||(k+1)%p===x?[j]:[]))).concat(Array(5-p).fill(0));
   for(const z of perm([0,1,2,3,4])){
    const pr=poolR5[g].flatMap((i,j)=>i&&tagsR5[i]===(1<<g)?[j]:[]);
    if(pr.some((i,k)=>k>0&&z[pr[k-1]]>z[i]))continue;
    let w=65535;
    if(p===5||p===4&&z[0]===4){
     const ids=[1,2,3,4].sort((i,j)=>z[i]-z[j]),s=(1<<(ids[0]-1))|(1<<(ids[2]-1));
     w=(1<<s)|(1<<(15^s));
    }
    const H=z.map(i=>F[i]),Z=H.map(x=>J.reduce((s,j,k)=>x>>k&1?s:(s|QF[j])>>>0,0)),
     S=J.map((j,k)=>[j,H.reduce((s,g,i)=>g>>k&1?s:s|1<<i,0)]);
    if(S.some(([j,m])=>pop(m)!==3))throw Error("wrong true source polygon shape");
    const id=H.join(','),u=M.get(id);M.set(id,[Z,S,w|(u?.[2]??0)]);
   }
  }
 }
 const D=[...M.values()];memoR5.set(key,D);return D;
}


function crossMasks(p,f){
 const P=[512+(f[0]>0?1024:0),512+(f[1]>0?1024:0)],D=[2016,1566];
 // True high A carries raw labels 0..4, true high B carries 0,5..8.
 const M=[2047^31,2047^481];
 for(let i=1;i<=4;i++)if(p>>(i-1)&1)P[1]|=1<<i;
 for(let i=5;i<=8;i++)if(p>>(i-1)&1)P[0]|=1<<i;
 if(P.some(m=>pop(m)<2||pop(m)>4))return null;
 const N=P.map((v,i)=>v^M[i]);
 return {p,P,N,coverage:[0n,0n]};
}
function pSign(w,m){return w.P.every((p,i)=>{
 const pos=m&p,neg=m&w.N[i];return !pos===!neg;
});}
function pCover(w,m){
 const r=[0n,0n];
 for(let h=0;h<2;h++){
  for(const i of idxR5)if((m&w.P[h])>>i&1){
   const left=BigInt(m&w.N[h]);
   r[h]|=left<<BigInt(11*i);
  }
 }
 return r;
}
function atLeastN(g,k){while(g&&k){g&=g-1n;k--;}return !k;}

function exactLowAngles(p,f,ZL){
 for(const v of [1,4]){
  const X=[[0,0],...[0,1,2,3].map(i=>[0,p>>i&1?1:-1]),...[4,5,6,7].map(i=>[p>>i&1?1:-1,0]),[2,2],[2*f[0],v*f[1]]],
   det=(i,j)=>Math.sign(X[i][0]*X[j][1]-X[i][1]*X[j][0]);
  if(!det(9,10))throw Error("projective outsider representatives coincide");
  if(ZL.every(m=>{
   const [i,j,k]=idxR5.filter(i=>m>>i&1),a=det(i,j),b=det(j,k),c=det(k,i);
   return !!a&&a===b&&b===c;
  }))return true;
 }
 return false;
}

const QQPrimes=[8191,10007],QZMem=new Map();
if(QQPrimes.some(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return true;return false;})||QQPrimes[0]*QQPrimes[1]<=2**25)throw Error("bad rank primes");
const qinv=QQPrimes.map(p=>{
 const a=new Int32Array(p);a[1]=1;
 for(let i=2;i<p;i++)a[i]=p-Math.floor(p/i)*a[p%i]%p;
 return a;
});
const qAR=A.map(q=>[q[0].reduce((m,j)=>(m|1<<j)>>>0,0),q[1].reduce((m,j)=>(m|1<<j)>>>0,0)]);
function forceRawQ4(D,Z){
 const key=[D,Z].join();if(QZMem.has(key))return QZMem.get(key);
 const BB=R.filter(j=>!(D>>j&1)),AA=bits(D);
 let s=Z;
 for(let changed=true;changed;){
  changed=false;
  for(const j of BB){
   const [a,b]=qAR[j],d=(s|(!(a&~s)?b:0)|(!(b&~s)?a:0))>>>0;
   if(s!==d){s=d;changed=true;}
  }
 }
 const ret=x=>{if(QZMem.size>45000)QZMem.clear();QZMem.set(key,x);return x;};
 if(AA.some(j=>!((qAR[j][0]|qAR[j][1])&~s)))return ret(null);
 if((s>>>0)===0xffffffff)return ret(null);
 const P=QQPrimes.map((p,h)=>{
  const W=Array(32).fill(null);
  const vec=j=>{
   const a=new Int32Array(32);
   for(const f of A[j][0])if(!(s>>>f&1))a[f]=1;
   for(const f of A[j][1])if(!(s>>>f&1))a[f]=p-1;
   return a;
  };
  const dif=(a)=>{
   for(let i=0;i<32;i++)if(a[i]&&W[i]){
    const v=a[i];a[i]=0;
    for(let j=i+1;j<32;j++)if(W[i][j]){
     const x=(a[j]-v*W[i][j])%p;a[j]=x<0?x+p:x;
    }
   }
   return a;
  };
  for(const j of BB){
   const v=dif(vec(j)),i=v.findIndex(x=>x!==0);
   if(i>=0){
    const q=qinv[h][v[i]];
    for(let k=i;k<32;k++)v[k]=v[k]*q%p;
    W[i]=v;
   }
  }
  return {n:W.filter(Boolean).length,c:AA.map(j=>Number(dif(vec(j)).some(v=>v!==0)))};
 });
 const r=Math.max(...P.map(x=>x.n));
 if(AA.some((_,i)=>Math.max(...P.map(x=>x.n+x.c[i]))===r))return ret(null);
 return ret(s);
}
function gammaQ4Fast(D,Z,rev){
 const s=forceRawQ4(D,Z);
 return s===null?0:restrictedGamma(D,s,rev).allowed;
}
function apr(lo){
 return [0,2].every(k=>E[lo[k]][0]===E[lo[k+1]][1]&&E[lo[k]][1]===E[lo[k+1]][0]);
}
function Q4Sets(Q,lo,g){
 if(!apr(lo))return pureSets55(Q,2,RO,[[lo[0]],[lo[1]],[lo[2],lo[3]]],g);
 const shared=!!(RO[0]&RO[1]&H55Mask[1-g]);
 return Object.fromEntries([2,3,4,5].map(q=>[q,[...Q[q]].filter(m=>K55cuts.every(d=>!shared&&(d>>lo[0]&1)?!!(m&d):pop(m&d)!==1))]));
}
function runQ4(lo,rev=false){
 const Q=nativePlat55(),D0=h55m(lo),R0=RO,W=[{},{}],Sg=[[lo[0]],[lo[1]],[lo[2],lo[3]]],C0=[0,1].map(g=>Q4Sets(Q,lo,g)),
  st={lo,roster:RO,physical:0,rLocal:0,rJoint:0,charts:0,eEmpty:0,fEmpty:0,first:0,second:0,join:0,past:0,any:0},
  P=[],raw4=idxR5.filter(i=>RO[2]>>i&1);
 if(raw4.length!==4||RO.slice(0,2).some(m=>pop(m)!==3))throw Error("bad double low scope");
 const sig=h55SignRosters().out.find(r=>r.roster.join()===RO.join()).sig;
 const ACT=[];
 for(const x of raw4)for(const y of raw4)if(x!==y){
  const ZL=[RO[0],RO[1],RO[2]^(1<<x),RO[2]^(1<<y)],
   L=lo.map((j,i)=>[j,ZL[i]]),
   Z=idxR5.map(i=>lo.reduce((m,j,k)=>ZL[k]>>i&1?(m|QF[j])>>>0:m,0)),
   G=sig.filter(([k,p,f])=>{
    if(k!==4||!exactLowAngles(p,f,ZL))return false;
    const X=[[0,0],...[0,1,2,3].map(i=>[0,p>>i&1?1:-1]),...[4,5,6,7].map(i=>[p>>i&1?1:-1,0]),[1,1],f];
    return ZL.every(m=>[0,1].every(d=>{
     const T=idxR5.filter(i=>m>>i&1).map(i=>X[i][d]);
     return T.every(v=>!v)||(T.some(v=>v>0)&&T.some(v=>v<0));
    }));
   });
  if(G.length)ACT.push({Z,L,G,x,y});
 }
 if(!ACT.length)return {out:{...st,left:0},P};
 for(const g of [0,1])for(const q of [2,3,4,5])W[g][q]=C0[g][q].filter(m=>!(m&D0)).map(m=>{
  const J=q>2?nativeCycle(m):bits(m),A=J.map((j,i)=>starR5(m^((1<<j)|(1<<J[(i+1)%q]))));
  return [m,A.filter(x=>supports(D0,x,rev))];
 });
 const cover=(S,U,K)=>S.every(([j,m])=>{
  const z=K.reduce((u,i)=>m>>i&1?(u|U[i])>>>0:u,0);
  return z===((~QF[j])>>>0);
 });
 for(let q=2;q<=5;q++)for(let r=2;r<=5;r++)if(q+r>=7){
  const act=ACT.map(o=>({...o,W:o.G.flatMap(([k,p,f,a,b])=>{const s=a>=q&&b>=r?crossMasks(p,f):null;return s?[s]:[];})})).filter(o=>o.W.length);
  if(!act.length)continue;
  for(const [a,A]of W[0][q])for(const [b,B]of W[1][r])if(!(a&b)){
   st.physical++;
   if(!A.length||!B.length){st.rLocal++;continue;}
   if(!A.some(x=>B.some(y=>supports(D0,(x|y)>>>0,rev)))){st.rJoint++;continue;}
   const D=[a,b,1<<lo[0],1<<lo[1],(1<<lo[2])|(1<<lo[3])],N=tagsR5.map(x=>D.reduce((u,v,i)=>x>>i&1?u:u|v,0));
   if(G0.size>450){G0.clear();S0.clear();}
   const labels=[0,1,2,3,4];
   for(const {Z,L,W:Gsig,x,y}of act){
    st.charts++;
    if(!gammaQ4Fast(N[10],Z[10],rev)){st.eEmpty++;continue;}
    if(!gammaQ4Fast(N[9],Z[9],rev)){st.fEmpty++;continue;}
    function side(m,i){
     const pool=poolR5[i],J=[];
     for(const [D0,S,t]of layoutR5(m,i)){
      const Z0=D0.map((z,j)=>(z|Z[pool[j]])>>>0),W=Z0.map((z,j)=>supports(N[pool[j]],z,rev));
      if(W.some(v=>!v)||!cover(S,W,labels))continue;
      J.push([Z0,S.map(([j,m])=>[j,h55m(pool.filter((_,i)=>m>>i&1))]),t]);
     }
     return J;
    }
    const A0=side(a,0);if(!A0.length){st.first++;continue;}
    const A1=side(b,1);if(!A1.length){st.second++;continue;}
    for(const [Z0,S0,T0]of A0)for(const [Z1,S1,T1]of A1){
     const Y=Z.slice(),S=S0.concat(S1,L);
     const live=Gsig.filter(w=>(T0>>(w.p&15)&1)&&(T1>>(w.p>>4)&1)&&S.every(([j,m])=>pSign(w,m)))
       .map(w=>({...w,coverage:S.reduce((q,[j,m])=>q.map((v,i)=>v|pCover(w,m)[i]),[0n,0n])}));
     if(!live.length)continue;
     let sign=live;
     poolR5[0].forEach((k,i)=>Y[k]=(Y[k]|Z0[i])>>>0);
     poolR5[1].forEach((k,i)=>Y[k]=(Y[k]|Z1[i])>>>0);
     const U=Y.map((z,i)=>i>=9?gammaQ4Fast(N[i],z,rev):supports(N[i],z,rev));
     if(U.some(v=>!v)||!cover(S,U,idxR5)){st.join++;continue;}
     let have=true;
     for(const j of R)if(!((a|b|D0)>>j&1)){
      const V=Y.map((z,i)=>i>=9?gammaQ4Fast(N[i],(z|QF[j])>>>0,rev):supports(N[i],(z|QF[j])>>>0,rev)),I=idxR5.filter(x=>V[x]);
      if(!cover([[j,2047]],V,idxR5)){have=false;break;}
      const A=C(I,3).concat(C(I,4)).filter(S=>!maskR5.some(m=>S.filter(k=>!(m>>k&1)).length===1)&&cover([[j,h55m(S)]],V,idxR5)).map(h55m);
      sign=sign.filter(w=>{
       const Q=A.filter(m=>pSign(w,m));if(!Q.length)return false;
       for(const m of Q)w.coverage=pCover(w,m).map((x,i)=>x|w.coverage[i]);
       return true;
      });
      if(!sign.length){have=false;break;}
     }
     if(!have||!sign.some(w=>w.coverage.every(x=>atLeastN(x,7)))){st.past++;continue;}
     P.push([a,b,lo,Y,N,S,poolR5[0],poolR5[1],maskR5]);
    }
   }
  }
 }
 const J=[...new Map(P.map(x=>[JSON.stringify(x),x])).values()];
 return {out:{...st,rawLeft:P.length,left:J.length},P:J};
}