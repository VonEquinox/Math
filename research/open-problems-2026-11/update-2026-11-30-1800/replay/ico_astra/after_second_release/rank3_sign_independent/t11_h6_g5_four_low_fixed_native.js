function g5FourFixedNative(r,W0,V0,rev){
 const I=Array.from({length:11},(_,i)=>i),J=I.slice(0,6),L=I.slice(0,4),T=r.T,M=new Set(r.high),
    mask=x=>x.reduce((s,i)=>s|1<<i,0),ep=f=>[6+Number(f>=3),8+f%3],
    low=L.map(i=>mask(r.ext[i].map(x=>6+x).concat(r.mode[i]?[r.owner[i]]:[]))),
    X=r.B.map(B=>[...new Set(B.flatMap(ep))]),p0=J.map(i=>mask(ep(i))),
    C3=C(J,3),idx=new Map(C3.map((x,i)=>[mask(x),i])),
    K0=C(I,3).concat(C(I,4)).filter(u=>u.some(i=>i>=6)?u.some(i=>6<=i&&i<=7)&&u.some(i=>i>=8):u.length===3).map(u=>[mask(u),u]),
    memo=I.map(()=>new Map()),out=[],st={words:r.pack.length,base:0,miss:0,high:0,cross:0,steps:0,mandatory:0,tests:0,fixedSigns:0,fixedMarks:0};
 const beta=Array(30).fill(-1),M0=W0.reduce((s,[j,k])=>{beta[j]=k;return s|1<<k;},0),
  v=V0.map(a=>a.map(x=>x.map(BigInt))),fixed=v.map(a=>a.reduce((s,x,f)=>fz(x)?s:(s|1<<f)>>>0,0)),
  hs=(j,q)=>fs(fa(q[A[j][0][0]],q[A[j][0][1]]),fa(q[A[j][1][0]],q[A[j][1][1]])),
  hf=J.map(i=>T.reduce((s,j,k)=>sg(hs(j,v[i]))>0?s|1<<k:s,0));
 if(v.some((a,i)=>!fixed[i]||R.some(j=>Boolean(r.D[i]>>j&1)===fz(hs(j,a)))))return {status:'shapeFixedPattern',pack:[],stats:st};
 function match(H){
  const M=new Map();
  function aug(i,S){
   for(const v of H[i][1])if(!S.has(v)){
    S.add(v);if(!M.has(v)||aug(M.get(v),S)){M.set(v,i);return true;}
   }
   return false;
  }
  return H.some((_,i)=>aug(i,new Set())&&M.size>=7);
 }
 for(const [t,wH,wE,wU,may=0x3ffff]of rev?r.pack.slice().reverse():r.pack){
  if(M0&~t){st.fixedMarks++;continue;}
  const H=J.map(i=>Math.floor(wH/16**i)%16);
  if(H.some((x,i)=>x!==hf[i])){st.fixedSigns++;continue;}
  const
   P=H.map(m=>T.reduce((s,j,i)=>s|(m>>i&1?1<<j:0),0)),
   E=L.map(e=>I.slice(6).map(i=>X[e].includes(i)?0:wU>>(5*e+i-6)&1?2:wE>>(5*e+i-6)&1?1:-1)),
   sg=L.map(e=>I.map(i=>i<6?!(r.D[i]>>T[e]&1)?0:H[i]>>e&1?1:-1:E[e][i-6]));
  const Z=r.Z.concat(r.exposure),req=Array(30).fill(0),must=Array(30).fill(0);
  function amount(m){
   let n=0;
   for(const i of J)if((m&p0[i])===p0[i])n|=1<<i;
   const B=[8,9,10].filter(i=>m>>i&1).map(i=>i-8);
   if((m&192)!==192||B.length!==2)return n;
   const k=B[0]===1?2:B[1]===2?1:0;
   return n&(may>>(6*k)&63);
  }
  function O(i,z){
   const key=i<6?z+':'+P[i]:z+':'+E.map(r=>r[i-6]).join(),M=memo[i];
   if(M.has(key))return M.get(key);
   let m=0;
   if(i<6){
    m=fixed[i]&z?0:fixed[i];
   }else{
    m=(r.P[i-6]&~z)>>>0;
    if(L.some(e=>{
     const a=E[e][i-6];
     return a&&!(a===2?Q[T[e]]:A[T[e]][a>0?0:1]).some(f=>m>>>f&1);
    }))m=0;
   }
   M.set(key,m);return m;
  }
  const K=K0.filter(([m,C])=>(m>=64||t>>idx.get(m)&1)&&L.every(e=>{
   const S=C.map(i=>sg[e][i]).filter(Boolean);
   return !S.length||S.length>=2&&(S.includes(2)||S.includes(1)&&S.includes(-1));
  })).map(([m,c])=>[m,c,amount(m)]);
  let W=null,bad=false;
  for(;;){
   st.steps++;let change=false;
   if(I.some(i=>!O(i,Z[i]))){st.base++;bad=true;break;}
   const hit=J.map(()=>0),where=J.map(()=>-1),H=[];
   for(const j of rev?R.slice().reverse():R){
    const Q=I.map(i=>O(i,(Z[i]|QF[j])>>>0)),t=(~QF[j])>>>0,e=T.indexOf(j),C=e<0?(beta[j]<0?K:K.filter(([m])=>m===mask(C3[beta[j]]))):K.filter(([m])=>m===low[e]);
    const X=C.filter(([m,v,o])=>!(req[j]&~m)&&!(must[j]&~o)&&v.every(i=>Q[i])&&v.reduce((s,i)=>(s|Q[i])>>>0,0)===t);
    st.tests+=C.length;
    if(!X.length){st.miss++;bad=true;break;}
    const N=X.map(([m])=>m),share=N.reduce((m,x)=>m&x,2047);
    for(const f of J)if(X.some(([,v,o])=>o>>f&1)){hit[f]++;where[f]=j;}
    for(const i of I)if(share>>i&1){
     const r=(Z[i]|QF[j])>>>0;if(r!==Z[i]){Z[i]=r;st.mandatory++;change=true;}
    }
    if(M.has(j)){
     const Q=N.filter(n=>n<64).map(n=>idx.get(n));
     if(Q.length)H.push([j,Q]);
    }
   }
   if(bad)break;
   if(hit.some(i=>i===0)){st.cross++;bad=true;break;}
   for(const i of J)if(hit[i]===1){
    const j=where[i],n=req[j]|p0[i],u=must[j]|1<<i;if(u!==must[j]){must[j]=u;req[j]=n;change=true;}
   }
   if(!match(H)){st.high++;bad=true;break;}
   if(!change){W=H;break;}
  }
  if(!bad)out.push([t,wH,wE,wU,Z,W,req,may,must]);
 }
 return {status:out.length?'open':'terminal',pack:out,stats:st};
}
