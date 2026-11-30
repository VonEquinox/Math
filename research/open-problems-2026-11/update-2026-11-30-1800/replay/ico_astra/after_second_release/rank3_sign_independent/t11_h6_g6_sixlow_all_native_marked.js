function q6SixNativeMarked(r,s,rev){
 const T=r.T,I=Array.from({length:11},(_,i)=>i),J=I.slice(0,6),E=I.slice(6),U=I.slice(0,5),
  Q0=J.map(e=>Math.max(0,e-1)),TR=C(J,3),mask=x=>x.reduce((s,i)=>s|1<<i,0),
  ep=f=>[6+Number(f>=3),8+f%3],X=r.groups.map(g=>[...new Set(g.flatMap(ep))]),
  H=new Set(s.high),C3=TR.map(mask),ci=new Map(C3.map((m,i)=>[m,i])),
  C0=C(I,3).concat(C(I,4)).filter(K=>{const m=mask(K);return m<64?K.length===3:Boolean(m&192)&&Boolean(m&1792);}).map(K=>[mask(K),K]),
  start=r.Z.concat(r.ext),low=T.map((j,i)=>mask(r.E[i].map(x=>6+x).concat(i>=2||r.mode[i]?[r.owner[i]]:[]))),
  B=I.map(()=>new Map()),poss=[],stats={words:s.words.length,base:0,ratio:0,native:0,high:0,tests:0,mandatory:0,steps:0};
 const markers=r.five.map(([j,i])=>[j,C3[i]]),goals=new Map(T.map((j,i)=>[j,low[i]]).concat(markers)),fc=new Map();
 function face(j,m){
  if(m>=64||goals.has(j))return true;
  const key=j+':'+m;if(fc.has(key))return fc.get(key);
  const V=markers.concat([[j,m]]).sort((a,b)=>a[0]-b[0]),F=g6FaceConstraints(V.map(([j])=>j));
  const y=!F||J.every(i=>F.has(V.reduce((s,[j,m],k)=>m>>i&1?s:s|1<<k,0)));
  fc.set(key,y);return y;
 }
 const absa=x=>x<0n?-x:x,cmp=(x,y)=>{if(!x[0]||!y[0])return x[0]? -1:y[0]?1:0;const z=x[1]*y[0]-x[0]*y[1];return z>0n?1:z<0n?-1:0;};
 function limits(xs){
  let lo=[1n,0n],hi=[0n,1n];
  for(const [a,b]of xs)if(a&&cmp([a,b],lo)>0)lo=[a,b];
  for(const [a,b]of xs)if(b&&cmp([a,b],hi)<0)hi=[a,b];
  // These names are only initialization artifacts: true min/max below.
  let min=null,max=null;
  for(const [a,b]of xs)if(a||b){if(!min||cmp([a,b],min)<0)min=[a,b];if(!max||cmp([a,b],max)>0)max=[a,b];}
  return min?[min,max]:null;
 }
 function bounds(Y){
  let lo=[1n,0n],hi=[0n,1n];
  for(let i=0;i<6;i++)if(Y[i].rg){
   const [x,y]=Y[i].rg;if(cmp(x,lo)>0)lo=x;if(cmp(y,hi)<0)hi=y;
  }
  return !hi[1]||!lo[0]||cmp(lo,hi)>0?null:[lo,hi];
 }
 function match(V){
  const M=new Map();
  function augment(i,X){
   for(const k of V[i][1])if(!X.has(k)){
    X.add(k);if(!M.has(k)||augment(M.get(k),X)){M.set(k,i);return true;}
   }
   return false;
  }
  return V.some((_,i)=>augment(i,new Set())&&M.size>=5);
 }
 for(const [ix,tr,wH,wE,Z0,R0]of rev?s.words.slice().reverse():s.words){
  const Pc=J.map(i=>Math.floor(wH/2**(6*i))%64),
    P=Pc.map(m=>T.reduce((q,j,i)=>m>>i&1?q|1<<j:q,0)),
    Z=J.map(h=>E.map(i=>X[Q0[h]].includes(i)?0:wE>>(5*h+i-6)&1?1:-1)),
    sg=J.map(h=>I.map(i=>i<6?(r.D[i]>>T[h]&1?(Pc[i]>>h&1?1:-1):0):Z[h][i-6]));
  const pos=sg.map(v=>mask(I.filter(i=>v[i]>0))),neg=sg.map(v=>mask(I.filter(i=>v[i]<0)));
  const al=C0.filter(([m,K])=>(m>=64||tr>>ci.get(m)&1)&&J.every(i=>Boolean(m&pos[i])===Boolean(m&neg[i])));
  const ZR=start.map((m,i)=>(m|Z0[i])>>>0);
  function fit(i,z){
   const k=i<6?z+':'+P[i]:z+':'+Z.map(q=>q[i-6]).join(),M=B[i];
   if(M.has(k))return M.get(k);
   let u=0,rg=null;
   if(i<6){
    const V=signedGens(r.D[i],z,P[i],r.D[i]^P[i]);
    u=V.reduce((s,v)=>v.reduce((m,a,f)=>a?(m|1<<f)>>>0:m,s),0);
    if(r.D[i]>>T[0]&1)rg=limits(V.map(v=>[absa(stress(T[0],v)),absa(stress(T[1],v))]));
   }else{
    u=(s.P[i-6]&~z)>>>0;
    if(J.some(e=>Z[e][i-6]&&!A[T[e]][Z[e][i-6]>0?0:1].some(f=>u>>>f&1)))u=0;
   }
   const v={u,rg};M.set(k,v);return v;
  }
  let done=false,W,rr;
  for(;;){
   stats.steps++;
   const C=I.map(i=>fit(i,ZR[i]));
   if(C.some(x=>!x.u)){stats.base++;break;}
   rr=bounds(C);if(!rr){stats.ratio++;break;}
   let change=false,dead=false,J0=[];
   for(const j of rev?R.slice().reverse():R){
    const O=I.map(i=>fit(i,(ZR[i]|QF[j])>>>0)),target=(~QF[j])>>>0,n=T.indexOf(j),
     C=goals.has(j)?al.filter(([m])=>m===goals.get(j)):al;
    const V=C.filter(([m,K])=>K.every(i=>O[i].u)&&K.reduce((s,i)=>(s|O[i].u)>>>0,0)===target&&face(j,m));
    stats.tests+=C.length;
    if(!V.length){stats.native++;dead=true;break;}
    const b=V.reduce((s,[m])=>s&m,2047);
    for(const i of I)if(b>>i&1){
     const v=(ZR[i]|QF[j])>>>0;if(v!==ZR[i]){ZR[i]=v;change=true;stats.mandatory++}
    }
    if(H.has(j)){
     const T=V.flatMap(([m])=>m<64?[ci.get(m)]:[]);
     if(T.length)J0.push([j,T]);
    }
   }
   if(dead)break;
   if(!match(J0)){stats.high++;break;}
   if(!change){done=true;W=J0;break;}
  }
  if(done)poss.push([ix,tr,wH,wE,ZR,W,rr.map(u=>u.map(String))]);
 }
 return {status:poss.length?'open':'terminal',pack:poss,stats};
}
