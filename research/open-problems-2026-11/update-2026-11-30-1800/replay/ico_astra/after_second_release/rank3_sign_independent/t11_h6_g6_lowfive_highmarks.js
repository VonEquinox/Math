function runG6HighMarks(U,W,rev,limit){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),p=C(I,3),N=J.map(i=>[Number(i>=3),2+i%3]),
  k=x=>[x.m,x.T.join(),x.groups.join()].join(';'),B=new Map(W.filter(x=>x.result==='open').map(x=>[k(x),x]));
 const cnt={};const tt=x=>cnt[x]=(cnt[x]??0)+1;
 for(const r of rev?U.slice().reverse():U){
  const b=B.get(k(r));if(!b)continue;
  const L=bits(r.m),{m,T,D,Z,pack}=r,H=r.H.filter(([j])=>b.high.includes(j));
  const owner=T.map(j=>r.groups.findIndex(x=>x>>j&1)),
   ext=J.map(i=>T.reduce((q,e,j)=>N[j].includes(i)?(q|QF[e])>>>0:q,0)),
   vars=J.flatMap(i=>R0.filter(f=>!(ext[i]>>>f&1)).map(f=>[i,f])),X=J.map(()=>0);
  for(const i of b.allowed){const [g,f]=vars[i];X[g]=(X[g]|1<<f)>>>0;}
  const req=I.map(()=>0);
  T.forEach((j,i)=>{
   const [a,b]=N[i];req[owner[i]]=(req[owner[i]]|((~QF[j])&~(X[a]|X[b])))>>>0;
  });
  const G=D.map((d,i)=>cone(d,rev).filter(x=>!(x[0]&Z[i]))),C0=H.flatMap(([j,T])=>T.map(k=>[j,k])),
   DB=(i,z)=>{
    let mask=0,pos=0,neg=0;
    for(const s of G[i])if(!(s[0]&z)){mask=(mask|s[0])>>>0;pos|=s[2];neg|=s[3];}
    return req[i]&~mask || (pos|neg)!==D[i] ? null : {m:mask,n:D[i]&~neg,p:D[i]&~pos};
   },mm=I.map(()=>new Map());
  function lookup(i,z){let q=mm[i].get(z);if(q===undefined){q=DB(i,z);mm[i].set(z,q);}return q;}
  const opts=I.map(i=>lookup(i,0));
  if(opts.some(q=>!q)){tt('base');continue;}
  const A0=C0.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);if(rev)A0.reverse();
  const possible=[...pack.keys()].filter(t=>I.every(i=>!(opts[i].p&pack[t][1][i])&&!(opts[i].n&(D[i]^pack[t][1][i]))));
  let tests=0,found=[];
  class Overflow extends Error{}
  const go=(S,R,Q,V,Y)=>{
   const d=6-S.length;
   if(!d){found.push(S.map(i=>A0[i])); if(found.length>limit)throw new Overflow();return;}
   if(new Set(R.map(i=>A0[i][0])).size<d||new Set(R.map(i=>A0[i][1])).size<d)return;
   R.forEach((k,t)=>{
    const [j,s]=A0[k],J0=Y.filter(i=>pack[i][0]>>s&1);
    if(!J0.length)return;
    if(++tests>1000000)throw new Overflow();
    const Z=Q.slice(),W=V.slice();
    for(const i of p[s]){
     Z[i]=(Z[i]|QF[j])>>>0;W[i]=lookup(i,Z[i]);if(!W[i])return;
    }
    const Y1=J0.filter(t=>I.every(i=>!(W[i].p&pack[t][1][i])&&!(W[i].n&(D[i]^pack[t][1][i]))));
    if(!Y1.length)return;
    const A=S.concat(k);
    for(const i of A){const [j,x]=A0[i];if(p[x].reduce((q,i)=>(q|W[i].m)>>>0,0)!==((~QF[j])>>>0))return;}
    go(A,R.slice(t+1).filter(i=>A0[i][0]!==j&&A0[i][1]!==s&&Y1.some(k=>pack[k][0]>>A0[i][1]&1)),Z,W,Y1);
   });
  };
  let status;
  try{go([],A0.map((_,i)=>i),I.map(()=>0),opts,possible);status=found.length?'open':'closed';}
  catch(e){if(!(e instanceof Overflow))throw e;status='cap';}
  tt(status);
  console.log(JSON.stringify({m,T,groups:r.groups,tests,marks:found.length,status,found:status==='cap'?[]:found}));
 }
 console.log(JSON.stringify({summary:cnt}));
}