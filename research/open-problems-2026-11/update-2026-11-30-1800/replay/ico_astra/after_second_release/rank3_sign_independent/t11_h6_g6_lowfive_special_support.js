function runG6Special(P,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),mask=X=>X.reduce((a,b)=>a|1<<b,0),star=X=>X.reduce((a,b)=>(a|QF[b])>>>0,0),
 bits5=z=>J.filter(i=>z>>i&1),Tp=C(I,3),ext=e=>[Number(e>=3),2+e%3];
 const perm=X=>X.length===0?[[]]:X.flatMap((x,i)=>perm(X.slice(0,i).concat(X.slice(i+1))).map(y=>[x,...y]));
 const out=(x)=>console.log(JSON.stringify(x));const st={};const bump=k=>st[k]=(st[k]??0)+1;
 function high(m,D,Z,q){
  const V=[];
  for(const e of R)if(!(m>>e&1)){
   const target=(~QF[e])>>>0,W=I.map(i=>supports(D[i],(Z[i]|QF[e])>>>0,rev));
   const C=Tp.map((t,j)=>t.every(i=>W[i]!==0)&&t.reduce((u,i)=>(u|W[i])>>>0,0)===target?j:-1).filter(j=>j>=0);
   if(C.length)V.push([e,C]);
  }
  const m0=new Map();
  function aug(i,R){
   for(const t of V[i][1])if(!R.has(t)){
    R.add(t);
    if(!m0.has(t)||aug(m0.get(t),R)){m0.set(t,i);return true;}
   }
   return false;
  }
  for(let i=0;i<V.length;i++)if(aug(i,new Set())&&m0.size>=q)return V;
  return null;
 }
 for(const L of rev?P.slice().reverse():P){
  const m=mask(L),base=KflowBasis(L),forced=C(J,2).filter(([i,j])=>!C([0,1,2],2).some(([a,b])=>base[i][a]*base[j][b]!==base[i][b]*base[j][a])),
   memo=new Map();
  for(const special of [[0,1],[0,3]]){
   const O=[special,...I.filter(x=>!special.includes(x)).map(x=>[x])],X=O.map(r=>[...new Set(r.flatMap(ext))]),Z0=X.map(mask);
   const pairs=C(J,2).filter(([i,j])=>!(Z0[i]&Z0[j])),reuse=[[],...pairs.map(a=>[a]),...C(pairs,2).filter(a=>new Set(a.flat()).size===4)];
   for(const T of perm(L)){
    const M=forced.map(a=>a.map(i=>T.indexOf(L[i])));
    for(const rr of reuse){
     const Q=rr.concat(J.filter(i=>!rr.flat().includes(i)).map(i=>[i])),role=J.map(i=>Q.findIndex(r=>r.includes(i)));
     if(M.some(([i,j])=>role[i]!==role[j]))continue;
     for(const rawH of [0,1]){
      if(!rawH&&Q[role[0]].length>1)continue;
      const G=Q.filter(b=>rawH||!b.includes(0));while(G.length<6)G.push([]);
      for(const mode of rawH?[0,1,2]:[0]){
       bump('tested');
       const jmask=Q[role[0]].map(i=>T[i]),owner=J.map(i=>G.findIndex(r=>r.includes(i))),G0=G.map(a=>a.map(i=>T[i])),
        AM=G0.map(mask),D=AM.map(x=>m^x),Z=G.map(r=>star(r.filter(i=>i||mode>0).map(i=>T[i]))),
        Y=[mode===0?X[0]:ext(O[0][mode-1]),...X.slice(1)],E=J.map(i=>star(J.filter(k=>Y[k].includes(i)).map(k=>T[k])));
       const key=[...D,...Z].join();let H=memo.get(key);
       if(H===undefined){
        const U=D.map((d,i)=>supports(d,Z[i],rev));
        if(!U.every(Boolean))H={reason:'noRootShape'};
        else {const v=high(m,D,Z,6);H=v?{U,V:v}:{reason:'lessThanSixHigh'};}
        memo.set(key,H);
       }
       if(H.reason){bump(H.reason);continue;}
       const U=H.U;
       if(T.some((e,i)=>Y[i].reduce((p,k)=>(p|~E[k])>>>0,i||mode?U[owner[i]]:0)!==((~QF[e])>>>0))){bump('lowFacet');continue;}
       bump('kept');
       out({m,T,special,rawH,mode,groups:AM,owner,cellGroups:O,ext:Y,exposure:E,D,Z,H:H.V,U});
      }
     }
    }
   }
  }
 }
 out({summary:st});
}
