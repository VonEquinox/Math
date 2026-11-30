function g6SixOutside(P,rev,emit,offset=0,mod=1,STOP=()=>false){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),C3=C(I,3),mask=x=>x.reduce((s,i)=>s|1<<i,0),
  ep=f=>[Number(f>=3),2+f%3],planeOf=I.map(i=>i<2?0:i-1),modeTable=[[1,2],[2,1],[0,1],[0,2],[1,0],[2,0]],
  star=x=>x.reduce((s,j)=>(s|QF[j])>>>0,0),perm=x=>x.length===0?[[]]:x.flatMap((u,i)=>perm(x.slice(0,i).concat(x.slice(i+1))).map(q=>[u,...q]));
 function qHigh(m,D,Z){
  const X=[];
  for(const j of R)if(!(m>>j&1)){
   const F=I.map(i=>supports(D[i],(Z[i]|QF[j])>>>0,rev)),target=(~QF[j])>>>0,
    C=C3.map((K,k)=>K.every(i=>F[i])&&K.reduce((s,i)=>(s|F[i])>>>0,0)===target?k:-1).filter(i=>i>=0);
   if(C.length)X.push([j,C]);
  }
  const M=new Map();
  function augment(j,S){
   for(const i of X[j][1])if(!S.has(i)){
    S.add(i);if(!M.has(i)||augment(M.get(i),S)){M.set(i,j);return true;}
   }
   return false;
  }
  return X.some((_,j)=>augment(j,new Set())&&M.size>=5)?X:null;
 }
 const sum={},asc=rev?Object.entries(P).reverse():Object.entries(P);
 let count=0;
 for(const [side,A0]of asc){
  const special=side==='red'?[0,1]:[0,3],groups=[special,...I.filter(i=>!special.includes(i)).map(i=>[i])],
   X=groups.map(a=>[...new Set(a.flatMap(ep))]),XX=X.map(mask),reuse=[[],...C(J,2).filter(([i,j])=>!(XX[i]&XX[j])).map(a=>[a])];
  for(const [L,p,forced]of rev?A0.slice().reverse():A0){
   if(count++%mod!==offset)continue;
   if(STOP())return {stopped:true,summary:sum};
   const st={},m=mask(L),memo=new Map(),rows=[];
   const inc=k=>{st[k]=(st[k]??0)+1;sum[k]=(sum[k]??0)+1;};
   for(const B of perm(L.filter(j=>!p.includes(j)))){
    const T=p.concat(B),lbs=I.map(i=>planeOf[i]);
    for(const rr of reuse){
     const roles=rr.concat(J.filter(i=>!rr.flat().includes(i)).map(i=>[i])),role=J.map(i=>roles.findIndex(q=>q.includes(i))),wh=I.map(j=>role[lbs[j]]);
     inc('layout');
     if(forced.some(Q=>!Q.every(j=>role[planeOf[T.indexOf(j)]]===role[planeOf[T.indexOf(Q[0])]]))){inc('coflow');continue;}
     const D=I.map(i=>m^mask(T.filter((j,k)=>wh[k]===i)));
     for(const mode of modeTable){
      inc('marked');
      const E=I.map(i=>i>=2?X[lbs[i]]:mode[i]===0?X[0]:ep(special[mode[i]-1])),
       use=I.map(i=>i>=2||mode[i]>0),Z=I.map(i=>star(T.filter((j,k)=>wh[k]===i&&use[k]))),
       ext=J.map(i=>star(T.filter((j,k)=>E[k].includes(i))));
      let root=memo.get(D.join()+';'+Z.join());
      if(root===undefined){
       const U=I.map(i=>supports(D[i],Z[i],rev));
       root={U};memo.set(D.join()+';'+Z.join(),root);
      }
      if(root.U.some(s=>!s)){inc('gamma');continue;}
      if(T.some((j,i)=>E[i].reduce((s,k)=>(s|~ext[k])>>>0,use[i]?root.U[wh[i]]:0)!==((~QF[j])>>>0))){inc('lowFacet');continue;}
      if(root.H===undefined)root.H=qHigh(m,D,Z);
      if(!root.H){inc('high');continue;}
      inc('kept');
      if(emit)rows.push({m,T,special,nativePair:p,mode,D,Z,ext,E,groups,owner:wh,H:root.H,U:root.U});
     }
    }
   }
   console.log(JSON.stringify({side,L,p,stat:st,rows}));
   if(G0.size>1200){G0.clear();S0.clear();}
  }
 }
 return {summary:sum};
}
