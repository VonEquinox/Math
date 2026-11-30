function g5FourRawAtlas(P,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,4),E=I.slice(0,5),TT=C(I,3),mask=x=>x.reduce((v,i)=>v|1<<i,0),
  star=x=>x.reduce((s,j)=>(s|QF[j])>>>0,0),eps=f=>[Number(f>=3),2+f%3], 
  perm=x=>!x.length?[[]]:x.flatMap((p,i)=>perm(x.slice(0,i).concat(x.slice(i+1))).map(a=>[p,...a])),
  st={},inc=k=>st[k]=(st[k]??0)+1,orbits=rev?P.native.slice().reverse():P.native;
 function eligible(m,D,Z){
  const A=[];
  for(const j of R)if(!(m>>j&1)){
   const F=I.map(i=>supports(D[i],(Z[i]|QF[j])>>>0,rev)),t=(~QF[j])>>>0,
    q=TT.flatMap((U,k)=>U.every(i=>F[i])&&U.reduce((s,i)=>(s|F[i])>>>0,0)===t?[k]:[]);
   if(q.length)A.push([j,q]);
  }
  const M=new Map(),next=(i,S)=>{
   for(const k of A[i][1])if(!S.has(k)){
    S.add(k);
    if(!M.has(k)||next(M.get(k),S)){M.set(k,i);return true;}
   }
   return false;
  };
  return A.some((_,i)=>next(i,new Set())&&M.size>=7)?A:null;
 }
 for(const [L,F]of orbits){
  const m=mask(L),K0=new Map(),out=[];
  for(const B of rev?P.cells.slice().reverse():P.cells){
   const X=B.map(x=>[...new Set(x.flatMap(eps))]),sp=J.filter(i=>B[i].length===2);
   for(const T of perm(L)){
    inc('geometry');
    const C=F.map(U=>U.map(j=>T.indexOf(j))),G=J.map(i=>C.findIndex(x=>x.includes(i)));
    if(C.some(U=>U.length===2&&X[U[0]].some(x=>X[U[1]].includes(x)))){inc('commonExt');continue;}
    if(sp.length&&C.filter(U=>U.length===2).length>1){inc('twoRepeat');continue;}
    const mode=J.map(i=>{
     if(B[i].length===1)return [1];
     if(sp.length===2)return [1,2]; // by the same-direction geometry when both red; mixed blue/red has no reuse and fails commonExt.
     return [0,1,2];
    });
    for(const w of mode.reduce((P,Q)=>P.flatMap(p=>Q.map(q=>p.concat(q))),[[]])){
     const o=C.map(U=>U.some(j=>w[j])?[1]:[0,1]);
     for(const z of o.reduce((P,Q)=>P.flatMap(p=>Q.map(q=>p.concat(q))),[[]])){
      inc('support');
      const A0=C.filter((_,i)=>z[i]);
      const Y=J.map(i=>A0.findIndex(U=>U.includes(i)));
      const D=I.map(i=>m^mask((A0[i]??[]).map(j=>T[j]))),Z=I.map(i=>star((A0[i]??[]).filter(j=>w[j]).map(j=>T[j]))),
       ext=J.map(i=>w[i]?eps(B[i][w[i]-1]):X[i]),xs=E.map(i=>star(J.filter(j=>ext[j].includes(i)).map(j=>T[j]))),
       key=[D.join(),Z.join()].join(';');
      let g=K0.get(key);
      if(!g){g={U:I.map(i=>supports(D[i],Z[i],rev))};K0.set(key,g);}
      if(g.U.some(x=>!x)){inc('shape');continue;}
      if(T.some((j,i)=>ext[i].reduce((s,e)=>(s|~xs[e])>>>0,w[i]?g.U[Y[i]]:0)!==((~QF[j])>>>0))){inc('lowFacet');continue;}
      if(g.H===undefined)g.H=eligible(m,D,Z);
      if(!g.H){inc('highQuota');continue;}
      inc('live');out.push({m,T,D,Z,B,actualLine:C,owner:Y,mode:w,ext,exposure:xs,H:g.H,U:g.U});
     }
    }
   }
  }
  console.log(JSON.stringify({L,rows:out}));
 }
 console.log(JSON.stringify({summary:st}));
}
