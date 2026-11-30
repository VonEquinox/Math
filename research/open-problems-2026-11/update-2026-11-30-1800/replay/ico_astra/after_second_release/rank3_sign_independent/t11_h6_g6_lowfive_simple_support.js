function normG6(m){return (~m)>>>0;}
function runG6(P,rev){
 const J=[0,1,2,3,4],I=[0,1,2,3,4,5],T0=C(I,3),maskL=L=>L.reduce((a,b)=>a|1<<b,0),S=rev?P.slice().reverse():P;
 const cell=J.map(i=>[Number(i>=3),i%3]),pi=J.flatMap(i=>J.filter(j=>i<j&&cell[i][0]!==cell[j][0]&&cell[i][1]!==cell[j][1]).map(j=>[i,j]));
 const reps=[[],...pi.map(q=>[q]),...C(pi,2).filter(v=>new Set(v.flat()).size===4)];
 const perm=(U)=>U.length===0?[[]]:U.flatMap((w,i)=>perm(U.slice(0,i).concat(U.slice(i+1))).map(a=>[w,...a]));
 const SGet=(X,a)=>X.reduce((p,b)=>(p|QF[b])>>>0,0);
 function feasibleHigh(m,gr,D,Z,q){
  const L=bits(m),V=[];
  for(const z of R)if(!(m>>z&1)){
   const W=I.map(i=>supports(D[i],(Z[i]|QF[z])>>>0,rev)),p=normG6(QF[z]),Arr=[];
   T0.forEach((t,j)=>{
    if(t.every(i=>W[i])&&t.reduce((p,i)=>(p|W[i])>>>0,0)===p)Arr.push(j);
   });
   if(Arr.length)V.push([z,Arr]);
  }
  const M=new Map();
  const dfs=(j,done)=>{
   for(const i of V[j][1])if(!done.has(i)){
    done.add(i);
    if(!M.has(i)||dfs(M.get(i),done)){M.set(i,j);return true;}
   }
   return false;
  };
  for(let i=0;i<V.length;i++)if(dfs(i,new Set())&&M.size>=q)return V;
  return null;
 }
 const ST={};const all=[];
 const inc=k=>ST[k]=(ST[k]??0)+1;
 for(const L of S){
  const m=maskL(L),B=KflowBasis(L),C0=B.map((v,i)=>B.map((w,j)=>!C(Array.from({length:v.length},(_,k)=>k),2).some(([a,b])=>v[a]*w[b]!==v[b]*w[a]))),out=[];
  const memo=new Map();
  for(const T of perm(L)){
   if(T[0]>T[1])continue;
   const E=Array.from({length:5},(_,g)=>T.filter((e,i)=>g<2?g===cell[i][0]:g===2+cell[i][1]));
   const XT=E.map(SGet);
   for(const Z0 of reps){
    inc("chart");
    const grp=Z0.map(K=>K.map(i=>T[i]));
    T.forEach((e,i)=>{if(!Z0.flat().includes(i))grp.push([e]);});
    grp.sort((x,y)=>maskL(x)-maskL(y));
    while(grp.length<6)grp.push([]);
    const own=L.map(e=>grp.findIndex(v=>v.includes(e)));
    if(C0.some((xx,i)=>xx.some((e,j)=>e&&own[i]!==own[j]))){inc("forcedSeries");continue;}
    const key=grp.map(maskL).join();
    let M=memo.get(key);
    if(!M){
     const D=grp.map(g=>m^maskL(g)),Z=grp.map(SGet),U=D.map((d,i)=>supports(d,Z[i],rev));
     if(U.some(x=>!x)){M={why:"noRootShape"};}
     else{
      const H=feasibleHigh(m,grp,D,Z,6);
      M=H?{why:null,D,Z,U,H}:{why:"highNoSix"};
     }
     memo.set(key,M);
    }
    if(M.why){inc(M.why);continue;}
    if(T.some((e,i)=>{
       const k=own[L.indexOf(e)],j=cell[i];
       return ((M.U[k]|normG6(XT[j[0]])|normG6(XT[2+j[1]]))>>>0)!==normG6(QF[e]);
    })){inc("lowMissingFacet");continue;}
    inc("kept");out.push({m,T,groups:grp.map(maskL),...M});
   }
  }
  console.log(JSON.stringify({L,kept:out.length,rows:out}));
 }
 console.log(JSON.stringify({summary:ST}));
}
