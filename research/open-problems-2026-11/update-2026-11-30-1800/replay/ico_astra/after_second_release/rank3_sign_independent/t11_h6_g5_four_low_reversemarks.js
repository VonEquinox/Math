function g5FourReverseMarks(r,n,A,rev,scope='both'){
 const I=[0,1,2,3,4,5],L=I.slice(0,4),T=r.T,tw=C(I,3),tm=tw.map(u=>u.reduce((m,i)=>m|1<<i,0)),
  find=new Map(tm.map((v,i)=>[v,i])),high=r.high.reduce((m,i)=>m|1<<i,0),
  own=I.map(i=>L.filter(e=>r.mode[e]&&r.owner[e]===i)),
  req=I.map(i=>own[i].reduce((s,e)=>(s|(~QF[T[e]]&~r.ext[e].reduce((s,k)=>(s|r.P[k])>>>0,0)))>>>0,0)),
  U0=r.Z,base=r.D.map((d,i)=>{
   let X=G0.get(d);if(!X){X=cone(d,rev);G0.set(d,X);}return X.filter(u=>!(u[0]&U0[i]));
  }),
  hcheck=I.map(()=>new Map()),words=new Map(),Pmemo=new Map(),out=new Map();
 for(const p of n.pack){
  const [tr,h,e,u,Z,W]=p,Dom=Array(30).fill(0);
  for(const [j,C]of W)for(const c of C)Dom[j]|=1<<c;
  const P=I.map(i=>T.reduce((s,j,k)=>s|(Math.floor(h/16**i)>>k&1?1<<j:0),0));
  if(!words.has(tr))words.set(tr,[]);words.get(tr).push({p,Dom,P});
 }
 function allowed(i,z){
  if(hcheck[i].has(z))return hcheck[i].get(z);
  let [o,m]=[0,0];for(const [X,d]of base[i])if(!(X&z)){o=(o|X)>>>0;m|=d;}
  const y=(r.D[i]&~m)||(req[i]&~o)?0:o;hcheck[i].set(z,y);return y;
 }
 function agrees(J,V,Z){
  const mask=V.reduce((t,k)=>t|1<<k,0);
  if(!Pmemo.has(mask))Pmemo.set(mask,[...words].flatMap(([k,v])=>(mask&~k)?[]:v));
  return Pmemo.get(mask).some(({p,Dom,P})=>{
   if(J.some((j,k)=>!(Dom[j]>>V[k]&1)))return false;
   const OO=I.map(i=>{
    let [u,a,b]=[0,0,0];const z=(Z[i]|p[4][i])>>>0;
    for(const [x,dd,s,t]of base[i])if(!(x&z)){u=(u|x)>>>0;a|=s;b|=t;}
    if((P[i]&~a)||((r.D[i]^P[i])&~b)||(req[i]&~u))return 0;
    return u;
   });
   return OO.every(Boolean)&&J.every((j,k)=>tw[V[k]].reduce((s,i)=>(s|OO[i])>>>0,0)===(~QF[j]>>>0));
  });
 }
 const st={geometry:0,compatible:0,matched:0,planar:0,planarCaps:0};
 for(const a of rev?A.slice().reverse():A){
  const [M,mob,...F]=a;if(M&~high)continue;
  const J=bits(M);
  if(!F.length){
   if(scope==='affine')continue;
   st.planar++;
   const G=[];
   for(const p of n.pack){
    const W=p[5].filter(([j])=>M>>j&1);
    if(W.length!==7)continue;
    const A=new Map();
    function aug(i,seen){
     for(const v of W[i][1])if(!seen.has(v)){
      seen.add(v);if(!A.has(v)||aug(A.get(v),seen)){A.set(v,i);return true;}
     }
     return false;
    }
    if(!W.every((_,i)=>aug(i,new Set())))continue;
    G.push(p.slice(0,5).concat([W,p[6]]));
   }
   if(!G.length)continue;
   const x=g5FourMarks(r,{pack:G},rev);
   if(x.status==='cap'){st.planarCaps++;continue;}
   for(const W of x.marks)out.set(JSON.stringify(W),W);
   continue;
  }
  if(scope==='planar')continue;
  st.geometry++;
  const FF=F.map(z=>J.reduce((s,j,k)=>z>>k&1?s:(s|QF[j])>>>0,0)),zero=F.map((_,i)=>I.map(j=>allowed(j,FF[i]))),
   y=F.map((_,i)=>I.filter(j=>zero[i][j]));
  if(y.some(v=>!v.length))continue;
  st.compatible++;
  const V=I.map(()=>-1),N=I.slice().sort((a,b)=>y[a].length-y[b].length||a-b);
  function go(d,M){
   if(d===6){
    const U=J.map((j,h)=>find.get(V.reduce((s,k,i)=>s|(F[k]>>h&1?0:1<<i),0)));
    if(U.some(k=>k===undefined)||new Set(U).size!==7)throw Error('literal trace invariant');
    if(J.some((j,k)=>tw[U[k]].reduce((s,i)=>(s|zero[V[i]][i])>>>0,0)!==((~QF[j])>>>0)))return;
    const Z=I.map(i=>FF[V[i]]);if(!agrees(J,U,Z))return;
    const W=J.map((j,k)=>[j,U[k]]);
    if(!highCompletionG5Four(W,rev).endsWith('Open'))return;
    st.matched++;out.set(JSON.stringify(W),W);return;
   }
   const k=N[d];for(const j of rev?y[k].slice().reverse():y[k])if(!(M>>j&1)){V[j]=k;go(d+1,M|1<<j);}
  }
  go(0,0);
 }
 const marks=[...out].sort((a,b)=>a[0].localeCompare(b[0])).map(x=>x[1]);
 return {status:st.planarCaps?'cap':marks.length?'open':'closed',charts:marks.length,stats:st,marks};
}
