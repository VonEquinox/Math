const G6face=new Map();
function g6FaceConstraints(J){
 const key=J.join();if(G6face.has(key))return G6face.get(key);
 const A=J.map(j=>q0[j]),I=J.map((_,i)=>i),f0=(1<<J.length)-1,z0=new Set([0,f0]);let full=false;
 for(const [i,j,k]of C(I,3)){
  const n=cross(diff(A[j],A[i]),diff(A[k],A[i]));
  const sg=A.map(x=>sign(dot(n,diff(x,A[i]))));
  if(sg.every(x=>!x))continue;
  full=true;
  if(!(sg.includes(1)&&sg.includes(-1))){
   const m=sg.reduce((w,x,i)=>x?w:w|1<<i,0);
   z0.add(m);
  }
 }
 if(!full){G6face.set(key,null);return null;}
 for(let more=true;more;){
  const X=[...z0],old=z0.size;
  for(const a of X)for(const b of X)z0.add(a&b);
  more=z0.size!==old;
 }
 if(G6face.size>125000)G6face.clear();
 G6face.set(key,z0);return z0;
}
function runG6NativeFace(xlist,ylist,rev,limit,budget){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),tr=C(I,3),N=J.map(i=>[Number(i>=3),2+i%3]),
  key=x=>[x.m,x.T.join(),x.groups.join()].join(';'),Y=new Map(ylist.filter(x=>x.result==='open').map(x=>[key(x),x]));
 const amounts={};const add=k=>amounts[k]=(amounts[k]??0)+1;
 for(const x of rev?xlist.slice().reverse():xlist){
  const z=Y.get(key(x));if(!z)continue;
  const {m,T,D,Z,groups}=x,role=T.map(e=>groups.findIndex(u=>u>>e&1)),R=D.map((d,i)=>cone(d,rev).filter(a=>!(a[0]&Z[i]))),
   target=x.H.filter(([j])=>z.high.includes(j)),P=J.map(g=>T.reduce((s,e,j)=>N[j].includes(g)?(s|QF[e])>>>0:s,0)),
   varj=J.flatMap(i=>R0.filter(f=>!(P[i]>>>f&1)).map(f=>[i,f])),ex=J.map(()=>0),rq=I.map(()=>0);
  for(const i of z.allowed){const [g,f]=varj[i];ex[g]=(ex[g]|1<<f)>>>0;}
  T.forEach((e,j)=>{const [a,b]=N[j];rq[role[j]]=(rq[role[j]]|(~QF[e]&~(ex[a]|ex[b])))>>>0;});
  const DB=I.map(()=>new Map());
  function data(i,s){
   if(DB[i].has(s))return DB[i].get(s);
   let u=0,P=0,N=0;
   for(const [f,d,p,n]of R[i])if(!(f&s)){u=(u|f)>>>0;P|=p;N|=n;}
   const y=(rq[i]&~u)||(P|N)!==D[i]?null:{u,p:D[i]&~P,n:D[i]&~N};
   DB[i].set(s,y);return y;
  }
  const start=I.map(i=>data(i,0));
  if(start.some(x=>!x)){add('base');continue;}
  const pack=x.pack.filter(w=>I.every(i=>!(w[1][i]&start[i].p)&&!((D[i]^w[1][i])&start[i].n)));
  const Targ=tr.map((_,i)=>target.filter(([,s])=>s.includes(i)).map(([j])=>j));
  const Sg=new Map();
  for(let i=0;i<pack.length;i++){
   const [m,s]=pack[i],T=bits(m).filter(j=>Targ[j].length);
   for(const q of C(T,6)){
    const Q=q.reduce((s,k)=>s|1<<k,0);
    if(!Sg.has(Q))Sg.set(Q,[]);
    Sg.get(Q).push(i);
   }
  }
  const c={tests:0,range:0,rank:0,quota:0,cover:0,strict:0},out=[];
  function geometry(K){
   if(K.length<4)return true;
   const S=K.slice().sort((a,b)=>a[0]-b[0]);
   const F=g6FaceConstraints(S.map(x=>x[0]));
   if(!F)return true;
   const mask=(1<<S.length)-1;
   return I.every(i=>{const m=S.reduce((s,[j,t],k)=>tr[t].includes(i)?s:s|1<<k,0);return m!==mask&&F.has(m);});
  }
  function strictAll(S,P,V){
   const mask=S.map((j,i)=>j),s=(i,p)=>signedGens(D[i],(Z[i]|P[i])>>>0,p,D[i]^p).reduce((u,v)=>v.reduce((s,x,i)=>x?(s|1<<i)>>>0:s,u),0);
   for(const k of V){
    const W=I.map(i=>s(i,pack[k][1][i]));
    if(W.some((w,i)=>!w||(rq[i]&~w)))continue;
    if(S.every(([e,t])=>tr[t].reduce((m,i)=>(m|W[i])>>>0,0)===((~QF[e])>>>0)))return true;
   }
   return false;
  }
  class Cap extends Error{}
  function go(S,Js,K,Z0,W,V){
   if(!K.length){
    if(strictAll(S,Z0,V))out.push(S);
    else c.strict++;
    if(out.length>limit)throw new Cap();
    return;
   }
   const g=K[0],I0=tr[g];
   for(const j of rev?Targ[g].slice().reverse():Targ[g]){
    if(Js>>j&1)continue;
    if(++c.tests>budget)throw new Cap();
    const A=S.concat([[j,g]]);
    if(!geometry(A)){c.rank++;continue;}
    const F=Z0.slice(),G=W.slice();
    for(const i of I0){F[i]=(F[i]|QF[j])>>>0;G[i]=data(i,F[i]);}
    if(G.some(x=>!x)){c.range++;continue;}
    const S0=V.filter(k=>I0.every(i=>!(G[i].p&pack[k][1][i])&&!((D[i]^pack[k][1][i])&G[i].n)));
    if(!S0.length){c.quota++;continue;}
    if(A.some(([j,t])=>tr[t].reduce((m,i)=>(m|G[i].u)>>>0,0)!==((~QF[j])>>>0))){c.cover++;continue;}
    go(A,Js|1<<j,K.slice(1),F,G,S0);
   }
  }
  let status;
  try{
   for(const [q,b]of rev?[...Sg].reverse():Sg){
    const J=bits(q).sort((a,b)=>Targ[a].length-Targ[b].length||a-b);
    go([],0,J,I.map(()=>0),start,b);
   }
   status=out.length?'open':'closed';
  }catch(e){if(!(e instanceof Cap))throw e;status='cap';}
  add(status);
  console.log(JSON.stringify({m,T,groups,packCount:pack.length,circuitSets:Sg.size,status,ct:c,n:out.length,found:status==='cap'?[]:out}));
  if(CSG.size>45000)CSG.clear();
 }
 console.log(JSON.stringify({summary:amounts}));
}