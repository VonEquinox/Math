function g6SpecialHighMarks(r,outer,rev){
 const J=[0,1,2,3,4,5],T=r.T,K=C(J,3),I=J.slice(0,5),S0=new Map(),out=new Map(),ST={tested:0,quota:0,rank:0,cover:0,groups:0,private:0},
  ckey=x=>x.map(y=>y.join()).sort().join('/');
 function geom(W){
  if(W.length<4)return true;
  const X=W.slice().sort((a,b)=>a[0]-b[0]),F=g6FaceConstraints(X.map(x=>x[0]));
  if(!F)return true;
  const full=(1<<X.length)-1;
  return J.every(i=>{const m=X.reduce((s,[j,v],k)=>K[v].includes(i)?s:s|1<<k,0);return m!==full&&F.has(m);});
 }
 class Cap extends Error{}
 const keys=new Set();
 let stopped=false;
 try{
 for(const [t,P,u,zero,W,req]of rev?r.pack.slice().reverse():r.pack){
  const lk=[P.join(),zero.join(),JSON.stringify(W)].join(';'); 
  if(keys.has(lk))continue;keys.add(lk);ST.groups++;
  const A0=K.map((_,i)=>W.filter(([j,w])=>w.includes(i)).map(([j])=>j)),
   PH=I.map(i=>(outer.P[i]&~zero[6+i])>>>0),rq=J.map(()=>0);
  for(const i of I)if(i||r.mode){
   const k=r.owner[i],s=r.ext[i].reduce((s,j)=>s|PH[j],0);
   rq[k]=(rq[k]|(~QF[T[i]]&~s))>>>0;
  }
  const V=J.map(i=>new Map());
  function look(i,z){
   if(V[i].has(z))return V[i].get(z);
   const k=[r.D[i],z,P[i]].join(),f=S0.get(k)??signedGens(r.D[i],z,P[i],r.D[i]^P[i]).reduce((s,v)=>v.reduce((x,u,j)=>u?(x|1<<j)>>>0:x,s),0);
   S0.set(k,f);const s=rq[i]&~f?0:f;V[i].set(z,s);return s;
  }
  const base=J.map(i=>look(i,zero[i]));if(base.some(s=>!s)){ST.private++;continue;}
  function assign(S,q,X,F,U){
   if(q===6){
    const k=ckey(S);if(!out.has(k))out.set(k,S.slice().sort((a,b)=>a[0]-b[0]));
    if(out.size>25000)throw new Cap();
    return;
   }
   const e=X[q];
   for(const j of rev?A0[e].slice().reverse():A0[e]){
    if(U>>j&1)continue;
    if(++ST.tested>10000000)throw new Cap();
    const N=S.concat([[j,e]]);
    if(!geom(N)){ST.rank++;continue;}
    const Y=F.slice(),B=q0Dummy.slice();
    for(const i of K[e])Y[i]=(Y[i]|QF[j])>>>0;
    for(const i of J)B[i]=look(i,Y[i]);
    if(B.some(s=>!s)){ST.private++;continue;}
    if(N.some(([j,e])=>K[e].reduce((s,i)=>(s|B[i])>>>0,0)!==((~QF[j])>>>0))){ST.cover++;continue;}
    assign(N,q+1,X,Y,U|1<<j);
   }
  }
  const q0Dummy=J.map(()=>0),types=K.flatMap((_,i)=>A0[i].length?[i]:[]);
  for(const x of C(types,6)){
   const X=x.slice().sort((a,b)=>A0[a].length-A0[b].length||a-b);
   assign([],0,X,zero,0);
  }
 }
 }catch(e){if(!(e instanceof Cap))throw e;stopped=true;}
 const r0=stopped?'cap':out.size?'open':'closed';
 if(CSG.size>47000)CSG.clear();
 return {status:r0,charts:out.size,ct:ST,marks:r0==='open'?[...out.values()]:[]};
}