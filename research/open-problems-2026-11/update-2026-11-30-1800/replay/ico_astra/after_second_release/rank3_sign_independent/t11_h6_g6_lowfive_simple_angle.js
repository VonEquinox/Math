function coflowGateG6(L,role){
 const K0=KflowBasis(L),d=K0[0].length,J=L.map((_,i)=>i),K=Array.from({length:d},(_,i)=>i),pairs=C(J,2);
 if(d!==2&&d!==3)throw Error('five-edge corpus cycle dimension');
 const N=pairs.map(([i,j])=>C(K,2).map(([a,b])=>K0[i][a]*K0[j][b]-K0[i][b]*K0[j][a])),
  Z=N.filter((_,i)=>role[pairs[i][0]]===role[pairs[i][1]]),Q=N.filter((_,i)=>role[pairs[i][0]]!==role[pairs[i][1]]),S0=orthNormalSpan(Z,N[0].length);
 if(Q.some(v=>S0.has(v)))return null;
 const P=pairs.filter(([i,j])=>role[i]!==role[j]);
 if(d===2){
  if(Z.some(v=>v[0]))return null;
  return {P,W:strictChiroWords(Q)};
 }
 const B=projectW3(Z),V=Q.map(v=>B.map(w=>w.reduce((s,x,i)=>s+x*v[i],0)));
 return B.length&&!V.some(v=>!v.some(Boolean))?{P,W:strictChiroWords(V)}:null;
}
function runG6Angle(T,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,5),K=I.slice(0,3),words=orientWords6().filter(x=>x.T.filter(Boolean).length>=6);
 const st={};const bump=k=>st[k]=(st[k]??0)+1;
 const fsign=(u,j,s)=>A[j][s>0?0:1].some(f=>u>>>f&1);
 const psgn=(D,Z,j,rev=false)=>cone(D,rev).filter(r=>!(r[0]&Z)).reduce((p,r)=>p|(stress(j,r[4])>0n?1:stress(j,r[4])<0n?2:0),0);
 const memo=new Map();
 for(const r of rev?T.slice().reverse():T){
  const {m,T,groups,D,Z,H}=r;const L=bits(m),owner=e=>groups.findIndex(s=>s>>e&1),role=L.map(owner),C0=coflowGateG6(L,role);
  if(!C0){bump('coflow');continue;}
  const ckey=[m,...groups].join();let G=memo.get(ckey);
  if(!G){
   G=D.map((d,k)=>{
    const v=cone(d,rev).filter(r=>!(r[0]&Z[k]));
    return L.map(j=>v.reduce((p,r)=>p|(stress(j,r[4])>0n?1:stress(j,r[4])<0n?2:0),0));
   });
   memo.set(ckey,G);
  }
  const X=J.map(i=>[Number(i>=3),i%3]),ix=(x,y)=>x*3+y,
    ext=J.map(i=>T.reduce((q,e,j)=>{
      const [x,y]=X[j];return i===x||i===2+y?(q|QF[e])>>>0:q;
    },0)),
    rr=T.map(owner),low=N=>L.indexOf(T[N]),W=[];
  function match(w){
   const m=new Map(),dfs=(j,X)=>{
    for(const x of H[j][1])if(w[x]&&!X.has(x)){
     X.add(x);
     if(!m.has(x)||dfs(m.get(x),X)){m.set(x,j);return true;}
    }
    return false;
   };
   return H.some((_,j)=>dfs(j,new Set())&&m.size>=6);
  }
  for(const {d,T:t,V} of words){
   if(!match(t))continue;
   if(!V.some(v=>[0,1].every(j=>{
     const a=rr[j],b=rr[j+3],s=-d[a][b];return s!==0&&v[a]===s&&v[b]===s;
   })))continue;
   const O=L.map((e,j)=>[-1,1].filter(b=>{
    const h=role[j],a=T.indexOf(e),[x,y]=X[a];
    if(!I.every(i=>i===h||(G[i][j]&(b*d[h][i]>0?1:2))))return false;
    for(let k=0;k<2;k++)if(k!==x){
     const f=ix(k,y);if(f<5&&!fsign((~ext[k])>>>0,e,-b*d[h][rr[f]]))return false;
    }
    for(let k=0;k<3;k++)if(k!==y){
     const f=ix(x,k);if(f<5&&!fsign((~ext[2+k])>>>0,e,-b*d[h][rr[f]]))return false;
    }
    return true;
   }));
   if(O.some(S=>!S.length))continue;
   for(const b of O.reduce((x,y)=>x.flatMap(z=>y.map(q=>z.concat(q))),[[]])){
    if(!C0.W.has(C0.P.map(([i,j])=>b[i]*b[j]*d[role[i]][role[j]]).join()))continue;
    const sg=I.map(i=>L.reduce((x,j,k)=>b[k]*d[role[k]][i]>0?x|1<<j:x,0));
    if(D.some((x,i)=>!strictGS(x,Z[i],sg[i])))continue;
    W.push([t.reduce((s,x,i)=>x?s|1<<i:s,0),sg]);
   }
  }
  if(!W.length){bump('none');continue;}
  bump('kept');
  const pack=[...new Set(W.map(JSON.stringify))].map(JSON.parse);
  console.log(JSON.stringify({...r,pack},(k,v)=>typeof v==='bigint'?v.toString():v));
 }
 console.log(JSON.stringify({summary:st}));
}
