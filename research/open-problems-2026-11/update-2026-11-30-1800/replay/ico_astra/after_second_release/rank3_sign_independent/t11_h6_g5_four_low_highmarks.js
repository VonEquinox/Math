function g5FourMarks(r,n,rev){
 const I=[0,1,2,3,4,5],J=I.slice(0,4),J5=I.slice(0,5),TT=C(I,3),T=r.T,D=r.D,
   number=u=>u.reduce((s,i)=>s|1<<i,0),tm=TT.map(number),out=new Map(),N=new Set(),
   st={tests:0,geometry:0,star:0,cover:0,planarRank:0,match:0,patterns:0,defectTypes:0};
 const memo=I.map(()=>new Map());
 function allow(i,z,P){
  const k=z+':'+P[i],M=memo[i];if(M.has(k))return M.get(k);
  let V=G0.get(D[i]);if(!V){V=cone(D[i],rev);G0.set(D[i],V);}
  let u=0,a=0,b=0;
  for(const [x,c,y,z0]of V)if(!(x&z)){u=(u|x)>>>0;a|=y;b|=z0;}
  const x=(P[i]&~a)||((D[i]^P[i])&~b)?0:u;M.set(k,x);return x;
 }
 function prefix(W){
  if(W.length<4)return true;
  const t=W.slice().sort((a,b)=>a[0]-b[0]),F=g6FaceConstraints(t.map(([j,k])=>j));if(!F)return true;
  const b=(1<<t.length)-1;
  return I.every(i=>{
   const m=t.reduce((s,[j,k],h)=>tm[k]>>i&1?s:s|1<<h,0);
   return m!==b&&F.has(m);
  });
 }
 function peel(W,U,Rq,tr){
  if(g6FaceConstraints(W.map(([j,k])=>j).sort((a,b)=>a-b)))return true;
  const inMask=W.reduce((s,[j,k])=>s|1<<k,0),sp=bits(tr&~inMask);
  if(sp.length!==1)throw Error('8 available triples yield one literal spare');
  const used=W.map(([j,k])=>tm[k]),other=tm[sp[0]],mandatory=Rq.slice();
  for(const [j,k]of W){
   for(const f of R0)if(!(QF[j]>>>f&1)){
    const v=TT[k].filter(i=>U[i]>>>f&1);
    if(v.length===1)mandatory[v[0]]=(mandatory[v[0]]|1<<f)>>>0;
   }
  }
  let ok=false;
  for(let a=1;a<64;a++)for(let b=1;b<64;b++){
   if(a>=b||(a&b))continue;
   const stack=used.filter(v=>!((63^v)&a)||!((63^v)&b)); // parenthesized explicitly in source normalization
   if(stack.length>1)continue;
   if(stack.length){
    const x=stack[0],z=63^x,ab=a&z,bb=b&z;
    if(!ab&&!bb)continue;
    if(pop(x&other)!==2)continue;
    const pos=ab?a:b,neg=ab?b:a,new0=other&~x,gone=x&~other;
    if((new0&~pos)||(gone&~neg)||((a|b)&~(x|other)))continue;
   }
   const yes=I.reduce((s,i)=>a>>i&1?s|U[i]:s,0),no=I.reduce((s,i)=>b>>i&1?s|U[i]:s,0);
   if(!(yes&no))continue;
   if(I.some(i=>a>>i&1?Boolean(mandatory[i]&~no):b>>i&1?Boolean(mandatory[i]&~yes):false))continue;
   ok=true;break;
  }
  return ok;
 }
 class Cap extends Error{}
 let stopped=false;
 try{
 for(const [tr,h,e,u,Z,W,Req]of rev?n.pack.slice().reverse():n.pack){
  const key=[tr,h,Z.join(),JSON.stringify(W)].join(';');
  if(N.has(key))continue;N.add(key);st.patterns++;
  const P=I.map(i=>T.reduce((s,j,k)=>s|(Math.floor(h/16**i)>>k&1?1<<j:0),0)),
   ex=J5.map(i=>(r.P[i]&~Z[6+i])>>>0),dom=TT.map((_,i)=>W.filter(([j,q])=>q.includes(i)).map(([j])=>j)),rq=I.map(()=>0);
  for(const e of J)if(r.mode[e]){
   const a=r.owner[e],m=r.ext[e].reduce((s,i)=>s|ex[i],0);
   rq[a]=(rq[a]|(~QF[T[e]]&~m))>>>0;
  }
  const u0=I.map(i=>allow(i,Z[i],P));
  if(u0.some((m,i)=>!m||rq[i]&~m)){st.star++;continue;}
  function go(A,d,L,Z0,U,seen){
   if(d===7){
    if(!peel(A,U,rq,tr)){st.planarRank++;return;}
    const W=A.slice().sort((a,b)=>a[0]-b[0]),key=JSON.stringify(W);
    if(!out.has(key))out.set(key,W);
    if(out.size>30000)throw new Cap();
    return;
   }
   const i=L[d];
   for(const j of rev?dom[i].slice().reverse():dom[i]){
    if(seen>>j&1)continue;
    if(++st.tests>15000000)throw new Cap();
    const B=A.concat([[j,i]]);
    if(!prefix(B)){st.geometry++;continue;}
    const Z1=Z0.slice(),V=U.slice();
    for(const k of TT[i]){Z1[k]=(Z1[k]|QF[j])>>>0;V[k]=allow(k,Z1[k],P);}
    if(TT[i].some(k=>!V[k]||(rq[k]&~V[k]))){st.star++;continue;}
    if(B.some(([j,i])=>TT[i].reduce((s,k)=>(s|V[k])>>>0,0)!==((~QF[j])>>>0))){st.cover++;continue;}
    go(B,d+1,L,Z1,V,seen|1<<j);
   }
  }
  for(const s of C(bits(tr).filter(i=>dom[i].length),7)){
   const L=s.slice().sort((i,j)=>dom[i].length-dom[j].length||i-j);
   go([],0,L,Z.slice(0,6),u0,0);
  }
 }
 }catch(e){if(!(e instanceof Cap))throw e;stopped=true;}
 return {status:stopped?'cap':out.size?'open':'closed',charts:out.size,stats:st,marks:stopped?[]:[...out.values()]};
}
