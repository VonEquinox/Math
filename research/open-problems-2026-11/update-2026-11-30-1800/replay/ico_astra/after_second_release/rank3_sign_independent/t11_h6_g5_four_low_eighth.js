// Exact read-only rank-six completion test for seven literal positive triples.
const eighthFieldCache=new Map(),unit8=[1n,0n],id8=[0,1,2,3,4,5],neg8=q=>q.map(x=>-x);
function highCompletionG5Four(W,rev=false){
 // Same sorted labels imply same physical convex hull; use exact fully oriented facet forms.
 const L=W.map(x=>x[0]),lis=Array.from({length:7},(_,i)=>i),pts=L.map(x=>q0[x].concat([unit8])),
  tt=C(id8,3),Zp=W.map(x=>63^tt[x[1]].reduce((m,i)=>m|1<<i,0)),key=L.join();
 let G=eighthFieldCache.get(key);
 if(G===undefined){
  const Q=new Map();let span=false;
  for(const P of C(lis,3)){
   const [a,b,c]=P.map(i=>pts[i].slice(0,3)),n=cross(diff(b,a),diff(c,a));
   const x=n.concat([neg8(dot(n,a))]),r=pts.map(v=>sign(dot(x,v)));
   if(!r.some(Boolean))continue;span=true;if(r.includes(-1)&&r.includes(1))continue;
   const k=r.reduce((z,s,i)=>s?z:z|1<<i,0);
   if(!Q.has(k))Q.set(k,r.includes(1)?x:x.map(neg8));
  }
  G=span?Q:null;
  if(eighthFieldCache.size>3000)eighthFieldCache.clear();eighthFieldCache.set(key,G);
 }
 if(!G)return 'planarStillOpen';
 const pc=C(id8,2).map(p=>Zp.filter(z=>p.every(i=>z>>i&1)).length);
 if(pc.some(x=>x>2))return 'impossibleThreeOnEdge';
 const S=C(id8,2).filter((p,i)=>pc[i]===1),M=[...new Set(S.flat())].sort((a,b)=>a-b);
 if(S.length!==3||M.length!==3)return 'noUniqueSpare';
 const m=M.reduce((z,i)=>z|1<<i,0);
 if(Zp.includes(m))return 'existingVertex';
 const masks=id8.map(i=>Zp.reduce((z,x,k)=>x>>i&1?z|1<<k:z,0)),live=id8.filter(i=>pop(masks[i])===2);
 if(masks.some(x=>pop(x)<2)||live.length>1||live.some(i=>!M.includes(i)))return 'notEightVertexSimple';
 const L0=masks.map((z,i)=>live.includes(i)?null:G.get(z));
 if(L0.some((x,i)=>x===undefined))return 'fixedFacetNotFacet';
 const W0=L0.filter((x,i)=>x&&!M.includes(i));
 if(!live.length){
  const H=M.map(i=>L0[i]),B=H.map(a=>a.slice(0,3)),d=determinant(B);
  if(!sign(d))return 'threeFixedParallel';
  const p=[0,1,2].map(j=>determinant(H.map((x,i)=>B[i].map((q,k)=>j===k?neg8(x[3]):q)))).concat([d]),
   s=sign(d),a=[...SOL.sourceU.map(P=>[P,false]),...W0.map(P=>[P,true])];
  if(a.some(([y,strict])=>s*sign(dot(y,p))<(strict?1:0)))return 'eighthPointOutside';
  return 'fixedOpen';
 }
 const i=live[0],A=M.filter(i=>L0[i]).map(i=>L0[i]),R0=[0,1,2];
 const ij=C(R0,2).find(([j,k])=>sign(sub(mul(A[0][j],A[1][k]),mul(A[0][k],A[1][j]))));
 if(!ij)return 'twoFixedParallel';
 const [a,b]=ij,t=R0.find(c=>c!==a&&c!==b),D=sub(mul(A[0][a],A[1][b]),mul(A[0][b],A[1][a])),
  P=Array(4),Q=Array(4),s=sign(D),X=[0n,0n];
 P[t]=X;P[3]=D;Q[t]=D;Q[3]=X;
 P[a]=sub(mul(A[0][b],A[1][3]),mul(A[0][3],A[1][b]));
 P[b]=sub(mul(A[0][3],A[1][a]),mul(A[0][a],A[1][3]));
 Q[a]=sub(mul(A[0][b],A[1][t]),mul(A[0][t],A[1][b]));
 Q[b]=sub(mul(A[0][t],A[1][a]),mul(A[0][a],A[1][t]));
 if(A.some(x=>sign(dot(x,P))||sign(dot(x,Q))))throw Error('eighth pencil linear solve');
 const h=[...G].filter(([z])=>!(masks[i]&~z)).map(([,x])=>x);
 if(h.length!==2)return 'noTwoEdgeRays';
 function feas(K){
  let low=null,hi=null,loStrict=false,hiStrict=false;
  for(const [x,k]of (rev?K.slice().reverse():K)){
   const yy=SOL.fq(dot(x,P)),zz=SOL.fq(dot(x,Q)),z=s*SOL.rs(zz),y=s*SOL.rs(yy);
   if(!z){if(y<(k?1:0))return false;continue;}
   const q=SOL.rneg(SOL.rmul(yy,SOL.rinv(zz))),cmp=(a,b)=>SOL.rs(SOL.radd(a,SOL.rneg(b)));
   if(z>0){const d=low?cmp(q,low):1;if(d>0){low=q;loStrict=k;}else if(!d)loStrict||=k;}
   else{const d=hi?cmp(q,hi):-1;if(d<0){hi=q;hiStrict=k;}else if(!d)hiStrict||=k;}
  }
  if(!low||!hi)return true;
  const k=SOL.rs(SOL.radd(low,SOL.rneg(hi)));return k<0||!k&&!loStrict&&!hiStrict;
 }
 const common=[...SOL.sourceU.map(P=>[P,false]),...W0.map(P=>[P,true])];
 if(!feas(common.concat([[h[0],false],[h[1].map(neg8),false]]))&&!feas(common.concat([[h[0].map(neg8),false],[h[1],false]])))return 'eighthPencilOutside';
 return 'mobileOpen';
}
