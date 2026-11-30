function g6Relay(c,B,P,rev,replay){
 const I=[0,1,2,3,4,5],T=C(I,3),Z=B.Z.slice();
 for(const [j,k]of c.five)for(const i of T[k])Z[i]=(Z[i]|QF[j])>>>0;
 let keep=I.map(i=>cone(B.D[i],rev).filter(x=>!(x[0]&Z[i])).map(r=>r[0]).sort((a,b)=>a-b));
 const fun=(stage,rec)=>stage==='high'?testHighRelayCover(c,B,keep,rev,rec):testLowRelay(c,B,P,keep,rev,rec);
 const S=[],sz=x=>x.reduce((n,u)=>n+u.length,0),before=sz(keep);
 if(replay){
  const H=replay.trace;
  if(!H.length)throw Error('empty coupled trace');
  for(const [n,t]of H){
   const v=fun(n,t);
   if(t.status!=='open'){
    if(v!=='PASS'&&(!(t.status==='structuralGamma'||t.status==='structuralHighFacet')||v.status!==t.status))throw Error('terminal trace no replay');
    if(t!==H.at(-1)[1])throw Error('extra steps after terminal');
    return 'PASS';
   }
   if(v.status!=='open'||sz(v.live)>=sz(keep))throw Error('nondecreasing relay');
   if(JSON.stringify(t.live)!==JSON.stringify(v.live))throw Error('bad relay live projection');
   keep=v.live;
  }
  throw Error('trace did not close');
 }
 let steps=0;
 for(;;){
  const n=sz(keep);
  for(const stage of rev?['low','high']:['high','low']){
   steps++;
   const r=fun(stage,null);
   if(r.status!=='open')return {status:stage+r.status,trace:S.concat([[stage,r]]),steps,before,after:sz(keep)};
   if(sz(r.live)<sz(keep)){
    S.push([stage,r]);keep=r.live;
   }
  }
  if(sz(keep)===n)return {status:'open',before,after:sz(keep),steps};
 }
}
