function g6CompleteNative(c,B,A,P,rev){
 const I=Array.from({length:11},(_,i)=>i),J=I.slice(0,6),E=I.slice(6),M=J.slice(0,5),TR=C(J,3),mask=a=>a.reduce((s,x)=>s|1<<x,0),
  varS=c.T.map((t,k)=>[6+Number(k>=3),8+k%3]),hown=c.T.map(j=>B.low.findIndex(x=>x>>j&1)),low=c.T.map((x,j)=>[x,mask([hown[j],...varS[j]])]),
  H=c.five.map(([j,k])=>[j,mask(TR[k])]),forcedRoles=new Map([...low,...H]),B0=B.Z.concat(E.map(i=>0));
 for(const [j,c]of forcedRoles)for(const i of I)if(c>>i&1)B0[i]=(B0[i]|QF[j])>>>0;
 const Ropen=[];const asked=c.five.reduce((m,[j,t])=>m|1<<t,0),
  words=A.pack.filter(([m,p])=>(m&asked)===asked),P0=E.map(k=>P[k-6]),
  O=I.map(()=>new Map()),K=new Map(),rst=[];
 let tally={basics:words.length,fail:0,tests:0,added:0,steps:0};
 const baseChoices=C(I,3).concat(C(I,4)).filter(S=>{
  const e=S.filter(i=>i>=6);
  if(!e.length)return S.length===3;
  if(!e.some(i=>i<8)||!e.some(i=>i>=8))return false;
  return low.every(([j,v])=>S.filter(i=>!(v>>i&1)).length!==1);
 }).map(x=>[mask(x),x]);
 for(const [tr,P1]of rev?words.slice().reverse():words){
  const sgn=M.map((t,e)=>I.map(i=>{
   const j=c.T[e];
   if(i<6)return i===hown[e]?0:(P1[i]>>j&1?1:-1);
   if(varS[e].includes(i))return 0;
   const k=varS.findIndex(c=>c.includes(i)&&c.some(v=>varS[e].includes(v)));
   return k<0?2:(P1[hown[k]]>>j&1?-1:1);
  }));
  const shapes=B0.slice();
  const allow=baseChoices.filter(([m,S])=>{
   if(m<64&&!(tr>>TR.findIndex(x=>mask(x)===m)&1))return false;
   return sgn.every(a=>{
    const t=S.map(i=>a[i]).filter(Boolean),z=t.filter(x=>x===2).length;
    return !t.length||t.length>=2&&(z||t.includes(1)&&t.includes(-1));
   });
  });
  let fail=false,clause=[],checks=0;const req1=M.map(i=>B.D[i]);
  function support(i,z){
   const k=i<6?[z,P1[i]].join():[z,...sgn.map(a=>a[i])].join();
   if(O[i].has(k))return O[i].get(k);
   let u=0;
   if(i<6)u=signedGens(B.D[i],z,P1[i],B.D[i]^P1[i]).reduce((s,w)=>w.reduce((v,a,i)=>a?(v|1<<i)>>>0:v,s),0);
   else{
    u=P0[i-6]&~z; 
    if(sgn.some((q,e)=>q[i]&&!Q[c.T[e]].some(f=>u>>>f&1&&(q[i]===2||A00(c.T[e],f)===q[i]))))u=0;
    u=u>>>0;
   }
   O[i].set(k,u);return u;
  }
  function fitsHigh(j,m){
   const a=j+':'+m;
   if(K.has(a))return K.get(a);
   if(forcedRoles.has(j)){const v=forcedRoles.get(j)===m;K.set(a,v);return v;}
   const v=H.concat([[j,m]]).sort((a,b)=>a[0]-b[0]),Q=g6FaceConstraints(v.map(([j])=>j));
   const ok=!Q||J.every(i=>Q.has(v.reduce((s,[j,m],t)=>m>>i&1?s:s|1<<t,0)));
   K.set(a,ok);return ok;
  }
  const order=rev?R.slice().reverse():R;
  for(;;){
   tally.steps++;let changed=false;clause=[];
   for(const j of order){
    const f=I.map(i=>support(i,(shapes[i]|QF[j])>>>0)),p=(~QF[j])>>>0; 
    const K=forcedRoles.has(j)?allow.filter(([m])=>m===forcedRoles.get(j)):allow;
    const keep=K.filter(([m,S])=>S.every(i=>f[i])&&S.reduce((z,i)=>(z|f[i])>>>0,0)===p&&(m>=64||fitsHigh(j,m)));
    tally.tests+=K.length;
    if(!keep.length){fail=true;rst.push([m0(tr,P1),j]);break;}
    let x=keep.reduce((t,[m])=>t&m,2047);
    for(const i of I)if(x>>i&1){
     const u=(shapes[i]|QF[j])>>>0;if(u!==shapes[i]){shapes[i]=u;changed=true;tally.added++;}
    }
    clause.push([j,...keep.map(([m])=>m)]);
   }
   if(fail||!changed)break;
  }
  if(fail)tally.fail++;
  else Ropen.push([tr,P1,shapes,clause]);
  if(CSG.size>35000)CSG.clear();
 }
 return {status:Ropen.length?'open':'terminal',tally,open:Ropen,stopped:rst};
 function A00(j,f){return F[f].length===3?1:-1;}
 function m0(t,p){return [t,p];}
}
