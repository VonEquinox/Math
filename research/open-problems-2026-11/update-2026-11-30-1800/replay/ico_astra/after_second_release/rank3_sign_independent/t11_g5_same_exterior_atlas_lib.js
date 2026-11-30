
const H55A=[1,2,3,4],H55B=[5,6,7,8],H55E=[9,10];
const H55Avail=H55E.flatMap(e=>H55A.flatMap(a=>H55B.map(b=>[a,b,e])))
 .concat([0,...H55A,...H55B].map(a=>[a,9,10]),H55A.flatMap(a=>H55B.map(b=>[a,b,9,10])));
const h55m=a=>a.reduce((m,i)=>m|1<<i,0);
const H55Off=H55Avail.map(h55m);
function h55Canon(Q){
 let best=null;
 for(const P of perm(Q))for(const sw of [false,true])for(const ex of [false,true]){
  const A=new Map(),B=new Map(),T=[];
  for(const L of P){
   const S=[];
   for(const x of L){
    if(x===0){S.push(0);continue;}
    if(x>=9){S.push(ex?19-x:x);continue;}
    const g=x<5,R=(g===!sw)?A:B,k=(g===!sw)?1:5;
    if(!R.has(x))R.set(x,R.size+k);
    S.push(R.get(x));
   }
   T.push(h55m(S));
  }
  T.sort((a,b)=>a-b);
  const key=T.join(',');
  if(best===null||key<best[0])best=[key,T];
 }
 return best;
}
function g55abstract(){
 const M=new Map(),N=new Map();
 for(const [a,b,c]of C(H55Avail,3)){
  const g=[a,b,c],q=g.map(h55m);
  if(C(q,2).some(([a,b])=>pop(a&b)>1))continue;
  const [k,T]=h55Canon(g);
  M.set(k,T);N.set(k,(N.get(k)??0)+1);
 }
 return {M:[...M.values()],N:[...N],out:{raw:[...N.values()].reduce((s,a)=>s+a,0),classes:M.size,hist:Object.fromEntries([0,1,2].map(s=>[s,[...M.values()].filter(g=>s===0?g.some(m=>m&1):s===2?g.some(m=>pop(m)===4):g.every(m=>!(m&1)&&pop(m)===3)).length]))}};
}
const K55cuts=Array.from({length:31},(_,s)=>R.reduce((z,i)=>((s+1)>>E[i][0]&1)!==((s+1)>>E[i][1]&1)?z|1<<i:z,0));
const K55flip=Array.from({length:4},(_,s)=>V0.map(x=>V0.findIndex(y=>JSON.stringify(y)===JSON.stringify(x.map((v,i)=>i>0&&(s>>(i-1)&1)?v.map(t=>t?-t:0):v)))));
function g55lower(){
 const [a,b]=E[0],T=[];
 for(let c=0;c<6;c++)if(c!==a&&c!==b)
  for(const i of R.filter(j=>E[j].includes(a)&&E[j].includes(c)))
   for(const j of R.filter(i=>E[i].includes(b)&&E[i].includes(c)))T.push([0,i,j]);
 const R0=R.slice(2).map(j=>[0,1,j]);
 const Q=[];
 for(const [i,j,k]of C(R.slice(1),3)){
  const a=1|1<<i|1<<j|1<<k;
  if(!K55cuts.every(q=>pop(a&q)!==1))continue;
  const G=[i,j,k],E0=G.map(u=>[0,u,...G.filter(x=>x!==u)]);
  Q.push(...E0);
 }
 const orbit=(x,s)=>{
  const [a,b,...k]=x,rep=y=>y.slice(s).sort((u,v)=>u-v),f=y=>y.slice(0,s).concat(rep(y)).join(',');
  const q=f(x);return K55flip.every(p=>f(x.map(i=>p[i]))>=q);
 };
 return {T,R0,Q,out:{triangle:T.length,triangle_orbits:T.filter(x=>orbit(x,1)).length,antipodalPlus:R0.length,antipodalPlus_orbits:R0.filter(x=>orbit(x,2)).length,quadAssignments:Q.length,quad_orbits:Q.filter(x=>orbit(x,2)).length}};
}

function nativePlat55(){
 const P=new Set(),Q={2:new Set(),3:new Set(),4:new Set(),5:new Set()},R0=R.slice(1);
 for(const t of C(R0,2))Q[2].add(h55m(t));
 for(const [i,j,k]of C(R0,3)){
  Q[3].add((1<<i)|(1<<j)|(1<<k));
  const f=cross(diff(q0[j],q0[i]),diff(q0[k],q0[i]));
  const m=h55m(R0.filter(h=>!nz(dot(f,diff(q0[h],q0[i])))));
  if(pop(m)>=4)P.add(m);
 }
 for(const m of P)for(let k=4;k<=5;k++)if(pop(m)>=k)for(const x of C(bits(m),k))Q[k].add(h55m(x));
 return Q;
}
const contracted55=new Map();
function flow55(Q,base){
 const C=K55cuts.filter(m=>!(m&base)),k=C.join(',');
 if(contracted55.has(k))return contracted55.get(k);
 const B={};
 for(const q of [2,3,4,5])B[q]=[...Q[q]].filter(z=>C.every(y=>pop(y&z)!==1));
 contracted55.set(k,B);return B;
}
function base55atlas(rev=false){
 const D=g55lower(),Q=nativePlat55(),P={T:D.T,R:D.R0,Q:D.Q},out={},X=[];
 for(const [typ,lower]of Object.entries(P)){
  const st={base:0,maxSecond:[0,0,0,0,0,0],byQuota:{},num:0},K=[];
  for(const t of lower){
   const om=h55m(t),lo=t.length,base=h55m(t.slice(0,lo===4?2:3)),B=flow55(Q,base),X0={};
   for(const p of [2,3,4,5])X0[p]=B[p].filter(m=>!(m&om));
   for(const p of [2,3,4,5])st.maxSecond[p]=Math.max(st.maxSecond[p],X0[p].length);
   let amount=0;
   for(const p of [2,3,4,5])for(let q=p;q<=5;q++)if(p+q+lo>=11){
    const key=p+','+q;
    for(const a of X0[p])for(const b of X0[q])if(!(a&b)&&(p!==q||a<b)){
     amount++;st.num++;st.byQuota[key]=(st.byQuota[key]??0)+1;
    }
   }
   if(amount)st.base++;
   K.push({low:t,counts:Object.fromEntries([2,3,4,5].map(i=>[i,X0[i].length])),amount});
  }
  out[typ]=st;X.push([typ,K]);
 }
 return {out:{sets:Object.fromEntries([2,3,4,5].map(i=>[i,Q[i].size])),types:out,highContractedKeys:contracted55.size},X};
}

const H55Mask=[30,480],flowTypedCache=new Map();
function allLowRoles55(roster,physical){
 const all=[],k=roster.findIndex(x=>x&1),d=roster.findIndex(x=>pop(x)===4);
 if(k>=0){
  const u=[0,1,2].filter(i=>i!==k);
  for(const [x,y,z]of physical.R0){
   const T=Array(3);T[k]=[z];T[u[0]]=[x];T[u[1]]=[y];all.push([1,T]);
  }
 }else{
  for(const [x,y,z]of physical.T)for(const pair of [[y,z],[z,y]])all.push([0,[[x],[pair[0]],[pair[1]]]]);
  if(d>=0){
   const u=[0,1,2].filter(i=>i!==d);
   for(const [x,y,z,w]of physical.Q){
    const T=Array(3);T[d]=[z,w];T[u[0]]=[x];T[u[1]]=[y];all.push([2,T]);
   }
  }
 }
 return all;
}
function pureSets55(N,style,roster,low,g){
 const rev=(1-g),mask=H55Mask[rev];let rules;
 if(style===0){
  let C0=0;
  for(let w=0;w<6;w++){
   const u=low.flatMap(([j],k)=>E[j].includes(w)?[k]:[]);
   if(!u.length)continue;
   if(u.length!==2)throw Error("single native triangle deg");
   if(!(roster[u[0]]&roster[u[1]]&mask))C0|=1<<w;
  }
  if(pop(C0)<2)throw Error("all same opposite high raw direction incompatible");
  rules=K55cuts.map((x,i)=>{const q=pop((i+1)&C0);return q===0||q===pop(C0)?0:1;});
 }else{
  let C0=[];
  if(style===1){
   const j=roster.findIndex(q=>q&1),I=[0,1,2].filter(i=>i!==j);
   C0=[low[j][0]];
   if(!(roster[I[0]]&roster[I[1]]&mask))C0.push(low[I[0]][0]);
  }else C0=low.filter(U=>U.length===1).map(([x])=>x);
  rules=K55cuts.map(d=>{const q=C0.filter(j=>d>>j&1).length;return q===0?0:q===1?1:2;});
 }
 const key=rules.join('');
 if(flowTypedCache.has(key))return flowTypedCache.get(key);
 const B={};
 for(const q of [2,3,4,5])B[q]=[...N[q]].filter(m=>K55cuts.every((d,i)=>rules[i]===0?pop(m&d)!==1:rules[i]===1?(m&d)!==0:true));
 flowTypedCache.set(key,B);return B;
}
function h55TypedCases(){
 const A=g55abstract().M,Ph=g55lower(),N=nativePlat55(),out=[],lists=[];
 for(const roster of A){
  const Q=allLowRoles55(roster,Ph),st={modes:Q.length,physical:0,nonempty:0,totals:{},byQuota:{}};
  for(const [kind,lo]of Q){
   const occ=h55m(lo.flat()),ell=pop(occ),X=pureSets55(N,kind,roster,lo,0),Y=pureSets55(N,kind,roster,lo,1);
   let n=0;
   for(const p of [2,3,4,5])for(const q of [2,3,4,5])if(p+q+ell>=11){
    const k=p+','+q;
    for(const a of X[p])if(!(a&occ))for(const b of Y[q])if(!(b&(a|occ))){
     n++;st.byQuota[k]=(st.byQuota[k]??0)+1;
    }
   }
   if(n){st.nonempty++;st.physical+=n;st.totals[kind]=(st.totals[kind]??0)+n;lists.push([roster,kind,lo,n]);}
  }
  out.push({roster,hasRoot:roster.some(q=>q&1),max:Math.max(...roster.map(pop)),...st});
 }
 return {out,lists,cache:flowTypedCache.size};
}

const restrictedGammaMemo=new Map();
function restrictedGamma(d,z,rev=false){
 const key=[d,z].join(',');if(restrictedGammaMemo.has(key))return restrictedGammaMemo.get(key);
 let L=R0.filter(f=>!(z>>>f&1)).map(f=>[(1<<f)>>>0,R0.map(q=>q===f?1n:0n)]),
     E=R.filter(j=>!(d>>j&1));if(rev)E.reverse();
 for(;E.length;){
  let q=-1,best=Infinity,ss;
  for(let i=0;i<E.length;i++){
   const c=L.map(([m,u])=>stress(E[i],u)),a=c.filter(t=>t>0n).length,b=c.filter(t=>t<0n).length;
   if(a*b<best){q=i;best=a*b;ss=c;if(!best)break;}
  }
  if(q<0)throw Error("exact orthant cut selection");
  E.splice(q,1);
  const A=[],B=[],M=new Map();
  L.forEach(([m,u],j)=>{if(ss[j]>0n)A.push(j);else if(ss[j]<0n)B.push(j);else M.set(m,u);});
  for(const a of A)for(const b of B){
   const [i,x]=L[a],[j,y]=L[b],m=(i|j)>>>0;if(M.has(m))continue;
   let c=0;for(const [n]of L)if(!(n&~m)&&++c>2)break;if(c!==2)continue;
   const v=x.map((x,k)=>ss[a]*y[k]-ss[b]*x),g=v.reduce(gcd,0n);
   if(!g||v.some(x=>x<0n))throw Error("exact restricted ray sign");
   M.set(m,v.map(x=>x/g));
  }
  L=[...M];
 }
 let m=0,D=0;for(const [n,u]of L){
  m=(m|n)>>>0;
  for(const j of R)if(stress(j,u))D|=1<<j;
 }
 if(D&~d)throw Error("missed exact support constraint");
 const Q={allowed:D===d?m:0,L};
 if(restrictedGammaMemo.size>3600)restrictedGammaMemo.clear();
 restrictedGammaMemo.set(key,Q);
 return Q;
}
