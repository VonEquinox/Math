
const fs=require("fs");
const root=process.argv[2], raw=process.argv[3];
const X=JSON.parse(fs.readFileSync(root+"/right7_m5_shapes.json"));
const M=JSON.parse(fs.readFileSync(root+"/polar_switch_meta.json"));
const A=JSON.parse(fs.readFileSync(root+"/polar_switch_centers.json"));
const cap=JSON.parse(fs.readFileSync(root+"/square_cap.json")).cap;
const S=JSON.parse(fs.readFileSync(raw)).S;
const zero=Array.from({length:30},(_,i)=>S.reduce((z,r,j)=>r[i].some(Boolean)?z:(z|(1<<j)),0)>>>0);
const PENT=S.reduce((z,r,i)=>r.filter(x=>!x.some(Boolean)).length===5?z|(1<<i):z,0)>>>0;
if(zero.some(m=>pc(m)!==4)||pc(PENT)!==12)throw Error("geometry wrong");
function pc(n){n>>>=0;let s=0;while(n){n=(n&(n-1))>>>0;s++}return s;}
const NL=32,K=11,FULL=(1<<K)-1;
for(const a of A){
 a.wi=Array(NL).fill(-1);
 for(let i=0;i<NL;i++)if(a.w[i]>=0){
  const j=a.w[i];if(a.wi[j]>=0)throw Error("non-injective center");a.wi[j]=i;
 }
 a.f=a.F.map(x=>x>>>0);
}
function masksq(C,I){
 return C.map((c,h)=>{const p=C.indexOf(c^I);return p;});
}
function pairs(C,mask){
 const p=mask&-mask, q=mask^p;
 const u=masksq(C,mask);
 return C.flatMap((c,i)=>(c&p)&&u[i]>=0&&(C[u[i]]&q)?[[i,u[i]]]:[]);
}
function* choose(n,k,start=0,L=[]){
 if(!k){yield L.slice();return;}
 for(let i=start;i<=n-k;i++){L.push(i);yield* choose(n,k-1,i+1,L);L.pop();}
}
for(const id of process.argv.slice(4)){
 const C=X[id].C, N=C.length, gap=N-32;
 if(gap<0||gap>2)throw Error("only exact low-gap modes currently scoped");
 const Q=M[id], bro=Q.banks, BR=bro.map(({p,q})=>(1<<p)|(1<<q));
 const pos=C.map(h=>pc(h)<=3);
 let nodes=0, pref=0, terminal=0, om=0, good=0, graphable=0, match=0, rest=0, found=null;
 const crossSquare=[], CT=new Map(C.map((h,i)=>[h,i]));
 for(let i=0;i<bro.length;i++)for(let j=i+1;j<bro.length;j++){
  const a=bro[i],b=bro[j],A0=BR[i],B0=BR[j];
  if(A0&B0)continue;
  const way=[];
  for(let u=0;u<N;u++){
   const h=C[u],p=(1<<a.p)|(1<<b.p);
   if((h&p)!==p)continue;
   const qq=[u,CT.get(h^A0),CT.get(h^B0),CT.get(h^A0^B0)];
   if(qq.every(t=>t!==undefined))way.push(qq);
  }
  crossSquare.push([i,j,way]);
 }
 const twin=BR.map(x=>pairs(C,x));
 let img=Array(N).fill(-1), loc=Array(NL).fill(-1);
 function embed(J,edges,elig,need,eq,verifyRaw) {
  const adj=Array.from({length:N},()=>[]);
  for(let k=0;k<edges.length;k++){
   const a=A[J[k]];
   for(const [x,y] of edges[k]){
    adj[x].push([y,a.w]);adj[y].push([x,a.wi]);
   }
  }
  const used=Array(N).fill(false), parts=[];
  for(let h=0;h<N;h++){
   if(elig[h]===0||used[h])continue;
   let Co=[h];used[h]=true;
   for(const u of Co)for(const [v] of adj[u])if(!used[v]){used[v]=true;Co.push(v);}
   const opts=[];
   for(let r=0;r<NL;r++)if((elig[h]>>>r)&1){
    let stack=[h]; img[h]=r;let mask=(1<<r)>>>0;let valid=true;
    for(const u of stack){
     for(const [v,rel] of adj[u]){
      const p=rel[img[u]];
      if(p<0||!((elig[v]>>>p)&1)){valid=false;break;}
      if(img[v]>=0){if(img[v]!==p){valid=false;break;}}
      else{
       if((mask>>>p)&1){valid=false;break;}
       img[v]=p;mask=(mask|(1<<p))>>>0;stack.push(v);
      }
     }
     if(!valid)break;
    }
    if(valid){
     let p=0;for(const u of Co)if(pos[u]&&((PENT>>>img[u])&1))p++;
     opts.push([mask,Co.map(u=>img[u]),p]);
    }
    for(const u of stack)img[u]=-1;
   }
   if(!opts.length)return false;
   parts.push([Co,opts]);
  }
  if(parts.reduce((n,x)=>n+x[0].length,0)!==32)return false;

  // On partial centre assignments this alternate exact replay uses
  // only a safe union-Hall relaxation; no component packing timeout
  // is treated as exclusion. The complete tuple is still exact.
  if(!verifyRaw){
   const opts=Array(N).fill(0);
   let sp=0;
   for(const [Co,Pos] of parts){
    sp+=Math.max(...Pos.map(p=>p[2]));
    for(const [_,arr] of Pos)for(let k=0;k<Co.length;k++)opts[Co[k]]=(opts[Co[k]]|(1<<arr[k]))>>>0;
   }
   if(sp<4)return false;
   const ix=Array.from({length:N},(_,h)=>h).filter(h=>opts[h]);
   if(ix.length!==32)return false;
   ix.sort((x,y)=>pc(opts[x])-pc(opts[y]));
   const own=Array(32).fill(-1);
   for(const a of ix){
    let used=0;
    function push(u){
     let v=(opts[u]&~used)>>>0;
     while(v){
      const z=v&-v;v=(v^z)>>>0;
      if(used&z)continue;
      const j=31-Math.clz32(z);used=(used|z)>>>0;
      if(own[j]<0||push(own[j])){own[j]=u;return true;}
     }
     return false;
    }
    if(!push(a))return false;
   }
   return true;
  }
  parts.sort((x,y)=>x[1].length-y[1].length||y[0].length-x[0].length);
  const maxp=parts.map(x=>Math.max(...x[1].map(q=>q[2])));
  const suffix=Array(parts.length+1).fill(0);
  for(let i=parts.length-1;i>=0;i--)suffix[i]=suffix[i+1]+maxp[i];
  const avail=Array(30).fill(FULL);
  function physical(data) {
   for(let i=0;i<30;i++){
    let Z=0, z=zero[i];
    while(z){const bit=z&-z,j=31-Math.clz32(bit);z=(z^bit)>>>0;if(loc[j]>=0)Z|=C[loc[j]];}
    let T=FULL^Z;
    for(let round=0;round<2;round++)for(const x of eq[i])if((T&x)!==x)T&=~x;
    if(need[i]&~T || pc(need[i])>5)return false;
    for(let j=0;j<NL;j++)if(loc[j]>=0&&!((zero[i]>>>j)&1)&&!(C[loc[j]]&T))return false;
    avail[i]=T;
   }
   if(!data)return true;
   for(let i=0;i<30;i++){
    const T=avail[i];let go=false;
    for(let u=T;u;u=(u-1)&T){
     if(pc(u)>5 || (need[i]&~u) || eq[i].some(c=>(u&c)!==0&&(u&c)!==c))continue;
     if(loc.every((h,j)=>((zero[i]>>>j)&1)||(C[h]&u))){go=true;break;}
    }
    if(!go)return false;
   }
   return true;
  }
  if(verifyRaw)loc.fill(-1);
  const sums=new Set();
  function go(w,mask,short){
   nodes++;
   if(short+suffix[w]<4)return false;
   if(w===parts.length){
    if(!verifyRaw||physical(true)){if(verifyRaw)found=[...loc];return true;}
    return false;
   }
   const key=w+"|"+mask+"|"+short;
   if(!verifyRaw&&sums.has(key))return false;
   const [Co,opts]=parts[w];
   for(const [m,ar,s] of opts.slice().reverse()){
    if(m&mask)continue;
    if(verifyRaw){for(let i=0;i<Co.length;i++)loc[ar[i]]=Co[i];}
    const ok=(!verifyRaw||physical(false))&&go(w+1,(m|mask)>>>0,short+s);
    if(verifyRaw){for(const x of ar)loc[x]=-1;}
    if(ok)return true;
   }
   if(!verifyRaw)sums.add(key);
   return false;
  }
  return go(0,0,0);
 }
 for(const drop of [...choose(N,gap)].reverse()){
  om++;const DD=new Set(drop), U=C.map((_,i)=>!DD.has(i));
  const count=Array(K).fill(0);
  for(let i=0;i<N;i++)if(U[i])for(let k=0;k<K;k++)if((C[i]>>k)&1)count[k]++;
  if(count.some(t=>t<2)||U.reduce((s,u,i)=>s+(u&&pos[i]),0)<4)continue;
  if(BR.some(mask=>U.reduce((s,u,i)=>s+(u&&(C[i]&mask)!==0),0)>24))continue;
  good++;
  const E=twin.map(a=>a.filter(([i,j])=>U[i]&&U[j]));
  if(E.some(L=>L.length<3))throw Error("uncalibrated bank");
  const sq=crossSquare.map(([i,j,L])=>[i,j,L.filter(Q=>Q.every(h=>U[h])).length]);
  const exact=bro.map((b,i)=>b.K.filter(k=>A[k].n>=E[i].length));
  if(exact.some(L=>!L.length))continue;
  const J=[], elig0=U.map(u=>u?0xffffffff:0), hs=bro.map(({p,q})=>C.map(c=>((c>>p)&1)?0:((c>>q)&1)?1:2));
  function mode(elig,need,eq){
   const i=J.length;
   if(i===bro.length){
    terminal++;console.error('FULL_CENTER_MODE',id,JSON.stringify(drop),JSON.stringify(J));
    if(!embed(J,E,elig,need,eq,true))return false;
    match++;console.error(id,"relaxed terminal",drop,J,found);
    return true;
   }
   if(i===1&&!Array.isArray(Q.stabilizer[String(J[0])]))throw Error('missing stabilizer plane');
   const ok0=i===1?new Set(Q.stabilizer[String(J[0])]):null;
   for(const k of exact[i].slice().reverse()){
    if(ok0&&!ok0.has(k))continue;
    if(sq.some(([h,j,n])=>j===i&&n>(cap[[A[J[h]].C,A[k].C].sort().join("|")]??0)))continue;
    const co=A[k], F=elig.map((x,j)=>(x&(hs[i][j]===2?0xffffffff:co.f[hs[i][j]]))>>>0);
    if(F.some((x,h)=>U[h]&&!x))continue;
    const {p,q}=bro[i], NN=need.slice(), EE=eq.map(a=>a.slice());
    for(let u=0;u<30;u++){
     if(co.s[u]>0)NN[u]|=1<<p;
     if(co.s[u]<0)NN[u]|=1<<q;
     if(co.s[u]===0)EE[u].push((1<<p)|(1<<q));
    }
    J.push(k);pref++;
    // Even at partial mode, all currently forced switches must embed
    // injectively with at least four short pentavalent images.
    if(embed(J,E.slice(0,J.length),F,NN,EE,false)&&mode(F,NN,EE)){J.pop();return true;}
    J.pop();
   }
   return false;
  }
  if(mode(elig0,Array(30).fill(0),Array.from({length:30},()=>[])))rest++;
  if(om%80===0)console.error(id,"omit",om,"alive",rest,"pref",pref,"term",terminal,"nodes",nodes);
 }
 console.log(JSON.stringify({id:+id,N,gap,om,good,pref,terminal,nodes,completeRelaxedOmissions:rest,closed:rest===0}));
}
