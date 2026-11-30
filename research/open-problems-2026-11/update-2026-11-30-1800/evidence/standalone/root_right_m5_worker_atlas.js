const atlas=(()=>{
const M=5,I=Array.from({length:M},(_,i)=>i),T=[],Q=[];
for(let i=0;i<M;i++)for(let j=i+1;j<M;j++)for(let k=j+1;k<M;k++){T.push([i,j,k]);for(let l=k+1;l<M;l++)Q.push([i,j,k,l]);}
const ix={},PS=a=>a.reduce((s,x,i)=>s*a.slice(i+1).reduce((f,y)=>f*(x>y?-1:1),1),1);
for(let i=0;i<T.length;i++)ix[T[i].join(",")]=i;
const muls=[[4,2,2,2,1],[3,3,3,1,1],[3,3,2,2,1],[3,2,2,2,2]];
const H={},C=[],seen=new Set,seenOrient=new Set;let all=0,max0=0,core=0,joint=0;
function SG(a,b,c,chi){const L=[a,b,c];if(new Set(L).size!==3)return 0; const inv=PS(L);return inv*chi[ix[L.sort((x,y)=>x-y).join(",")]];}
function normal(chi){let h=chi.find(x=>x); if(!h)throw Error("zero matroid"); return chi.map(x=>x*h);}
for(let k=0;k<6**M;k++){
 let L=I.map((_,i)=>Math.floor(k/6**i)%6-1),r=Math.max(...L)+1;
 if(r<2||I.slice(0,r).some(i=>!L.includes(i)))continue;
 for(let l=0;l<32;l++){
  if(L.some((z,i)=>z<0&&(l>>i&1)))continue;
  let D0=T.map(t=>{const [i,j]=I.filter(a=>!t.includes(a));
   if(L[i]<0||L[j]<0||L[i]===L[j])return 0;
   return PS([...t,i,j])*Math.sign(L[j]-L[i])*((l>>i&1)===(l>>j&1)?1:-1);
  });++all;
  let chi=normal(D0), key=chi.join(",");
  if(seen.has(key))continue;seen.add(key);
  if(I.some(i=>I.some(j=>i<j&&!I.some(l=>SG(i,j,l,chi)))))continue;
  let ek=key;
  for(let j=0;j<16;j++){
   let z=normal(chi.map((x,i)=>T[i].reduce((s,m)=>s^(j>>m&1),0)?-x:x)).join(",");
   if(z<ek)ek=z;
  }
  if(seenOrient.has(ek))continue;seenOrient.add(ek);
  let typ=[[],[]],planes=[];
  for(let i=0;i<T.length;i++)if(!chi[i]){let [a,b,c]=T[i],l=I.find(l=>SG(a,b,l,chi));
   let w=[SG(b,c,l,chi),-SG(a,c,l,chi),SG(a,b,l,chi)];if(w.some(x=>!x))throw Error("bad plane");typ[0].push([T[i],w]);
  }
  for(let t of Q){let s=t.map((x,i)=>(i&1?-1:1)*chi[ix[t.filter(y=>x!==y).join(",")]]);if(s.every(x=>x))typ[1].push([t,s]);}
  for(let a=0;a<M;a++)for(let b=a+1;b<M;b++){const s=I.map(c=>SG(a,b,c,chi));if(!planes.some(t=>t.every((x,i)=>!!x===!!s[i])))planes.push(s);}
  for(let D of muls){
   if(planes.some(s=>s.reduce((h,x,i)=>h+(x?0:D[i]),0)>6))continue;
   function calc(v){
    const w=v.map((a,i)=>D[i]-a), b=v.reduce((s,a,i)=>s+a*w[i],0);
    const cnt=([t,s])=>t.reduce((c,j,i)=>c*(s[i]>0?v[j]:w[j]),1)+t.reduce((c,j,i)=>c*(s[i]<0?v[j]:w[j]),1);
    const z=b+typ[0].reduce((s,t)=>s+cnt(t),0);
    if(z<4)return;
    const n=z+typ[1].reduce((s,t)=>s+cnt(t),0);
    max0=Math.max(max0,n);
    if(n<32)return;++core;
    for(let s of planes){
     let p=0,q=0,h=0;for(let j=0;j<M;j++){if(s[j]){p+=s[j]>0?v[j]:w[j];q+=s[j]>0?w[j]:v[j];}else h+=D[j];}
     if(h+p*q<12)return;
    }
    ++joint; (H[D.join(",")]??={})[n]=((H[D.join(",")]??{})[n]??0)+1; C.push({chi,D,v,n,z,typ});
   }
   function rec(v){if(v.length===M){calc(v);return}for(let i=0;i<=D[v.length];i++)rec([...v,i]);}rec([]);
  }
 }
}
return {all,det:seen.size,unoriented:seenOrient.size,max0,core,joint,H,C};
})();
const shapes=(input=>{
function perm(xs){if(!xs.length)return [[]];let R=[];for(let i=0;i<xs.length;i++)for(let r of perm(xs.filter((_,j)=>i!==j)))R.push([xs[i],...r]);return R;}
let U=new Map,covers={};
for(let r of input.C){
 const {D,v,typ}=r,w=v.map((x,k)=>D[k]-x),off=[0];for(let x of D)off.push(off.at(-1)+x);
 function B(i,z){let a=[];for(let j=0;j<D[i];j++)if((j<v[i])===(z>0))a.push(off[i]+j);return a;}
 let C=[];
 for(let i=0;i<D.length;i++)for(let j of B(i,1))for(let k of B(i,-1))C.push((1<<j)|(1<<k));
 const prod=(L,i,t)=>{if(i===L.length){C.push(t);return;}for(let a of L[i])prod(L,i+1,t|(1<<a));}
 for(let [J,S]of typ.flat())for(let h of [-1,1])prod(J.map((i,j)=>B(i,S[j]*h)),0,0);
 if(C.length!==r.n||new Set(C).size!==C.length)throw Error("bad optional family");
 let least=null;
 for(let p of perm([0,1,2,3,4])){
  if(p.some((x,i)=>D[x]!==D[i]))continue;
  for(let z=0;z<32;z++){
   let label=[];
   for(let i=0;i<5;i++)for(let j=0;j<D[i];j++)label.push(off[p[i]]+ (z>>i&1?j:D[i]-1-j));
   const G=C.map(x=>label.reduce((s,j,k)=>s+((x>>k&1)<<j),0)).sort((a,b)=>a-b);
   const k=G.map(x=>x.toString(36).padStart(3,"0")).join("");
   if(least===null||k<least[0])least=[k,G,z,p];
  }
 }
 if(!U.has(least[0]))U.set(least[0],{id:U.size,C:least[1],rank:r.n,z:r.z,reps:0,R:r, map:least.slice(2)});
 U.get(least[0]).reps++;
}
return [...U.values()];
})(atlas);
if(atlas.core!==332||atlas.joint!==332||shapes.length!==16)throw Error("incomplete atlas counts");
console.error(JSON.stringify({raw:atlas.all,detSigns:atlas.det,unoriented:atlas.unoriented,selected:atlas.joint,profile:atlas.H,shapes:shapes.map(t=>[t.id,t.rank,t.z,t.reps])}));
console.log(JSON.stringify(shapes));

