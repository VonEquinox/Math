const fs=require("node:fs");
const gn=(n)=>Array.from({length:n},(_,i)=>i),I=gn(5),C=(A,k)=>!k?[[]]:A.flatMap((x,i)=>i+k>A.length?[]:C(A.slice(i+1),k-1).map(z=>[x,...z]));
const ptypes=[[1,1,1,1,1],[2,1,1,1],[1,2,1,1],[1,1,2,1],[1,1,1,2],[2,2,1],[2,1,2],[1,2,2]];
function prod(A){return A.reduce((a,b)=>a*b,1)}
const perm=(A)=>A.length?A.flatMap((x,i)=>perm(A.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]],P=perm(I);
let cnt={},H={},keys=new Map();
for(const G of ptypes) {
 const g=G.flatMap((x,i)=>gn(x).map(j=>i));const ch=(i,j,k)=>{if(i===j||i===k||j===k)return 0;const [l,m]=I.filter(x=>x!==i&&x!==j&&x!==k);if(g[l]===g[m])return 0;return (-1)**(i+j+k+Number(i>j)+Number(i>k)+Number(j>k))};
 for(let M1=1;M1<=4;M1++)for(let M2=1;M2<=4;M2++)for(let M3=1;M3<=4;M3++)for(let M4=1;M4<=4;M4++){
  let w=[M1,M2,M3,M4,11-M1-M2-M3-M4];if(w[4]<1||w[4]>4)continue;
  const HH=C(I,2).map(([i,j])=>[I.filter(k=>ch(i,j,k)===0),I.filter(k=>ch(i,j,k)>0),I.filter(k=>ch(i,j,k)<0)]);
  if(HH.some(([E])=>E.reduce((s,k)=>s+w[k],0)>6))continue;
  for(let a=0;a<=w[0];a++)for(let b=0;b<=w[1];b++)for(let c=0;c<=w[2];c++)for(let d=0;d<=w[3];d++)for(let e=0;e<=w[4];e++){
   const t=[a,b,c,d,e],u=t.map((x,i)=>w[i]-x);
   if(HH.some(([E,P,N])=>P.reduce((s,k)=>s+t[k],0)+N.reduce((s,k)=>s+u[k],0)<2||P.reduce((s,k)=>s+u[k],0)+N.reduce((s,k)=>s+t[k],0)<2))continue;
   const D=[],ids=I.slice().sort((i,j)=>w[j]-w[i]);const p0=[];let off=0;
   for(const i of ids){p0[i]=off;off+=w[i];D.push(w[i]);}
   const A=t.map((s,i)=>gn(s).map(j=>p0[i]+j)), B=u.map((s,i)=>gn(s).map(j=>p0[i]+t[i]+j));
   const L=[];
   for(let i=0;i<5;i++)for(let x of A[i])for(let y of B[i])L.push(1<<x|1<<y);
   const add=(P,j=0,m=0)=>{if(j===P.length){L.push(m);return}for(let x of P[j])add(P,j+1,m|1<<x);};
   for(let k=0;k<G.length;k++){
    const J=gn(5).filter(i=>g[i]!==k);
    add(J.map(i=>g[i]>k?A[i]:B[i]));add(J.map(i=>g[i]>k?B[i]:A[i]));
   }
   const short=L.filter(x=>x.toString(2).replaceAll("0","").length<=3).length;
   if(short<4||L.length<32)continue;
   if(new Set(L).size!==L.length)throw Error("dup");
   let least=null;const o=[0];for(let x of D)o.push(o.at(-1)+x);
   for(const p of P){if(p.some((x,i)=>D[i]!==D[x]))continue;
    for(let z=0;z<32;z++){
     const S=[];for(let i=0;i<5;i++)for(let j=0;j<D[i];j++)S.push(o[p[i]]+(z>>i&1?j:D[i]-1-j));
     const X=L.map(r=>S.reduce((a,b,j)=>a+(r>>j&1)*(1<<b),0)).sort((a,b)=>a-b);
     const s=X.map(x=>x.toString(36).padStart(3,"0")).join("");if(least===null||s<least)least=s;
    }
   }
   const c0=D.join(",");cnt[c0]=(cnt[c0]??0)+1;
   H[L.length]=(H[L.length]??0)+1;keys.set(least,(keys.get(least)??0)+1);
  }
 }
}
const W=JSON.parse(fs.readFileSync("/tmp/root_right_m5_worker_atlas.json")).map(x=>x.C.map(k=>k.toString(36).padStart(3,"0")).join(""));
console.log({cnt,H,distinct:keys.size,worker:W.length,workerMissing:W.filter(w=>!keys.has(w)).length,rootExtra:[...keys.keys()].filter(w=>!W.includes(w)).length});
if(keys.size!==16||W.some(k=>!keys.has(k)))throw Error("independent atlas mismatch");
