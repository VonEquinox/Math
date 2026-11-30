const fs=require("node:fs"), data=fs.readFileSync(process.argv[2],"utf8").trim().split(/\n/).map(l=>l.trim().split(/\s+/).slice(5).map(Number)); if(data.length!==143||data.some(x=>x.length!==35))throw Error("seven signs");
const a=(data=>{
const N=7,J=[0,1,2,3,4,5,6],T=[],Q=[],count={},H={},R=[];
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){T.push([i,j,k]);for(let l=k+1;l<N;l++)Q.push([i,j,k,l]);}
function dt(a,b,c){return Math.sign(a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]));}
function CS(N,h,r=[]){if(r.length===N)return h===0?[r]:[];let a=[];for(let i=1;i<=4&&h>=i+(N-r.length-1);i++)if(r.every(x=>x+i<=6))a.push(...CS(N,h-i,[...r,i]));return a;}
const occ=CS(N,11);
let phase=[0,0,0,0,0,0,0], hist={};
for(let Y of data){
 const sq=Array(N**3).fill(0); for(let h=0;h<T.length;h++){const [a,b,c]=T[h],s=Y[h];for(let [i,j,k,f]of [[a,b,c,1],[b,c,a,1],[c,a,b,1],[a,c,b,-1],[c,b,a,-1],[b,a,c,-1]])sq[i*N*N+j*N+k]=s*f;}
 const DG=(a,b,c)=>sq[a*N*N+b*N+c];
 let B=[[],[]],pl=[];
 for(let [a,b,c]of T)if(!DG(a,b,c)){const d=J.find(x=>DG(a,b,x));let s=[DG(b,c,d),-DG(a,c,d),DG(a,b,d)];if(s.some(x=>!x))throw Error("non-simple");B[0].push([[a,b,c],s]);}
 for(let L of Q){const s=L.map((x,i)=>DG(...L.filter(z=>x!==z))*(i&1?-1:1));if(s.every(x=>x))B[1].push([L,s]);}
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let s=J.map(k=>DG(i,j,k));if(s.every(x=>!x))throw Error("parallel");const mask=s.reduce((b,x,i)=>b+(!x?1<<i:0),0);if(!pl.some(x=>x.mask===mask))pl.push({mask,s});}
 for(let D of occ){
  ++phase[0];
  const P=pl.map(({mask,s})=>({h:D.reduce((u,x,k)=>u+((mask>>k&1)?x:0),0),s}));
  if(P.some(({h})=>h>6))continue; ++phase[1];
  const rec=(v)=>{
   const i=v.length;if(i<N){for(let a=0;a<=D[i];a++)rec([...v,a]);return;}
   const w=v.map((x,i)=>D[i]-x);
   for(let {h,s}of P){
    let p=0,q=0;for(let i=0;i<N;i++){if(s[i]>0){p+=v[i];q+=w[i];}else if(s[i]<0){p+=w[i];q+=v[i];}}
    if(h+p*q<12)return;
   }
   ++phase[2];
   const c=([t,s])=>t.reduce((g,i,j)=>g*(s[j]>0?v[i]:w[i]),1)+t.reduce((g,i,j)=>g*(s[j]<0?v[i]:w[i]),1);
   let z=v.reduce((s,x,i)=>s+x*w[i],0)+B[0].reduce((s,x)=>s+c(x),0);if(z<4)return;
   let n=z+B[1].reduce((s,x)=>s+c(x),0);if(n<32)return;
   ++phase[3];
   const m=Array.from({length:N},(_,i)=>[w[i],v[i]]);
   for(let [L,S] of B.flat())for(let f of [1,-1]){
    const T=L.map((x,i)=>f*S[i]>0?0:1);
    const occ=L.map((x,i)=>T[i]===0?v[x]:w[x]);
    if(occ.includes(0))continue;
    const p=occ.reduce((x,y)=>x*y,1);
    for(let i=0;i<L.length;i++)m[L[i]][T[i]]+=p/occ[i];
   }
   const d=n-32;
   for(let i=0;i<N;i++)for(let k=0;k<2;k++)if((k===0?v[i]:w[i])>=2&&2*m[i][k]-d>24)return;
   ++phase[4];
   for(let i=0;i<N;i++)for(let k=0;k<2;k++)if((k===0?v[i]:w[i])>=3&&m[i][k]-d>=6)return;
   ++phase[5];
   for(let i=0;i<N;i++)for(let k=0;k<2;k++)if((k===0?v[i]:w[i])===4&&m[i][k]-d>=4&&m[i][k]===8&&d===4)return;
   ++phase[6];

   let key=[D.slice().sort((a,b)=>b-a).join(","),n,z].join("|");
   hist[key]=(hist[key]||0)+1;R.push({D,v,n,z,typ:B});
  };
  rec([]);
 }
}
return {phase,occ:occ.length,hist,R};
})(data);
console.error("signed",JSON.stringify({phase:a.phase,occ:a.occ}));
const b=(records=>{
function perms(a){if(!a.length)return [[]];let z=[];for(let i=0;i<a.length;i++)for(let t of perms(a.filter((_,j)=>i!==j)))z.push([a[i],...t]);return z;}
const full=perms([0,1,2,3,4,5,6]);
const U=new Map, W={}, P=[1,3,9,27,81,243,729], plen=[0,0,0,0], opts=new Map;
let seenstep=0;for(let R of records){
 if(++seenstep%25000===0)console.error("compression-progress",seenstep,U.size);
 const {D,v,typ}=R, w=v.map((x,i)=>D[i]-x), t=v.map((x,i)=>D[i]*5+Math.max(x,w[i]));
 const ts=t.slice().sort((a,b)=>b-a), sy=ts.join("-");
 let ss=opts.get(t.join(","));
 if(!ss){ss=full.filter(h=>h.every((j,i)=>t[j]===ts[i]));opts.set(t.join(","),ss);}
 let H=[];
 for(let [L,V]of typ.flat())for(let f of [1,-1]){
  let s=V.map(z=>z*f);if(L.every((j,i)=>s[i]>0?v[j]>0:w[j]>0))H.push([L,s]);
 }
 const eq=v.map((x,i)=>x===w[i]?i:-1).filter(i=>i>=0);
 let K=null;
 for(let h of ss)for(let b=0;b<(1<<eq.length);b++){
  const ix=[];h.forEach((x,i)=>ix[x]=i);
  let dir=v.map((x,i)=>x>=w[i]?1:-1);for(let j=0;j<eq.length;j++)if(b>>j&1)dir[eq[j]]*=-1;
  let key=H.map(([L,V])=>L.reduce((s,x,i)=>s+(V[i]*dir[x]>0?1:2)*P[ix[x]],0)).sort((a,b)=>a-b).join(",");
  if(!K||key<K[0])K=[key,h,dir];
 }
 let key=sy+"|"+K[0];
 if(!U.has(key)){
  const H1=[];const off=[0];for(let d of D)off.push(off.at(-1)+d);
  const B=(i,z)=>Array.from({length:D[i]},(_,j)=>j).filter(j=>(j<v[i])===(z>0)).map(j=>off[i]+j);
  for(let i=0;i<7;i++)for(let j of B(i,1))for(let k of B(i,-1))H1.push((1<<j)|(1<<k));
  const prod=(L,i,t)=>{if(i===L.length){H1.push(t);return;}for(let a of L[i])prod(L,i+1,t|(1<<a));};
  for(let [L,S]of H)prod(L.map((x,i)=>B(x,S[i])),0,0);
  H1.sort((a,b)=>a-b);if(H1.length!==R.n||new Set(H1).size!==R.n)throw Error("bad support");
  U.set(key,{id:U.size,C:H1,R,reps:0,signs:K});
 }
 U.get(key).reps++;
}
const D=[...U.values()];for(let {R:{n}}of D)W[n]=(W[n]||0)+1;
return {N:U.size,W,D};
})(a.R);

console.error(JSON.stringify({phase:a.phase,bySize:b.W}));
console.log(JSON.stringify(b.D));