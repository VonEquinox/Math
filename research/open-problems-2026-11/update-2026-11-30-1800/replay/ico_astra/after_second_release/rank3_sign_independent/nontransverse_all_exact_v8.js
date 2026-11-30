const q=(()=>{

const PH=[];
const eps=[[-2,1],[-1,1],[-1,2],[1,4],[1,2],[3,4],[3,2],[2,1],[3,1]];
const ax=[[1,0],[0,1],[-1,-1]];
const pop=x=>{let v=0;for(;x;x&=x-1)v++;return v;};
function gcd(x,y){x=Math.abs(x);y=Math.abs(y);while(y){let t=x%y;x=y;y=t;}return x;}
const sig=a=>(a>0)-(a<0);
const in2=(a,b)=>a[0]*b[1]-a[1]*b[0];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function dot(a,b){let q=0;for(let i=0;i<a.length;i++)q+=a[i]*b[i];return q;}
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
function canon(x){
 let g=x.reduce(gcd,0);if(!g)return null;
 if(x.find(y=>y)<0)g=-g;
 return x.map(y=>y/g);
}
function omitted(x,i){return x.filter((_,j)=>j!==i);}
const zeros=d=>Array(d).fill(0);
const basis=d=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
function same(x,y,z){return x>0&&y>0&&z>0||x<0&&y<0&&z<0;}
let stats={};function inc(k,n=1){stats[k]=(stats[k]||0)+n;}
const cache=new Map();
function panels(M){
 const d=M[0].length,k0=M.map(z=>z.join(',')).sort().join(';');
 if(cache.has(k0))return cache.get(k0);
 const rays=new Map();
 const put=x=>{x=canon(x);if(!x)return;rays.set(x.join(','),x);let y=x.map(x=>-x);rays.set(y.join(','),y);};
 for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
  if(d===3)put(cross(M[i],M[j]));
  else for(let k=j+1;k<M.length;k++)put([0,1,2,3].map(a=>(a%2?-1:1)*det(omitted(M[i],a),omitted(M[j],a),omitted(M[k],a))));
 }
 const S=[];
 for(let x of rays.values()){
  let p=0,n=0;for(let i=0;i<M.length;i++){const z=dot(x,M[i]);if(z>0)p|=1<<i;if(z<0)n|=1<<i;}
  S.push([x,p,n]);
 }
 if(M.length>=31)throw 'overflow';
 const Q=new Map();
 function rec(i,p,n,x,t){
  if(t>0&&x.every(Boolean)){let k=p+':'+n;if(!Q.has(k))Q.set(k,x);}
  if(t===d)return;
  for(let j=i;j<S.length;j++){
   let [y,a,b]=S[j];if(p&b||n&a)continue;
   rec(j+1,p|a,n|b,x.map((c,k)=>c+y[k]),t+1);
  }
 }
 rec(0,0,0,zeros(d),0);
 let v=[...Q.values()];cache.set(k0,v);return v;
}
function slots(p,T){let n=0,k=T.length;
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
  let a=p[T[i]],b=p[T[j]],c=in2(a,b);
  if(!c&&dot(a,b)<0)n++;
  if(c)for(let l=j+1;l<k;l++){let d=p[T[l]];if(same(in2(b,d),-in2(a,d),c))n++;}
 }
 return n;
}
function circs(X,allow){
 const L=[],T=new Int32Array(1000),C=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
   const a=X[i],b=X[j],v=cross(a,b),s=v.findIndex(Boolean);
   if(s<0){if(dot(a,b)<0)L.push((1<<i)|(1<<j));continue;}
   if(allow){
    let p=0,n=0;for(let r=0;r<10;r++){let z=dot(v,X[r]);p+=z>0;n+=z<0;}
    if(Math.min(p,n)<2||10-p-n>5)return null;
   }
   for(let k=j+1;k<10;k++){
    let z=dot(v,X[k]);T[100*i+10*j+k]=z;
    if(!z&&same(cross(b,X[k])[s],-cross(a,X[k])[s],v[s]))L.push((1<<i)|(1<<j)|(1<<k));
   }
 }
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)for(let l=k+1;l<10;l++){
   const x=T[100*j+10*k+l], y=-T[100*i+10*k+l],z=T[100*i+10*j+l],w=-T[100*i+10*j+k];
   if(same(x,y,z)&&x*w>0)L.push((1<<i)|(1<<j)|(1<<k)|(1<<l));
 }
 L.sort((a,b)=>a-b);return L;
}
let R=new Map();
function check(X,M,t){
 let C=circs(X,true);if(!C)return;
 let N=C.length;
 let F=[],sh=[0,0,0,0];
 for(let q of C){
  let k=15;for(let i=0;i<10;i++)if(q>>i&1)k&=M[i];F.push(k);
  for(let i=0;i<4;i++)sh[i]+=k>>i&1;
 }
 if(sh[0]<4||Math.min(...sh.slice(1))<2)return;
 if(sh[0]>4)throw 'unexpected';
 inc(t+':local:'+N);
 if(N<19)return;
 for(let f of [6,10,12])if(F.filter(a=>a&f).length<=3)return;
 const cap5=[0,1,2,3,4,5,30,30,30,30,30,30,30,30,30,30];
 for(let f=1;f<16;f++){
  let s=1+F.filter(a=>a&f).length,q=2*pop(f)+3*(f&1);
  if(s<=5&&s<q)return;
  if(N<=24&&((s===6&&q>7)||(s===7&&q>9)))return;
 }
 inc(t+':aftercap:'+N);
 const key=[t,M.join(','),C.join(',')].join(';');
 if(!R.has(key))R.set(key,[N,M,C,F,sh,t]);
}
function generate(n,mode,argv){
 const m=10-n.reduce((a,b)=>a+b,0),zer=argv.zer,xT=argv.xT;
 const slots0=[];for(let i=0;i<4;i++)for(let j=0;j<n[i];j++)slots0.push(i);
 const d0=slots0.length,chHeight=(n[3]>0);
 const S=Array.from({length:d0},(_,i)=>i);
 const onax=m===2?(mode==='mixed-332'?[[0,0,1],[0,0,-1]]:[[0,0,1],[0,0,1]]):[[0,0,1],[0,0,1],[0,0,-1]];
 const samea=m===2&&mode!=='mixed-332';
 for(let zm of zer){
  const iz=slots0.map((j,i)=>i<(n.slice(0,j).reduce((a,b)=>a+b,0)+zm[j]));
  const Z=S.filter(i=>iz[i]),NZ=S.filter(i=>!iz[i]),d=NZ.length;
  for(let ts of (chHeight?eps:[[0,1]])){
   const A=[...ax,[ts[1],ts[0]]];
   for(let sigs=0;sigs<1<<d0;sigs++){
    let g=0,good=true;
    for(let i=0;i<3;i++){let ss=sigs>>g&((1<<n[i])-1);if(!ss||ss===((1<<n[i])-1)){good=false;break;}g+=n[i];}
    if(!good)continue;
    const xy=slots0.map((k,i)=>A[k].map(q=>(sigs>>i&1?-1:1)*q));
    if(slots(xy,Z)<2)continue;
    const M=[...Array(m).fill(7),...slots0.map((k,i)=>(k<3?1<<k:0)|(iz[i]?8:0))];
    const place=(h)=>{
     const z=Array(d0).fill(0);for(let i=0;i<d;i++)z[NZ[i]]=h[i];
     return [...onax,...xy.map((v,i)=>[...v,z[i]])];
    };
    const B=basis(d),C0=place(zeros(d)),CX=B.map(place);
    let T=new Map();for(let E of B)T.set(E.join(','),E);
    for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++){
     let a=det(C0[i],C0[j],C0[k]),r=canon(CX.map(v=>det(v[i],v[j],v[k])-a));
     if(r)T.set(r.join(','),r);
    }
    const Y=panels([...T.values()]);
    inc(mode+':chart');
    inc(mode+':segments',Y.length);
    const PP=[];
    for(let i=0;i<n[0];i++)for(let j=i+1;j<n[0];j++)if(dot(xy[i],xy[j])<0)PP.push([i,j]);
    for(let h of Y){
     const hs=Array(d0).fill(0);for(let i=0;i<d;i++)hs[NZ[i]]=h[i];
     const s=PP.map(([i,j])=>hs[i]+hs[j]); // big's off pair(s) are opposite equal projected units.
     if(mode==='mixed-332'?(s[0]*s[1]>=0):s.some(x=>x>=0))continue;
     check(place(h),M,mode);
    }
   }
  }
 }
}
function zp(n,N,minT,maxT){
 let U=[];
 for(let a=0;a<=n[0];a++)for(let b=0;b<=n[1];b++)for(let c=0;c<=n[2];c++)for(let d=0;d<=n[3];d++){
  const k=a+b+c+d;
  if(a<=N&&k>=minT&&k<=maxT)U.push([a,b,c,d]);
 }
 return U;
}
for(let [mode,n,maxA] of [['mixed-332',[3,3,2,0],1],['same-332',[3,3,2,0],2],['same-322',[3,2,2,1],2],['mixed3-222-T4',[2,2,2,1],1]]) 
 generate(n,mode,{zer:zp(n,maxA,4,mode.startsWith('mixed3')?4:5)});
return {count:stats,profiles:[...R.values()]};

})();
console.log(JSON.stringify(q));
