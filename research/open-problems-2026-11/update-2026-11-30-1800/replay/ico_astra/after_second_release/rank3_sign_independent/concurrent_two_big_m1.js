const fs=require('fs');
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

const caps=JSON.parse(fs.readFileSync('atlas_caps_201.json'));
let R=new Map(),ST={};
function inc(k){ST[k]=(ST[k]||0)+1}
function record(X,M,name){
 const C=circs(X,true);
 if(!C||C.length<19)return;
 const N=C.length,F=[],sh=[0,0,0,0];
 for(let q of C){
  let f=15;for(let i=0;i<10;i++)if(q>>i&1)f&=M[i];
  F.push(f);for(let i=0;i<4;i++)sh[i]+=f>>i&1;
 }
 if(sh[0]<3||sh[1]<1||sh[2]<1||sh[3]<3)return;
 inc(name+':N'+N);
 let max=Array.from({length:16},(_,j)=>{
  let q=1+F.filter(f=>f&j).length;
  return [q,Math.min(q<=3?q-1:30,caps[Math.min(31,N+1)][Math.min(31,q)])];
 });
 for(let kA=3;kA<=Math.min(5,sh[0]+1);kA++)
 for(let kD=1;kD<=Math.min(name==='m1ext'?1:2,sh[2]);kD++)
 for(let kT=3;kT<=5;kT++){
  const K=[kA,1,kD,kT];
  if((kT>3&&sh[3]<4)||K.reduce((x,y)=>x+y)<11)continue;
  let fail=false;
  for(let g=1;g<16;g++){
   let q=K.reduce((x,y,i)=>x+((g>>i&1)?y:0),0);
   if(q>max[g][1]||(q===4&&g!==1&&max[g][0]===4)){fail=true;break;}
  }
  if(fail)continue;
  const key=M.join(',')+';'+C.join(',')+';'+K.join(',');
  if(!R.has(key))R.set(key,[N,M,C,F,sh,name,K]);
 }
}
function m1(n,name){
 const ex=n[3],d=4,typ=n.flatMap((t,i)=>Array(t).fill(i)),B=basis(d);
 for(let a=0;a<=3;a++)for(let b=0;b<=n[1];b++)for(let c=0;c<=n[2];c++)for(let e=0;e<=ex;e++){
  const U=[a,b,c,e];if(a+b+c+e!==5)continue;
  if(ex){
   const S=U.join('');
   // If true T can have >=4 shorts in two-singleton case.
   if(!['1121','1211','2111','3110','3101','3011'].includes(S))continue;
  }
  const T=typ.map((g,i)=>i<n.slice(0,g).reduce((x,y)=>x+y,0)+U[g]);
  const L=[1,2,4,8,16,32,64,128,256].map((_,i)=>i);
  const zero=L.filter(i=>T[i]),free=L.filter(i=>!T[i]);if(free.length!==4)throw 'free count';
  const M=[7,...typ.map((g,i)=>(g===3?0:1<<g)|(T[i]?8:0))];
  for(let ts of (ex?eps:[[0,1]])){
   const XY=[...ax,[ts[1],ts[0]]],V0=typ.map(a=>XY[a]);
   function place(h,V){
    const i=Array(9).fill(0);for(let j=0;j<4;j++)i[free[j]]=h[j];
    return [[0,0,1],...V.map((q,j)=>[...q,i[j]])];
   }
   const X0=place([0,0,0,0],V0),X1=B.map(t=>place(t,V0));
   let MT=new Map;for(let r of B)MT.set(r.join(','),r);
   for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++){
    const c=det(X0[i],X0[j],X0[k]),v=canon(X1.map(x=>det(x[i],x[j],x[k])-c));
    if(v)MT.set(v.join(','),v);
   }
   const Y=panels([...MT.values()]);
   for(let q=0;q<512;q++){
    const s=V0.map((_,i)=>q>>i&1?-1:1);
    if(s.slice(0,4).every(x=>x===s[0])||s[4]===s[5]||s.slice(6,6+n[2]).every(x=>x===s[6]))continue;
    const V=V0.map((v,i)=>v.map(x=>x*s[i]));
    if(slots(V,zero)<(ex?4:3))continue;
    inc(name+':charts');ST[name+':tests']=(ST[name+':tests']||0)+Y.length;
    for(let t of Y){const h=t.map((x,i)=>x*s[free[i]]);record(place(h,V),M,name);}
   }
  }
 }
 console.error(name,JSON.stringify(ST),'record masks',R.size);
 fs.writeFileSync('concurrent_two_big_m1_'+name+'.json',JSON.stringify([...R.values()].filter(q=>q[5]===name)));
}
const mk=process.argv[2]||'all';
if(mk==='all'||mk==='m1fixed')m1([4,2,3,0],'m1fixed');
if(mk==='all'||mk==='m1ext')m1([4,2,2,1],'m1ext');

