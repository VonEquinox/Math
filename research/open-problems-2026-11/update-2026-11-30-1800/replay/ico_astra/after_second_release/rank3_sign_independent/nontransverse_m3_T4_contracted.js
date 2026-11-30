const q=(()=>{

const tvals=[[1,-3],[1,-2],[1,-1],[4,1],[3,1],[2,1],[1,2],[1,3],[1,4]];
const roots=[[1,0],[0,1],[-1,-1]];
const pop=(u)=>{let k=0;while(u){k++;u&=u-1}return k};
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];
const dot2=(a,b)=>a[0]*b[0]+a[1]*b[1];
const neg=a=>[-a[0],-a[1]];
const sn=x=>(x>0)-(x<0);
function c2(V,m=127){
 const R=[];
 for(let i=0;i<V.length;i++)if(m>>i&1)
  for(let j=i+1;j<V.length;j++)if(m>>j&1){
   const a=V[i],b=V[j],r=det2(a,b);
   if(!r && dot2(a,b)<0)R.push([(1<<i)|(1<<j),i,Math.abs(b[b[0]?0:1]),j,Math.abs(a[a[0]?0:1]),-1,0]);
   if(!r)continue;
   for(let k=j+1;k<V.length;k++)if(m>>k&1){
    const c=V[k],x=det2(b,c),y=-det2(a,c);
    if((x>0&&y>0&&r>0)||(x<0&&y<0&&r<0))R.push([(1<<i)|(1<<j)|(1<<k),i,Math.abs(x),j,Math.abs(y),k,Math.abs(r)]);
   }
  }
 return R;
}
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){let c=a%b;a=b;b=c;}return a;};
const rat=(a,b)=>{if(b<0){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];};
function sweeps(q,D,E){
 const ds=q[D],es=q[E];
 const bs=new Map();
 for(let x of q){
  const a=-det2(ds,x),b=det2(es,x);
  if(b&&a*b>0){let r=rat(a,b);bs.set(r.join('/'),r);}
 }
 if(!det2(ds,es)&&dot2(ds,es)<0){let i=ds[0]?0:1;let r=rat(-ds[i],es[i]);if(r[0]>0)bs.set(r.join('/'),r);}
 const v=[...bs.values()].sort((a,b)=>a[0]*b[1]-b[0]*a[1]);
 const r=[];
 if(!v.length)return [[1,1]];
 r.push(rat(v[0][0],2*v[0][1]));
 for(let i=0;i<v.length;i++){
  r.push(v[i]);
  if(i+1<v.length)r.push(rat(v[i][0]+v[i+1][0],v[i][1]+v[i+1][1]));
 }
 r.push(rat(v.at(-1)[0]+v.at(-1)[1],v.at(-1)[1]));
 return r;
}

const EPS=[[1,-2],[1,-1],[2,-1],[4,1],[2,1],[4,3],[2,3],[1,2],[1,3]];
const cstat={};function inc(s,k=1){cstat[s]=(cstat[s]||0)+k;}
const R=new Map(),prem=new Map();
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
function canon(a){let d=a.reduce((x,y)=>gcd(x,y),0);if(!d)return null;if(a.find(z=>z)<0)d=-d;return a.map(x=>x/d);}
function height(q,U){
 let F=new Map;function put(a){a=canon(a);if(a)F.set(a.join(','),a);}
 put([1,0,0]);put([0,1,0]);put([0,0,1]);
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
  const v=U.map(u=>u===i?det2(q[j],q[k]):u===j?-det2(q[i],q[k]):u===k?det2(q[i],q[j]):0);
  put(v);
 }
 const key=[...F.keys()].sort().join(';');if(prem.has(key))return prem.get(key);
 const D=[...F.values()],X=new Map();
 for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
  let v=canon(cross(D[i],D[j]));if(v){X.set(v.join(','),v);v=v.map(x=>-x);X.set(v.join(','),v);}
 }
 const S=[];
 for(let q of X.values()){
  let a=0,b=0;for(let i=0;i<D.length;i++){const r=q.reduce((s,x,j)=>s+x*D[i][j],0);if(r>0)a|=1<<i;if(r<0)b|=1<<i;}
  S.push([q,a,b]);
 }
 const Q=new Map();
 function rec(u,k,a,b,c){
  if(c&&u.every(Boolean)){const p=a+':'+b;if(!Q.has(p))Q.set(p,u)}
  if(c===3)return;
  for(let i=k;i<S.length;i++){const [p,x,y]=S[i];if(a&y||b&x)continue;rec(u.map((t,j)=>t+p[j]),i+1,a|x,b|y,c+1);}
 }
 rec([0,0,0],0,0,0,0);
 const V=[...Q.values()];prem.set(key,V);return V;
}
function support(Q,U,h,T,c0,M){
 let opt=[5,6],NS=U.map(j=>h[j]);
 if(h[0]+h[1]>=0)return;
 for(let r of Q){
  const v=r[2]*h[r[1]]+r[4]*h[r[3]]+(r[5]>=0?r[6]*h[r[5]]:0);
  const z=r[0]<<3;
  if(v>0)opt.push(z|4);
  else if(v<0)opt.push(z|1,z|2);
  else opt.push(z);
 }
 if(!NS.every(x=>x>0)&&!NS.every(x=>x<0)){
  let u=U.find(x=>U.filter(y=>h[x]*h[y]<0).length===2),V=U.filter(x=>x!==u);
  let S=T.map(i=>c0[i]),A=T.map(i=>1<<(3+i));
  for(let v of V){
   const w=[Math.abs(h[u])*c0[v][0]+Math.abs(h[v])*c0[u][0],
            Math.abs(h[u])*c0[v][1]+Math.abs(h[v])*c0[u][1]];
   const m=(1<<(u+3))|(1<<(v+3));
   if(!w[0]&&!w[1])opt.push(m);
   else{S.push(w);A.push(m);}
  }
  for(let r of c2(S,(1<<S.length)-1)){
   if(!(r[0]>>4))continue;
   let e=0;for(let i=0;i<A.length;i++)if(r[0]>>i&1)e|=A[i];
   opt.push(e);
  }
 }
 opt=[...new Set(opt)].sort((a,b)=>a-b);
 const n=opt.length;
 let sh=[0,0,0,0],F=[];
 for(let q of opt){let f=15;for(let i=0;i<10;i++)if(q>>i&1)f&=M[i];F.push(f);for(let i=0;i<4;i++)sh[i]+=f>>i&1;}
 if(sh[0]!==4||Math.min(...sh.slice(1))<2)return;
 inc('local:'+n);if(n<19)return;
 for(let g of [6,10,12])if(F.filter(t=>t&g).length<4)return;
 for(let g=1;g<16;g++){let q=F.filter(t=>t&g).length+1,need=2*pop(g)+3*(g&1);if(q<=5&&q<need)return;if(n<=24&&((q===6&&need>7)||(q===7&&need>9)))return;}
 inc('survive:'+n);let k=M.join(',')+':'+opt.join(',');
 if(!R.has(k))R.set(k,[n,M,opt,F,sh,'mixed3-222-T4']);
}
for(let c of EPS){
 const q0=[roots[0],roots[0],roots[1],roots[1],roots[2],roots[2],c];
 for(let u=0;u<7;u++)for(let v=u+1;v<7;v++)for(let w=v+1;w<7;w++){
  const U=[u,v,w];if(!U.includes(0)&&!U.includes(1))continue;
  const T=[0,1,2,3,4,5,6].filter(i=>!U.includes(i));
  const HH=height(q0,U),M=[7,7,7,...q0.map((_,i)=>(i<6?1<<(i>>1):0)|(T.includes(i)?8:0))];
  for(let k=0;k<16;k++){
   const sg=q0.map((_,i)=>((k>>(i>>1)^i)&1)?-1:1);
   const q=q0.map((x,i)=>x.map(t=>t*sg[i])),rp=c2(q);
   if(rp.filter(r=>T.every((_,j)=>true)&&U.every(i=>!(r[0]>>i&1))).length<2)continue;
   for(let z of HH){
    let h=Array(7).fill(0); for(let i=0;i<3;i++)h[U[i]]=z[i]*sg[U[i]];
    support(rp,U,h,T,q,M)
   }
  }
 }
}
return {c:cstat,r:[...R.values()]};

})();
console.log(JSON.stringify(q));
