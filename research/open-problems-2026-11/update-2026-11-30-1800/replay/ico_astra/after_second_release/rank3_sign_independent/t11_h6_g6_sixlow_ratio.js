function q6CommonStressRatio(r,rev){
 const J=[0,1,2,3,4,5],I=J.slice(0,4),[a,b]=r.nativePair,ep=f=>[Number(f>=3),2+f%3],X=r.groups.map(L=>[...new Set(L.flatMap(ep))]),
  p=(e,r)=>stress(e,r[4]),det=(a,b)=>a[0]*b[1]-a[1]*b[0],R=(x,y)=>{
   if(!x&&!y)return null;const g=gcd(x,y);return [x/g,y/g];
  };
 const H=[];
 function add(d,Z){
  let G=G0.get(d);if(!G){G=cone(d,rev);G0.set(d,G);}
  const M=new Map();
  for(const u of G)if(!(u[0]&Z)){
   const w=R(p(a,u),p(b,u));if(w)M.set(w.join(),w);
  }
  H.push([...M.values()]);
 }
 for(const i of J)if(r.D[i]>>a&1){
  if(!(r.D[i]>>b&1))throw Error("actual native pair membership differ");
  add(r.D[i],r.Z[i]);
 }
 const qual=J.map(i=>i<2?0:i-1);
 for(const i of J.slice(0,5))if(!X[0].includes(i)){
  const d0=r.T.reduce((m,j,k)=>X[qual[k]].includes(i)?m|1<<j:m,0);
  add(((1<<30)-1)^d0,r.ext[i]);
 }
 if(H.some(x=>!x.length))return {sig:[],tests:0,count:H.map(x=>x.length),empty:'zeroRatioRows'};
 const B=new Map([['1,0',[1n,0n]]]),val=(a,b)=>a[1]*b[0]-b[1]*a[0];
 for(const L of H)for(const w of L)if(w[0]){
  const q=w[0]<0n?w.map(x=>-x):w;B.set(q.join(),q);
 }
 const X0=[...B.values()].sort((a,b)=>val(a,b)<0n?-1:val(a,b)>0n?1:0),P=[];
 function allows(L,w){
  let s=0,u=null,c=false;
  for(const h of L){
   const v=det(w,h);
   if(!v)return true;
   s|=v>0n?1:2;
   if(u){if(det(u,h))c=true;}else u=h;
  }
  return s===3&&c;
 }
 let hit=0;
 const use=(x,k)=>{
  if(!x[1])return;
  if(H.every(V=>allows(V,x))){hit|=x[1]>0n?1:2;P.push([x.map(String),k]);}
 };
 for(let i=0;i<X0.length;i++){
  use(X0[i],'wall');
  if(i+1<X0.length)use([X0[i][0]+X0[i+1][0],X0[i][1]+X0[i+1][1]],'open');
 }
 use([X0[0][0],X0[0][1]-X0[0][0]],'open');
 const L=X0.at(-1);use([L[0],L[1]+L[0]],'open');
 return {sig:[...(hit&1?[1]:[]),...(hit&2?[-1]:[])],tests:2*X0.length+1,count:H.map(x=>x.length),sample:P};
}
