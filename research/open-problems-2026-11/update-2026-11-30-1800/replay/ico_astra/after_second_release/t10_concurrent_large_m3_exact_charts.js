// Exact two-active-height section for two dense concurrent planes, one small
// concurrent plane, and a transverse dense plane, with three raws on their axis.
// Normalize the projected directions as +/- (1,x). Five transverse heights are
// zero and two are nonzero. At distinct x, their line is horizontal or hits
// the baseline in an arbitrary allowed wall/interval; all 3x3 determinants
// only use that sign/order. At identical x, use y-order instead. Integer x and
// midpoint/boundary samples preserve all such signs, including zeros.
const fs = require('node:fs');
function generate() {

const C=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const D=(a,b,c)=>dot(C(a,b),c);
const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r};
const subsets=(n,k)=>Array.from({length:1<<n},(_,i)=>i).filter(x=>pc(x)==k).map(x=>Array.from({length:n},(_,i)=>i).filter(i=>x&(1<<i)));
const list2=subsets(10,2),list3=subsets(10,3),list4=subsets(10,4),Z0=subsets(7,5);
const same=a=>a.every(x=>x>0)||a.every(x=>x<0);
const mask=a=>a.reduce((m,b)=>m|(1<<b),0);
const cmp=(a,b)=>a.localeCompare(b);
let H={},U={},Y=[],T=new Set(); let np=0,norg=0,nplanes=0,nlocal=0;
for(let p=0;p<=3;p++){
 H[p]={};U[p]={};
 for(const J of [[1,1,1],[1,2],[2,1]])for(let k=1;k<=J.length+1;k++){
  let x=[2,...J.slice(0,k-1),2,...J.slice(k-1)];
  let at=x.flatMap((u,i)=>Array(u).fill(i));
  let o0=at.flatMap((u,j)=>[u==0?j:[]]).flat();
  let o1=at.flatMap((u,j)=>[u==k?j:[]]).flat();
  let signs=[];
  const orientations=(i,s)=>{
   if(i==x.length){signs.push(s);return;}
   let dense=i==0||i==k;
   for(let a=Number(dense);a<=x[i]-Number(dense);a++)
    orientations(i+1,s.concat(Array(a).fill(1),Array(x[i]-a).fill(-1)));
  };
  orientations(0,[]);
  const ax=Array.from({length:3},(_,j)=>[0,0,j<p?1:-1]);
  for(const sig of signs)for(const Z of Z0){
   const not=Array.from({length:7},(_,i)=>i).filter(i=>!Z.includes(i)),[u,v]=not;
   const xx=at.map(i=>2*i);
   const yr=[];
   if(xx[u]==xx[v]){
    for(const a of [-2,-1,1,2])for(const b of [-2,-1,1,2])yr.push([a,b]);
   }else{
    for(let z=-1;z<=2*x.length-1;z++)if(z!=xx[u]&&z!=xx[v]){
     yr.push([xx[u]-z,xx[v]-z],[-xx[u]+z,-xx[v]+z]);
    }
    yr.push([1,1],[-1,-1]);
   }
   for(const [a,b]of yr){
    const y=Array(7).fill(0);y[u]=a;y[v]=b;
    const R=ax.concat(sig.map((t,i)=>[t,t*xx[i],t*y[i]]));
    let count=R.filter(t=>t[2]>0).length,neg=R.filter(t=>t[2]<0).length;
    if(Math.min(count,neg)<2)continue;
    np++;
    const L=[];
    for(const [i,j]of list2){
     const c=C(R[i],R[j]);
     if(!c.some(Boolean)){if(dot(R[i],R[j])<0)L.push((1<<i)|(1<<j));continue;}
     const s=R.map(u=>Math.sign(dot(c,u)));
     if(s.filter(Boolean).length<5||Math.min(s.filter(x=>x>0).length,s.filter(x=>x<0).length)<2){L.length=0;L.fail=true;break;}
    }
    if(L.fail)continue;
    nplanes++;
    for(const [i,j,k]of list3){
     const a=R[i],b=R[j],c=R[k],z=C(a,b);if(dot(z,c)!=0)continue;
     const h=z.findIndex(Boolean);if(h<0)continue;
     if(same([C(b,c)[h],C(c,a)[h],z[h]]))L.push((1<<i)|(1<<j)|(1<<k));
    }
    for(const [i,j,k,l]of list4){
     const a=R[i],b=R[j],c=R[k],d=R[l];
     if(same([D(b,c,d),-D(a,c,d),D(a,b,d),-D(a,b,c)]))L.push((1<<i)|(1<<j)|(1<<k)|(1<<l));
    }
    const w=[
      7|mask(o0.map(j=>j+3)),
      7|mask(o1.map(j=>j+3)),
      mask(Z.map(j=>j+3))
    ];
    let cuts=w.map(m=>L.filter(h=>(m&h)==h).length);
    if(cuts.some(x=>x<3))continue;
    nlocal++;
    H[p][L.length]=(H[p][L.length]||0)+1;
    if(L.length<19)continue;
    for(const kk of [-1,...Array.from({length:x.length},(_,i)=>i).filter(i=>i!=0&&i!=k)]){
     const sm=7|mask(at.flatMap((g,j)=>g==kk?[j+3]:[]));
     const sh=L.filter(h=>(sm&h)==h).length;
     if(!sh)continue;
     if(p==0 || p==3 || sh!=2 || L.filter(h=>(sm&h)==h).some(h=>h&~7))throw Error('Unexpected N>=19 actual small-slot profile');
     norg++;
     let cur=[L.length,...w,sm,...L];
     let key=cur.join(',');
     if(T.has(key))continue;
     T.add(key);Y.push(cur);
     U[p][[L.length,...cuts,sh].join(',')]=(U[p][[L.length,...cuts,sh].join(',')]||0)+1;
    }
   }
  }
 }
}
return {H,U,np,norg,nplanes,nlocal,Y};
}
const ans=generate();
const {Y,...counts}=ans;
console.log(JSON.stringify(counts,null,2));
fs.writeFileSync(__dirname+'/t10_concurrent_large_m3_exact_charts.json',JSON.stringify(Y)+'\n');
