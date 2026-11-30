/* Exact integer replay of the m=3 transverse unique-big rank-3 upper sweep.
 * Main proof is analytic; this samples all projected sign/order panels and
 * the signs of the two heights, retaining W-parallel zero walls. */
const sweep=()=>{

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
const count={};
function inc(k,n=1){count[k]=(count[k]||0)+n}
const profiles=new Map();
function test(typ,v,raw,others,x,y,a,b,mm){
 const ht=Array(7).fill(0);ht[x]=a;ht[y]=b;
 const posit=[];
 for(let Q of raw){
  let h=Q[2]*ht[Q[1]]+Q[4]*ht[Q[3]]+(Q[5]>=0?Q[6]*ht[Q[5]]:0);
  let c=Q[0]<<3;
  if(h===0)posit.push(c);
  else if(h>0)posit.push(c|4);
  else posit.push(c|1,c|2);
 }
 posit.push(5,6);
 if(a*b<0){
  let c=[Math.abs(b)*v[x][0]+Math.abs(a)*v[y][0],Math.abs(b)*v[x][1]+Math.abs(a)*v[y][1]];
  const part=(1<<x)|(1<<y);
  if(!c[0]&&!c[1]){} // Already counted as exact zero-height projected positive pair.
  else{
   const vt=others.map(i=>v[i]);vt.push(c);
   for(let r of c2(vt,63))if(r[0]>>5&1){
    let u=part;
    for(let k=0;k<5;k++)if(r[0]>>k&1)u|=1<<others[k];
    let c=u<<3; 
    // A zero-height quotient circuit through BOTH heights was already
    // added above. Set dedup handles it, even when real W alignment occurs.
    posit.push(c);
   }
  }
 }
 const C=[...new Set(posit)].sort((a,b)=>a-b);
 const N=C.length;
 if(N<19){inc(typ+':lowN');return}
 const F=[],sh=[0,0,0,0];
 for(let z of C){
  let d=15;for(let j=0;j<10;j++)if(z>>j&1)d&=mm[j];
  F.push(d);
  for(let j=0;j<4;j++)sh[j]+=d>>j&1;
 }
 if(sh[3]<4||sh[0]<2||sh[1]<2||sh[2]<2)return;
 inc(typ+':local:N'+N);
 for(let c of [3,5,6])if(F.filter(q=>q&c).length<=3){inc(typ+':short-pair-'+c+':'+sh.join(','));return;}
 if(F.filter(q=>q&7).length<5){inc(typ+':all-small'+':'+sh.join(',')+':'+F.filter(q=>q&7).length);return;}
 for(let c of [9,10,12])if(F.filter(q=>q&c).length<5){inc(typ+':large-small-'+c+':'+sh.join(','));return;}
 inc(typ+':live:N'+N);
 const k=typ+';'+mm.join(',')+';'+C.join(',');
 if(!profiles.has(k))profiles.set(k,[N,mm,C,F,sh,typ]);
}
for(let n3 of [0,1,2]){
 const typ='mixed3-22'+n3;
 const n=[2,2,n3],n0=4+n3,e=7-n0;
 let project=[];
 for(let k=0;k<3;k++)for(let i=0;i<n[k];i++)project.push(k);
 while(project.length<7)project.push(3);
 function order(i,ms){
  if(ms.length===e){
    const us=[roots[0],roots[0],roots[1],roots[1],...Array(n3).fill(roots[2]),...ms];
    const signs=1<<7;
    for(let o=0;o<signs;o++){
      const U=us.map((z,j)=>o>>j&1?neg(z):z);
      let bare=0;
      for(let k=0,t=0;k<3;t+=n[k],k++)if(n[k]<2||dot2(U[t],U[t+1])>0)bare++;
      if(bare>=2)continue;
      const raw=c2(U);
      for(let x=0;x<7;x++)for(let y=x+1;y<7;y++){
       const m=(1<<x)|(1<<y);
       const mT=127^m;
       if(raw.filter(q=>(q[0]&m)===0).length<4)continue;
       const others=[0,1,2,3,4,5,6].filter(z=>z!==x&&z!==y);
       const mm=[7,7,7,...project.map((n,z)=>(n===3?0:1<<n)|((mT>>z&1)?8:0))];
       test(typ,U,raw,others,x,y,1,1,mm);
       test(typ,U,raw,others,x,y,-1,-1,mm);
       for(let [a,b] of sweeps(U,x,y))test(typ,U,raw,others,x,y,a,-b,mm);
       for(let [a,b] of sweeps(U,y,x))test(typ,U,raw,others,x,y,-b,a,mm);
      }
    }
    return;
  }
  for(let j=i;j<9;j++)order(j,[...ms,tvals[j]]);
 }
 order(0,[]);
}
return {count,profiles:[...profiles.values()]}
};
const q=sweep();
console.log('m=3 mixed common axis: ' + q.profiles.length + ' circuit-mask profiles survive');
for(const [key,n] of Object.entries(q.count).sort())console.log(key,n);
if(q.profiles.length)throw new Error('unexpected m3 survivor');
