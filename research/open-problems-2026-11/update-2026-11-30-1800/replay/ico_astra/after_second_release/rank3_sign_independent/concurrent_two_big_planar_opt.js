/* Exact signed planar quotient circuit cover when one transverse and one
 concurrent direction supply >=3 original failures. Cases m=2 or3; this
 intentionally drops the 3D side-count inequality, not a geometry claim. */
const fs=require('fs'),cap=JSON.parse(fs.readFileSync('atlas_caps_201.json'));
const R0=[[1,0],[0,1],[-1,-1]],S=[[1,-3],[1,-2],[1,-1],[4,1],[3,1],[2,1],[1,2],[1,3],[1,4]];
const sign=x=>(x>0)-(x<0),det=(a,b)=>a[0]*b[1]-a[1]*b[0],dot=(a,b)=>a[0]*b[0]+a[1]*b[1],v=(a,k)=>[k*a[0],k*a[1]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
function pc(u){let p=0;for(;u;u&=u-1)p++;return p;}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){let r=a%b;a=b;b=r;}return a;}
const lcm=(a,b)=>a*b/gcd(a,b);
const rat=(a,b)=>{if(b<0){a=-a;b=-b;}const c=gcd(a,b);return [a/c,b/c];};
const unit=(a)=>v(a,1/gcd(...a));
const half=a=>a[1]>0||!a[1]&&a[0]>0?0:1,angle=(a,b)=>half(a)-half(b)||-sign(det(a,b));
const same3=(a,b,c)=>a>0&&b>0&&c>0||a<0&&b<0&&c<0;
function circ(X){
 const A=[];
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
  const a=X[i],b=X[j],d=det(a,b);
  if(!d&&dot(a,b)<0){let p=a[0]?0:1;A.push([(1<<i)|(1<<j),i,Math.abs(b[p]),j,Math.abs(a[p]),-1,0]);}
  if(d)for(let k=j+1;k<X.length;k++){
   let c=X[k],e=det(b,c),f=-det(a,c);
   if(same3(e,f,d))A.push([(1<<i)|(1<<j)|(1<<k),i,Math.abs(e),j,Math.abs(f),k,Math.abs(d)]);
  }
 }
 return A;
}
const hc=(z,h)=>z[2]*h[z[1]]+z[4]*h[z[3]]+(z[5]>=0?z[6]*h[z[5]]:0);
function rayrefs(X){
 const B=new Map();
 for(let r of [...X,...R0]){
  const p=unit(r),q=v(p,-1);B.set(p.join(','),p);B.set(q.join(','),q);
 }
 const C=[...B.values()].sort(angle),D=[];
 for(let i=0;i<C.length;i++){
  const a=C[i],b=C[(i+1)%C.length];if(det(a,b)<=0)throw Error('angular sort');
  D.push(a,add(a,b),add(a,v(b,2)));
 }
 return D;
}
function thresholds(a,b,W){
 const k=det(a,b);
 if(!k){
  if(dot(a,b)>0)return [[1,1]];
  const p=a[0]?0:1,x=Math.abs(b[p]),y=Math.abs(a[p]);
  return [rat(x,2*y),rat(x,y),rat(2*x,y)];
 }
 const D=new Map();
 for(let w of W){
  const x=det(w,b),y=det(a,w);
  if(x*k>0&&y*k>0){const r=rat(x,y);D.set(r.join(','),r);}
 }
 return [...D.values()];
}
function ext(n,run){
 const ex=n[3],empty=n[1]===0&&ex>0,seed=empty?[R0[1]]:[],Q=empty?[...S,[0,1]]:S;
 const seen=new Set();
 function f(A,i){if(A.length===ex){
  const X=[...R0,...A],k=X.flatMap((a,i)=>X.slice(i+1).map(b=>sign(det(a,b))||((dot(a,b)<0)?2:3))).join(',');
  if(!seen.has(k)){seen.add(k);run(A);}
  return;
 }for(let j=i;j<Q.length;j++)f([...A,Q[j]],j);}
 f(seed,0);
}
const D=new Map(),stats={};function inc(k){stats[k]=(stats[k]||0)+1;}
function record(m,axi,X,T,A,raw,h,L,mode){
 const C=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(axi[i]*axi[j]<0)C.push((1<<i)|(1<<j));
 for(let z of raw){
  const y=hc(z,h),u=z[0]<<m;
  if(!y)C.push(u);
  else for(let i=0;i<m;i++)if(axi[i]*y<0)C.push(u|1<<i);
 }
 let P=A.filter(x=>h[x]>0),Q=A.filter(x=>h[x]<0);
 if(P.length&&Q.length){
  if(P.length>Q.length)[P,Q]=[Q,P];if(P.length!==1)throw Error('nonpair compression');
  const i=P[0],V=T.map(j=>X[j]),M=T.map(j=>1<<(j+m));
  for(let j of Q){
   const W=add(v(X[i],Math.abs(h[j])),v(X[j],Math.abs(h[i]))),a=((1<<i)|(1<<j))<<m;
   if(!W[0]&&!W[1])C.push(a);else{V.push(W);M.push(a);}
  }
  for(let q of circ(V))if(q[0]>>T.length){
   let c=0;for(let i=0;i<M.length;i++)if(q[0]>>i&1)c|=M[i];C.push(c);
  }
 }
 const S=[...new Set(C)].sort((a,b)=>a-b),N=S.length;
 if(N<19)return;
 const F=[],sh=[0,0,0,0];
 for(let u of S){
  let a=15;for(let j=0;j<10;j++)if(u>>j&1)a&=L[j];
  F.push(a);for(let j=0;j<4;j++)sh[j]+=a>>j&1;
 }
 if(sh[0]<3||sh[3]<3||Math.min(sh[1],sh[2])<1)return;
 inc(mode+':N'+N);
 const maxK=Array.from({length:16},(_,g)=>{
  let k=1;for(let f of F)if(f&g)k++;
  return Math.min(k<=3?k-1:30,cap[Math.min(N+1,31)][Math.min(k,31)]);
 });
 for(let a=3;a<=Math.min(5,sh[0]+1);a++)
 for(let b=1;b<=Math.min(2,sh[1]);b++)
 for(let c=1;c<=Math.min(2,sh[2]);c++)
 for(let t=3;t<=5;t++){
  if(a+b+c+t<11||t>3&&sh[3]<4)continue;
  const K=[a,b,c,t];
  let ok=true;
  for(let g=1;g<16;g++){
   let k=K.reduce((s,x,j)=>s+((g>>j&1)?x:0),0);
   if(k>maxK[g]||(g!==1&&k===4&&F.filter(f=>f&g).length===3)){ok=false;break;}
  }
  if(!ok)continue;
  const key=S.join(',')+';'+L.join(',')+';'+K.join(',');
  if(!D.has(key))D.set(key,[N,L,S,F,sh,mode,K]);
 }
}
function work(m,sa,n){
 const r=10-m,name='m'+m+(sa?'same':'mixed')+':'+n.join('.');
 const typ=n.flatMap((k,i)=>Array(k).fill(i)),M=typ.map(i=>i===3?0:1<<i);
 const axi=Array.from({length:m},(_,i)=>sa||i<m-1?1:-1);
 ext(n,C=>{
  const V=typ.map((i,j)=>i===3?C[j-r+n[3]]:R0[i]);
  const D0=V.map((x,i)=>i>0&&typ[i]===typ[i-1]&&!det(x,V[i-1])&&dot(x,V[i-1])>0);
 for(let w=0;w<1<<r;w++){
  if(D0.some((t,j)=>t&&(w>>(j-1)&1)&&!(w>>j&1)))continue;
   let g=0,bare=0;
   for(let i=0;i<3;i++){
    let k=(1<<n[i])-1,q=w>>g&k;if(!q||q===k)bare|=1<<i;g+=n[i];
   }
   if((bare&1)||(sa&&(bare&6))||((bare&6)===6))continue;
   const X=V.map((x,i)=>w>>i&1?v(x,-1):x),raw=circ(X),R=rayrefs(X),Q=new Map();
   for(let p=0;p<1<<r;p++)if(pc(p)===5){
    if(D0.some((t,j)=>t&&(w>>j&1)===(w>>(j-1)&1)&&!(p>>(j-1)&1)&&(p>>j&1)))continue;
    if(raw.filter(z=>!(z[0]&~p)).length<3)continue;
    const T=[],A=[],L=Array(m).fill(7);
    for(let j=0;j<r;j++)if(p>>j&1){T.push(j);L.push(M[j]|8);}else{A.push(j);L.push(M[j]);}
    function run(h){record(m,axi,X,T,A,raw,h,L,name);}
    for(let s of [-1,1]){
     run(X.map((_,i)=>p>>i&1?0:s));
     for(let i of A){
      const U=[];
      for(let j of A)if(j!==i){
       const k=i*r+j;if(!Q.has(k))Q.set(k,thresholds(X[i],X[j],R));
       U.push([j,Q.get(k)]);
      }
      if(U.length===1){
       const [j,H]=U[0];for(let [a,b] of H){let h=Array(r).fill(0);h[i]=s*b;h[j]=-s*a;run(h);}
      }else{
       const [j,H]=U[0],[k,I]=U[1];for(let [a,b] of H)for(let [c,d] of I){
        const f=lcm(b,d);let h=Array(r).fill(0);
        h[i]=s*f;h[j]=-s*a*(f/b);h[k]=-s*c*(f/d);run(h);
       }
      }
     }
    }
   }
  }
 });
 console.error(name,JSON.stringify(Object.fromEntries(Object.entries(stats).filter(([q,x])=>q.startsWith(name+':')))),D.size);
 fs.writeFileSync('concurrent_two_big_planar_opt_partial_'+m+(sa?'same':'mixed')+'_'+n.join('')+'.json',JSON.stringify([...D.values()].filter(r=>r[5]===name)));
}
const o=process.argv[2]||'all';
for(let m of [2,3])for(let s of [true,false]){
 if(o!=='all'&&o!==(m+(s?'same':'mixed')))continue;
 let a=5-m;
 for(let c=0;c<=a;c++)for(let d=c;d<=a;d++){
  if(s&&c<2||c+d<2||c+d>5||c<2&&d<2)continue;
  work(m,s,[a,c,d,5-c-d]);
 }
}
fs.writeFileSync('concurrent_two_big_planar_opt_'+o+'.json',JSON.stringify([...D.values()]));

