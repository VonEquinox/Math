/* Complete relaxed quotient circuit height signs for the sole W26 N>=25
 * branch with 3 same-sign axis slots and actual small 1+2. */
const fs=require('node:fs');function make(){

const K=[];
const pc=x=>{let z=0;while(x){z++;x&=x-1;}return z};
const bits=x=>Array.from({length:7},(_,i)=>i).filter(i=>x>>i&1);
let maximum=-1,seq=[],stats={}, post={}, roles=new Set();
for(const tail of [[1,1,1],[1,2],[2,1]])for(let b=1;b<=tail.length+1;b++){
 const m=[2,...tail.slice(0,b-1),2,...tail.slice(b-1)];
 const s=m.flatMap((n,i)=>Array(n).fill(i));
 const b0=s.indexOf(b),fixed=[3,(3<<b0)];
 const sgn=Array(7).fill(1);
 const d=(a,b)=>Math.sign(s[b]-s[a])*sgn[a]*sgn[b];
 function local(j,off){
  if(j<m.length){
   const dense=(j==0||j==b)?1:0;
   for(let k=dense;k<=m[j]-dense;k++){
    for(let u=0;u<m[j];u++)sgn[off+u]=u<k?1:-1;
    local(j+1,off+m[j]);
   }
   return;
  }
  const Q=[],E=[];
  for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
   if(s[i]==s[j]&&sgn[i]!=sgn[j])Q.push((1<<i)|(1<<j));
   for(let k=j+1;k<7;k++){
    const p=d(j,k),q=d(k,i),r=d(i,j);
    if(p&&p==q&&r==p)Q.push((1<<i)|(1<<j)|(1<<k));
   }
  }
  if(Q.length>10)throw Error("Q bound not true");
  for(let F=0;F<128;F++)if(pc(F)==4){
   const t=Q.map((x,i)=>[x,i]).filter(([x,i])=>(F&x)==x);
   if(t.length==2&&(t[0][0]|t[1][0])==F)E.push([t[0][1],t[1][1]]);
  }
  const z=Array(Q.length).fill(0),isFixed=Q.map(x=>fixed.includes(x));
  function pick(i,v,n){
   if(n+Q.length-i<3)return;
   if(i==Q.length){
    if(n<3)return;
    for(const [a,b] of E)v+=z[a]*z[b]==-1;
    
    if(v<25)return;
    const known=fixed[0]|fixed[1];
    const shapes=[];
    for(let u=1;u<128;u++){
      if(pc(u)>5||Q.some((a,k)=>(a&u)==a&&z[k]!=0))continue;
      const hits=Q.reduce((s,q,k)=>s+Number(z[k]==0&&(q&u)==q),0);
      if(hits)shapes.push([u,hits]);
    }
    for(const [C,c0] of shapes)for(const [D,d0]of shapes){
      if(d0<2)continue;
      const J=C&D;
      if((J&known)!=0 || new Set(bits(J).map(x=>s[x])).size>1)continue;
      if(Q.reduce((k,q,i)=>k+Number(z[i]==0&&((q&C)==q||(q&D)==q)),0)<3)continue;
      if(v>25)throw Error('unexpected larger physical necessary chart');
      const L=[];
      for(let i=0;i<Q.length;i++){
        if(z[i]==0)L.push(Q[i]<<3);
        else if(z[i]<0)for(let j=0;j<3;j++)L.push((Q[i]<<3)|(1<<j));
      }
      for(const [a,b]of E)if(z[a]*z[b]==-1)L.push((Q[a]|Q[b])<<3);
      if(L.length!=25)throw Error('formula');
      const aa=(fixed[0]<<3)|7,bb=(fixed[1]<<3)|7;
      post[v]=(post[v]||0)+1;
      roles.add([2,25,aa,bb,C<<3,D<<3,...L.sort((a,b)=>a-b)].join(','));
    }
    stats[v]=(stats[v]||0)+1;

    if(v>maximum){maximum=v;seq=[];}
    if(v==maximum)seq.push([s,sgn.slice(),Q,z.slice()]);
    return;
   }
   for(const x of(isFixed[i]?[-1]:[-1,0,1])){z[i]=x;pick(i+1,v+(x<0?3:x==0?1:0),n+Number(x==0));}
  }
  pick(0,0,0);
 }
 local(0,0);
}
return {maximum,stats,post,roles:[...roles].map(x=>x.split(',').map(Number))};

}
const {roles,...other}=make();
console.log('before real small-plane occupancy',other.stats);
console.log('after both small-plane occupancy and exclusivity checks',other.post,'distinct circuit/plane profiles',roles.length);
if(Object.keys(other.post).some(x=>Number(x)>25)||roles.length!==132)throw Error('unexpected high-N role atlas');
fs.writeFileSync(__dirname+'/t10_three_same_sign_W26_abstract.json',JSON.stringify(roles)+'\n');
