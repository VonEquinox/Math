/* Independent unit-separation arrangements by integer-gap 0/1/2 compression and weak fractional order. */
const fs=require('node:fs');
function gen(){

function byBands(n){
  if(!n)return [""];
  const g=Array(n).fill(0),r=Array(n).fill(0),D=n+1;
  const fractions=[];
  function rankAt(i,used){
    if(i==n){if((used&(used+1))==0)fractions.push(r.slice());return;}
    for(let j=0;j<n;j++){r[i]=j;rankAt(i+1,used|1<<j);}
  }
  rankAt(0,0);
  const S=new Set();
  function go(i){
    if(i==n){
      for(const m of fractions){
        let ok=true;
        for(let j=1;j<n;j++) if(g[j]==g[j-1]&&m[j]<=m[j-1]){ok=false;break;}
        if(!ok)continue;
        const P=g.map((x,k)=>D*x+m[k]);
        S.add(P.flatMap(x=>P.map(y=>Math.sign(x-y-D))).join(','));
      }
      return;
    }
    for(let d=0;d<=2;d++){g[i]=g[i-1]+d;go(i+1);}
  }
  go(1);
  return [...S].sort();
}
return Array.from({length:7},(_,i)=>byBands(i));

}
const cmp=gen();
const actual=Array.from({length:7},()=>[]);
for(const line of fs.readFileSync(__dirname+'/t10_m2_unit_panels.dat','utf-8').trim().split('\n')){
 const [m,...u]=line.trim().split(' ').map(Number);
 const k=u.flatMap(x=>u.map(y=>Math.sign(x-y-(m+1)))).join(',');
 actual[m].push(k);
}
for(let i=0;i<=6;i++){
 const a=actual[i].sort(), b=cmp[i];
 if(a.length!==b.length||a.some((x,j)=>x!==b[j]))throw Error('missing sign samples '+i);
}
console.log('PASS independent literal circuit walls',cmp.map(x=>x.length));
