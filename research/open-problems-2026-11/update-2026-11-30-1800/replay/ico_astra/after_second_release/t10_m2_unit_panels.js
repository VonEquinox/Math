/* Complete sorted order and translated order arrangements, using exact
 * difference constraints. Generates the portable integer samples. */
const fs=require('node:fs');
function sample(){

function unitPanels(n){
  if(!n) return {n,paths:1,fail:0,W:[[]]};
  const out = new Map();
  let skipped=0, raw=0,maxrange=0;
  const D=n+1;
  const G=[];
  function pane(){
    raw++;
    const C=[];
    for(let i=0;i<G.length;i++){
      if(G[i].length==2){
        const [[a,x],[b,y]]=G[i];
        C.push([a,b,D*(x-y)],[b,a,D*(y-x)]);
      }
      if(i){
        const [a,x]=G[i-1][0],[b,y]=G[i][0];
        // a+x < b+y; equivalent to x_a <= x_b + D(y-x) - 1.
        C.push([b,a,D*(y-x)-1]);
      }
    }
    const xs=Array(n).fill(0);
    let ok=false;
    for(let i=0;i<n;i++){
      let flag=false;
      for(const [j,k,v] of C)if(xs[k]>xs[j]+v){xs[k]=xs[j]+v;flag=true;}
      if(!flag){ok=true;break;}
    }
    if(!ok){
      for(const [j,k,v] of C)if(xs[k]>xs[j]+v){skipped++;return;}
    }
    const x=xs.map(v=>v-xs[0]);
    for(let i=0;i<n-1;i++)if(!(x[i]<x[i+1]))throw Error('monotone failure');
    const key=x.flatMap(v=>x.map(w=>Math.sign(v-w-D))).join(',');
    if(out.has(key))throw Error('duplicate weak unit event sign');
    maxrange=Math.max(maxrange,x[n-1]);
    out.set(key,x);
  }
  function go(i,j){
    if(i==n&&j==n){pane();return;}
    if(i<n){G.push([[i,0]]);go(i+1,j);G.pop();}
    if(j<i){G.push([[j,1]]);go(i,j+1);G.pop();}
    if(i<n&&j<i){G.push([[i,0],[j,1]]);go(i+1,j+1);G.pop();}
  }
  go(0,0);
  return {n,paths:raw,fail:skipped,maxrange,W:Array.from(out.values()).sort((x,y)=>x.findIndex((v,i)=>v!=y[i])<0?0:1)};
}
return Object.fromEntries(Array.from({length:7},(_,i)=>[i,unitPanels(i)]));

}
const r=sample();
const rows=[];
for(const [n,{W,paths,fail,maxrange}] of Object.entries(r)){
 console.log(n,paths,fail,maxrange);
 for(const x of W) rows.push(n+(x.length?' '+x.join(' '):''));
}
fs.writeFileSync(__dirname+'/t10_m2_unit_panels.dat',rows.join('\n')+'\n');
