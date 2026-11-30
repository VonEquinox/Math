#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,h,chart,angle]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse");
const d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[]));
const jq=f=>JSON.parse(fs.readFileSync(f)),key=x=>[x.m,x.groups.join()].join(';'),tkey=x=>[x.m,x.groups.join(),x.T.join()].join(';'),J=new Map(jq(g).GG.map(x=>[key(x),x])),P=new Map(jq(h).map(x=>[tkey(x),x])),D=jq(chart),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 A=new Map(fs.readFileSync(angle,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.T).map(x=>[tkey(x),x])),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_highmarks_native_face.js")+read("t11_h6_g6_lowfive_all_native.js")+"\nreturn g6CompleteNative;")(()=>[V,F,Q,K],rev);
function extP(x){
 const AA=x.T.reduce((a,j,i)=>{
   const m=Q[j].reduce((s,f)=>(s|(1<<f))>>>0,0);
   a[i>=3?1:0]=(a[i>=3?1:0]|m)>>>0;a[2+i%3]=(a[2+i%3]|m)>>>0;
   return a;
  },[0,0,0,0,0]),Q0=AA.flatMap((m,k)=>Array.from({length:32},(_,i)=>i).filter(i=>!(m>>>i&1)).map(i=>[k,i])),V=[0,0,0,0,0];
 for(const i of x.allowed){const [k,f]=Q0[i];V[k]=(V[k]|(1<<f))>>>0;}
 return V;
}
const stat={};for(const x of rev?D.slice().reverse():D){
 const y=U(x,J.get(key(x)),A.get(tkey(x)),extP(P.get(tkey(x))),rev);
 stat[y.status]=(stat[y.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...y}));
}
console.log(JSON.stringify({summary:stat}));
