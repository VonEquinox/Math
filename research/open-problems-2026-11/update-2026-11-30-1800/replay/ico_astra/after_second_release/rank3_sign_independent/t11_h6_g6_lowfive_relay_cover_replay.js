#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,h,chart,mod,shard,receipt]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),rep=args.includes("--replay");
const d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[]));
const jq=f=>JSON.parse(fs.readFileSync(f)),key=x=>[x.m,x.groups.join()].join(';'),tkey=x=>[x.m,x.groups.join(),x.T.join()].join(';'),J=new Map(jq(g).GG.map(x=>[key(x),x])),P=new Map(jq(h).map(x=>[tkey(x),x])),D=jq(chart).filter((x,i)=>i%Number(mod??1)===Number(shard??0)),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_high_affine_value.js")+read("t11_h6_g6_lowfive_relay_high_cover.js")+read("t11_h6_g6_lowfive_relay_low.js")+read("t11_h6_g6_lowfive_relay_cover.js")+"\nreturn g6Relay;")(()=>[V,F,Q,K],rev),
 replay=rep?new Map(fs.readFileSync(receipt,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.cid!==undefined&&x.status!=='open'&&x.status!=='noAnchor').map(x=>[x.cid,x])):new Map();
function extP(x){
 const AA=x.T.reduce((a,j,i)=>{
   const m=Q[j].reduce((s,f)=>(s|(1<<f))>>>0,0);
   a[i>=3?1:0]=(a[i>=3?1:0]|m)>>>0;a[2+i%3]=(a[2+i%3]|m)>>>0;
   return a;
  },[0,0,0,0,0]),Q0=AA.flatMap((m,k)=>Array.from({length:32},(_,i)=>i).filter(i=>!(m>>>i&1)).map(i=>[k,i])),V=[0,0,0,0,0];
 for(const i of x.allowed){const [k,f]=Q0[i];V[k]=(V[k]|(1<<f))>>>0;}
 return V;
}
const stat={};
for(const x of rev?D.slice().reverse():D){
 if(rep&&!replay.has(x.cid))continue;
 const y=U(x,J.get(key(x)),extP(P.get(tkey(x))),rev,replay.get(x.cid)),z=typeof y==='string'?{status:y}:y;
 stat[z.status]=(stat[z.status]??0)+1;console.log(JSON.stringify({cid:x.cid,...z},(k,v)=>typeof v==='bigint'?v.toString():v));
}
console.log(JSON.stringify({summary:stat}));