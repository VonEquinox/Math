#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[p,k,g,h,chart,mod,shard,saved]=args.filter(x=>!x.startsWith("--"));
if(!p||!k||!g||!h||!chart)throw Error("RAW K6 groups.json words.jsonl chart.json [mod] [shard] [saved] [--reverse] [--replay]");
const R=JSON.parse(fs.readFileSync(p)),K=JSON.parse(fs.readFileSync(k)),F=R.facets,Q=R.vertices.map((_,j)=>F.flatMap((f,i)=>f.includes(j)?[i]:[])),V=[R.vertices,F,Q,K.edge];
const read=t=>fs.readFileSync(path.join(__dirname,t),"utf8"),rev=args.includes("--reverse"),replay=args.includes("--replay");
const z=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat_value_exact.js")+"\nreturn positiveJointFiveRepeat;")(()=>V,rev);
const key=x=>[x.whole??x.m,x.repeat.join(),x.T?.join()??""].join(";");
const B=new Map(JSON.parse(fs.readFileSync(g)).GG.map(x=>[key(x),x])),P=new Map(JSON.parse(fs.readFileSync(h)).map(x=>[key(x),x.P]));
const T=JSON.parse(fs.readFileSync(chart)).filter((x,i)=>i%Number(mod??1)===Number(shard??0));
const C=new Map(replay?fs.readFileSync(saved,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.cid!==undefined).map(x=>[x.cid,x]):[]);
const stat={};
for(const x of rev?T.slice().reverse():T){
 if(replay&&!C.has(x.cid))continue;
 const y=z(x,B.get([x.m,x.repeat.join(),""].join(";")),P.get(key(x)),rev,C.get(x.cid));
 const q=typeof y==="string"?{status:y}:y;
 stat[q.status]=(stat[q.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...q},(k,v)=>typeof v==="bigint"?v.toString():v));
}
console.log(JSON.stringify({summary:stat}));
