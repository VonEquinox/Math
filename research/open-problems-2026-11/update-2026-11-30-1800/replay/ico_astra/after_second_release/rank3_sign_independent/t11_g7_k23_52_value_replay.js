#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[p,e,chart,mod,shard,proof]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),first=args.includes("--first"),replay=args.includes("--replay");
if(!p||!e||!chart)throw Error("RAW K6 charts [mod] [shard] [receipt] [--first] [--replay] [--reverse]");
const V=JSON.parse(fs.readFileSync(p)),K=JSON.parse(fs.readFileSync(e)),F=V.facets,Q=V.vertices.map((_,j)=>F.flatMap((f,i)=>f.includes(j)?[i]:[])),D=[V.vertices,F,Q,K.edge];
const A=Q.map(v=>F.map((f,i)=>v.includes(i)?f.length===3?1:-1:0));
for(let v=0;v<6;v++)for(let f=0;f<32;f++)if(K.edge.reduce((x,[i,j],l)=>x+(Number(i===v)-Number(j===v))*A[l][f],0))throw Error("native K6 identity");
const read=s=>fs.readFileSync(path.join(__dirname,s),"utf8");
const f=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_positive_full_exact.js")+"\nreturn positiveJointFive;")(()=>D,rev);
const all=JSON.parse(fs.readFileSync(chart)),t=all.filter((x,i)=>i%Number(mod??1)===Number(shard??0)&&(replay||first||!x.first));
const U=new Map(replay?fs.readFileSync(proof,"utf8").trim().split(/\r?\n/).map(l=>JSON.parse(l)).filter(x=>x.row!==undefined).map(x=>[x.row+","+x.pattern,x]):[]);
let st={tested:0,excluded:0,live:0};
for(const x of rev?t.slice().reverse():t){
 const key=x.row+","+x.pattern;
 if(replay&&!U.has(key))continue;
 const y=f(x,x.A,rev,replay?U.get(key):null);
 st.tested++;st[y.status!=="live"?"excluded":"live"]++;
 console.log(JSON.stringify({row:x.row,pattern:x.pattern,m:x.m,...y},(k,v)=>typeof v==="bigint"?v.toString():v));
}
console.log(JSON.stringify({summary:st}));
