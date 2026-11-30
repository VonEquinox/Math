#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,chart,mod,shard,receipt]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),rep=args.includes("--replay");
const d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[]));
const jq=f=>JSON.parse(fs.readFileSync(f)),key=x=>[x.m,x.groups.join()].join(';'),J=new Map(jq(g).map(x=>[key(x),x])),D=jq(chart).filter((x,i)=>i%Number(mod??1)===Number(shard??0)),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_high_affine_value.js")+"\nreturn testHighG6;")(()=>[V,F,Q,K],rev),
 replay=rep?new Map(fs.readFileSync(receipt,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.cid!==undefined&&x.status!=='open').map(x=>[x.cid,x])):new Map();
const st={}; for(const x of rev?D.slice().reverse():D){
 if(rep&&!replay.has(x.cid))continue;
 const y=U(x,J.get(key(x)),rev,replay.get(x.cid)),z=typeof y==='string'?{status:y}:y;
 st[z.status]=(st[z.status]??0)+1;console.log(JSON.stringify({cid:x.cid,...z},(k,v)=>typeof v==='bigint'?v.toString():v));
}
console.log(JSON.stringify({summary:st}));