#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,h,mod,shard,receipt]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),rp=args.includes("--replay"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.groups.join(),x.T.join(),x.special.join(),x.rawH,x.mode].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 P=new Map(jl(h).filter(x=>x.result==='open').map(x=>[key(x),x])),
 G=JSON.parse(fs.readFileSync(g)).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 R=rp?new Map(jl(receipt).filter(x=>x.cid!==undefined&&x.status!=="open").map(x=>[x.cid,x])):new Map(),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_special_marked_value.js")+"\nreturn g6SpecialMarkedValue;")(()=>[V,F,Q,K],rev);
const stat={};
for(const x of rev?G.slice().reverse():G){
 if(rp&&!R.has(x.cid))continue;
 const v=U(x,P.get(key(x)),rev,R.get(x.cid)),z=typeof v==="string"?{status:v}:v;
 if(rp&&z.status==="missingMarkedFacet"&&R.get(x.cid).status==="missingMarkedFacet")z.status="PASS";
 stat[z.status]=(stat[z.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...z}));
}
console.log(JSON.stringify({summary:stat}));
