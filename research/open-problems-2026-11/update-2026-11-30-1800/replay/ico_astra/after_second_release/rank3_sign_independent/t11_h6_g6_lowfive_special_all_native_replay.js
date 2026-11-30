#!/usr/bin/env node
'use strict';
const readline=require("readline"),fs=require("fs"),path=require("path"),[r,k,c,p,...args]=process.argv.slice(2),rev=args.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 tkey=x=>[x.m,x.groups.join(),x.T.join(),x.special.join(),x.rawH,x.mode].join(';'),P=new Map(fs.readFileSync(p,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.result==='open').map(x=>[tkey(x),x])),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_special_all_native.js")+"\nreturn g6SpecialNative;")(()=>[V,F,Q,K],rev);
const stat={};
(async()=>{
 for await (const l of readline.createInterface({input:fs.createReadStream(c),crlfDelay:Infinity})){
  const x=JSON.parse(l),p=x.T?P.get(tkey(x)):null;if(!p)continue;
  const y=U(x,p,rev);stat[y.status]=(stat[y.status]??0)+1;
  const {m,T,groups,special,rawH,mode,owner,D,Z,exposure,ext,cellGroups}=x;
  console.log(JSON.stringify({m,T,groups,special,rawH,mode,owner,D,Z,exposure,ext,cellGroups,...y}));
 }
 console.log(JSON.stringify({summary:stat}));
})();