#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,a,mod,shard]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),emit=args.includes("--rows"),
 raw=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=raw.facets,V=raw.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 data=JSON.parse(fs.readFileSync(a)).data,read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE","P","e","offset","mod","STOP",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_sixlow_support.js")+"\nreturn g6SixOutside(P,REVERSE,e,offset,mod,STOP);");
const z=U(()=>[V,F,Q,K],rev,data,emit,Number(shard??0),Number(mod??1),()=>false);
console.log(JSON.stringify(z));