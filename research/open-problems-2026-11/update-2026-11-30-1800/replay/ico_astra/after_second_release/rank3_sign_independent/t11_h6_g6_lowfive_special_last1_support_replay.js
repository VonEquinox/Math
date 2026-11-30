#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),[r,k,g,h,c,mod,shard,...args]=process.argv.slice(2),rev=args.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 tkey=x=>[x.m,x.groups.join(),x.T.join(),x.special.join(),x.rawH,x.mode].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),P=new Map(jl(h).filter(x=>x.result==='open').map(x=>[tkey(x),x])),
 Z=new Map(jl(g).filter(x=>x.status==='open').map(x=>[tkey(x),x])),
 C=JSON.parse(fs.readFileSync(c)).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_highmarks_native_face.js")+read("t11_h6_g6_lowfive_special_marked_all_native_witness.js")+"\nreturn g6SpecialNativeMarked;")(()=>[V,F,Q,K],rev);
const st={};for(const x of rev?C.slice().reverse():C){
 const k=tkey(x),y=U({...x,pack:Z.get(k).pack},P.get(k),rev);
 st[y.status]=(st[y.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...y}));
}
console.log(JSON.stringify({summary:st}));
