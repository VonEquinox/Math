#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,h,mod,shard]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),fast=args.includes("--fast"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.T.join(),x.D.join(),x.special.join(),x.mode.join()].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 P=new Map(jl(h).filter(x=>x.result==='open').map(x=>[key(x),x])),
 G=JSON.parse(fs.readFileSync(g)).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 R=[],read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_highmarks_native_face.js")+(fast?read("t11_h6_g6_sixlow_fast_projective_gamma.js"):"")+read("t11_h6_g6_sixlow_all_native_marked"+(fast?"_fast":"")+".js")+"\nreturn [q6SixNativeMarked,CSG,G0,S0];")(()=>[V,F,Q,K],rev);
const stat={};
for(const x of rev?G.slice().reverse():G){
 const q=P.get(key(x)), t=x.five.reduce((w,[j,k])=>w|1<<k,0),words=x.states.map(([h,e,Z,v],i)=>[i,t,h,e,Z,v]);
 const v=U[0](x,{...q,words},rev);stat[v.status]=(stat[v.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...v}));
 if(U[1].size>5000)U[1].clear();if(U[2].size>450){U[2].clear();U[3].clear();}
}
console.log(JSON.stringify({summary:stat}));
