#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,h,mod,shard,receipt]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),rp=args.includes("--replay"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.T.join(),x.D.join(),x.special.join(),x.mode.join()].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 P=new Map(jl(h).filter(x=>x.result==='open').map(x=>[key(x),x])),
 G=JSON.parse(fs.readFileSync(g)).flatMap(x=>x.front.map(s=>[x,s])).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 R=rp?new Map(jl(receipt).filter(x=>x.sid!==undefined&&x.status!=="open").map(x=>[`${x.cid}:${x.sid}`,x])):new Map(),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_sixlow_marked_joint.js")+"\nreturn [q6MarkedJoint,CSG,G0,S0];")(()=>[V,F,Q,K],rev);
const stat={};
for(const [x,s]of rev?G.slice().reverse():G){
 const k=`${x.cid}:${s[0]}`;if(rp&&!R.has(k))continue;
 const v=U[0](x,P.get(key(x)),s,rev,R.get(k)),z=typeof v==="string"?{status:v,sid:s[0]}:v;
 if(rp&&z.status===R.get(k).status&&(z.status==='shapeGammaZero'||z.status==='highFacet'))z.status="PASS";
 stat[z.status]=(stat[z.status]??0)+1;
 console.log(JSON.stringify({cid:x.cid,...z},(k,v)=>typeof v==='bigint'?String(v):v));
 if(U[1].size>4200)U[1].clear();if(U[2].size>440){U[2].clear();U[3].clear();}
}
console.log(JSON.stringify({summary:stat}));
