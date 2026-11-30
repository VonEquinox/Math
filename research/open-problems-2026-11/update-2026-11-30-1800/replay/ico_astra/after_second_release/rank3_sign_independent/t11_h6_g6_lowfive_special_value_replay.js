#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),[r,k,g,h,n,mod,shard,receipt,...flags]=process.argv.slice(2),rev=flags.includes("--reverse"),rp=!!receipt&&receipt!=="-",
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.groups.join(),x.T.join(),x.special.join(),x.rawH,x.mode].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.T),
 P=new Map(jl(h).filter(x=>x.result==='open').map(x=>[key(x),x])),N=n&&n!=="-"?new Map(jl(n).map(x=>[key(x),x])):null,
 G=jl(g).filter(x=>P.has(key(x))&&(!N||N.get(key(x))?.status==='open')).sort((a,b)=>key(a).localeCompare(key(b))).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 R=rp?new Map(jl(receipt).filter(x=>x.status!=="open").map(x=>[key(x),x])):new Map(),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_special_value.js")+"\nreturn g6SpecialValue;")(()=>[V,F,Q,K],rev);
const stat={};
for(const x of rev?G.slice().reverse():G){
 if(rp&&!R.has(key(x)))continue;
 const z=U(x,P.get(key(x)),rev,R.get(key(x)),N?.get(key(x))),q=typeof z==="string"?{status:z}:z;
 stat[q.status]=(stat[q.status]??0)+1;
 const {m,T,groups,special,rawH,mode}=x;
 console.log(JSON.stringify({m,T,groups,special,rawH,mode,...q}));
}
console.log(JSON.stringify({summary:stat}));
