#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,rw,marks,receipt]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),rp=args.includes("--replay"),cheap=args.includes("--cheap"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),raw=new Map(jl(rw).map(x=>[key(x),x])),W=jl(marks).filter(x=>x.marks&&x.marks.length),
 R=rp?new Map(jl(receipt).filter(x=>x.mid!==undefined&&x.status!=="open").map(x=>[`${x.id}:${x.mid}`,x])):new Map(),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g5_four_low_high_affine_value.js")+"\nreturn [testHighG5Four,ghCache];")(()=>[V,F,Q,K],rev);
const stat={};for(const x of rev?W.slice().reverse():W){
 const h=raw.get(key(x)),id=key(x),P=Array.from({length:x.marks.length},(_,i)=>i);if(!h)throw Error('missing x');
 for(const mid of rev?P.reverse():P){
  if(rp&&!R.has(`${id}:${mid}`))continue;
  const marks=x.marks[mid],u=U[0]({marks},h,rev,R.get(`${id}:${mid}`),cheap),v=typeof u==='string'?{status:u}:u;
  stat[v.status]=(stat[v.status]??0)+1;
  console.log(JSON.stringify({id,mid,...v},(_,x)=>typeof x==='bigint'?String(x):x));
 }
 if(U[1].size>1200)U[1].clear();
}
console.log(JSON.stringify({summary:stat}));
