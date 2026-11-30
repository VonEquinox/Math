#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,...inp]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g5_four_low_eighth.js")+"\nreturn highCompletionG5Four;")(()=>[V,F,Q,K],rev);
const stat={};for(const x of inp.flatMap(jl).filter(x=>x.marks&&x.marks.length)){
 const W=[];const P=Array.from({length:x.marks.length},(_,i)=>i);
 for(const mid of rev?P.reverse():P){
  const y=U(x.marks[mid],rev);stat[y]=(stat[y]??0)+1;
  if(y.endsWith('Open'))W.push(x.marks[mid]);
 }
 console.log(JSON.stringify({m:x.m,T:x.T,D:x.D,B:x.B,mode:x.mode,status:W.length?'open':'closed',old:x.marks.length,new:W.length,marks:W}));
}
console.log(JSON.stringify({summary:stat}));
