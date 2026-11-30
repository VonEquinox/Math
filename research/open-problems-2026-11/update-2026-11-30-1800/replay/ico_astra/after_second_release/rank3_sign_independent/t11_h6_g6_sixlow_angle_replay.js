#!/usr/bin/env node
'use strict';
const readline=require("readline"),fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,data,ext,mod,shard]=args.filter(x=>!x.startsWith("--")),
 rev=args.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.T.join(),x.D.join(),x.special.join(),x.mode.join()].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 E=new Map(jl(ext).filter(x=>x.result==="open").map(x=>[key(x),x])),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat1_angle_functions.js")+read("t11_h6_g6_lowfive_special_angle.js")+read("t11_h6_g6_sixlow_angle.js")+"\nreturn [g6SixAngle,G0,S0,CertSignedReplay];")(()=>[V,F,Q,K],rev);
const stat={};let i=0;
(async()=>{
 for await (const l of readline.createInterface({input:fs.createReadStream(data),crlfDelay:Infinity})){
  const x=JSON.parse(l);if(!x.T)continue;
  const p=E.get(key(x));if(!p)continue;
  if(i++%Number(mod??1)!==Number(shard??0))continue;
  const y=U[0](x,p,rev);stat[y.kind]=(stat[y.kind]??0)+1;stat.words=(stat.words??0)+y.words.length;
  console.log(JSON.stringify({m:x.m,T:x.T,D:x.D,special:x.special,mode:x.mode,...y,P:p.P,high:p.high}));
  if(U[1].size>900){U[1].clear();U[2].clear();}
  if(U[3].size>35000)U[3].clear();
 }
 console.log(JSON.stringify({summary:stat}));
})();