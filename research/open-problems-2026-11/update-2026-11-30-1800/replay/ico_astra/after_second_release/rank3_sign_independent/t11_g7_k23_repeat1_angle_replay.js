#!/usr/bin/env node
'use strict';
const fs=require('fs'),path=require('path'),[r,k,g,a,...z]=process.argv.slice(2);
if(!a)throw Error("RAW K6 gamma.json acts.json [--reverse]");
const rev=z.includes('--reverse'),raw=JSON.parse(fs.readFileSync(r)),e=JSON.parse(fs.readFileSync(k)).edge,F=raw.facets,Q=raw.vertices.map((_,i)=>F.flatMap((f,j)=>f.includes(i)?[j]:[]));
const rel=x=>fs.readFileSync(path.join(__dirname,x),'utf8'),data=[raw.vertices,F,Q,e];
const s=rel("t11_hidden_q7_strict.js")+rel("t11_g7_k23_repeat1_angle_functions.js");
const go=new Function("load","REVERSE","G","ACT",s+String.raw`
 const key=x=>[x.whole??x.m,x.repeat.join()].join(';');
 const acts=new Map();
 for(const x of ACT){const k=key(x);if(!acts.has(k))acts.set(k,[]);acts.get(k).push(x);}
 const roles=[],GS=[],W=orientWords6();
 for(const m of REVERSE?G.slice().reverse():G){
  const A0=acts.get(key(m));if(!A0)continue;
  const L=bits(m.whole),J=m.D.map((d,i)=>cone(d,REVERSE).filter(x=>!(x[0]&m.Z[i])).map(
    x=>[x[0],L.reduce((s,e,i)=>s|(stress(e,x[4])>0n?1<<i:0),0),L.reduce((s,e,i)=>s|(stress(e,x[4])<0n?1<<i:0),0)]
   ));
  GS.push({m:m.whole,repeat:m.repeat,ray:J});
  const u=repeatGroupWord(m,REVERSE?A0.slice().reverse():A0,REVERSE?W.slice().reverse():W);
  for(const x of u.roles)roles.push({...x,flow:u.flow});
 }
 return {roles,GS};
`);
const out=go(()=>data,rev,JSON.parse(fs.readFileSync(g)).GG,JSON.parse(fs.readFileSync(a)));
console.log(JSON.stringify(out,(k,v)=>typeof v==="bigint"?v.toString():v));
