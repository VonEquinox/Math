'use strict';
const fs=require("fs"),path=require("path"),[r,k,a,b]=process.argv.slice(2),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),key=x=>[x.m,x.T.join(),x.groups.join()].join(';'),Y=new Set(jl(b).filter(x=>x.result==='open').map(key)),
 J=jl(a).filter(x=>x.T&&Y.has(key(x)));
const R=new Function("load","J","REVERSE",fs.readFileSync(path.join(__dirname,"t11_hidden_q7_strict.js"),"utf8")+String.raw`
 const D0=new Set(),RR=[];
 for(const x of J){
  const k=[x.m,x.groups.join()].join(';');
  if(D0.has(k))continue;D0.add(k);
  const rays=x.D.map((d,i)=>cone(d).filter(q=>!(q[0]&x.Z[i])).map(r=>r.slice(0,4)));
  RR.push({m:x.m,groups:x.groups,low:x.groups,D:x.D,Z:x.Z,R:rays});
 }
 return RR;
`)(()=>[V,F,Q,K],J,false);
console.log(JSON.stringify(R));
