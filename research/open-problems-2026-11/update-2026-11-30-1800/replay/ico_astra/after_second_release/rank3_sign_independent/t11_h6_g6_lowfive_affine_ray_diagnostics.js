'use strict';
const fs=require("fs"),path=require("path"),[r,k,a]=process.argv.slice(2),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[]));
const read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
const U=new Function("load","REVERSE","C0",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_high_affine_value.js")+String.raw`
 const I=[0,1,2,3,4,5],T=C(I,3);
 return C0.map(c=>{
  const J=c.five.map(p=>p[0]),X=highAffineG6(J),P=I.map(i=>c.five.reduce((m,[j,k],x)=>T[k].includes(i)?m|1<<x:m,0)),
   E=I.map(i=>X?X.filter(([m,v])=>!(m&~P[i])):[]),out=E.map(e=>e.map(([m,v])=>[m,v.map(t=>t.map(String))]));
  return {cid:c.cid,T:c.T,groups:c.groups,J,E:E.map(x=>x.length),physical:x?!0:0,out};
 });
`.replace('physical:x?!0:0','physical:!!X'))(()=>[V,F,Q,K],false,JSON.parse(fs.readFileSync(a)));
for(const x of U)console.log(JSON.stringify(x));
