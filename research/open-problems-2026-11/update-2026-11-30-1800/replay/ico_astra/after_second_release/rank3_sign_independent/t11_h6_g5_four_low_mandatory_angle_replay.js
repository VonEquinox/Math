#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,raw,ext,mod,shard,canonical]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 J0=new Set(canonical?jl(canonical).map(key):[]),P=new Map(jl(ext).filter(x=>x.result==='open').map(x=>[key(x),x])),A=jl(raw).flatMap(x=>x.rows??[]).filter(x=>P.has(key(x))).filter(x=>!canonical||J0.has(key(x))).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat1_angle_functions.js")+read("t11_h6_g6_lowfive_special_angle.js")+read("t11_h6_g5_four_low_mandatory_angle.js")+"\nreturn [g5FourAngles,G0,CertSignedReplay];")(()=>[V,F,Q,K],rev);
const st={};
for(const x of rev?A.slice().reverse():A){
 const p=P.get(key(x)),y=U[0](x,p,rev);st[y.status]=(st[y.status]??0)+1;st.words=(st.words??0)+y.pack.length;
 console.log(JSON.stringify({...x,...y,P:p.P,high:p.high}));
 if(U[1].size>650)U[1].clear();if(U[2].size>22000)U[2].clear();
}
console.log(JSON.stringify({summary:st}));